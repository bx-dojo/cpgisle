//! Feeding contigs to the workers (DESIGN §8.1, §8.2).
//!
//! [`open_all`] opens every input; [`produce`] sends one event per contig (and per empty
//! input, plus a final [`Event::ReaderDone`]) with a sequence number; the
//! collector handles events strictly in sequence order, so output is the same
//! for any number of threads and for either way of reading:
//!
//! - **sequential** (any input that must be read front to back: plain or
//!   compressed FASTA without index, stdin): a reader thread reads contigs in
//!   order and hands them to the workers through a bounded channel;
//! - **random access** (every input is indexed FASTA, bgzip FASTA with
//!   `.fai`/`.gzi`, or 2bit): the contig list is known up front; workers read
//!   their own contigs, largest first (LPT scheduling).
//!
//! Both ways admit contigs through `Admission` (`select.rs`), so names, duplicates,
//! selection and sequence numbers are identical.

use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use anyhow::{Context, anyhow};
use cpgisle::config::ContigSelection;
use cpgisle::select::{Admission, AdmissionReport, Selection};
use cpgisle_core::seq::{MaskPolicy, normalize_chunked};
use cpgisle_io::input::{Contig, InputFormat, RandomAccess, RawContig, Source, open_source};
use crossbeam_channel::Sender;
use rayon::iter::{ParallelBridge, ParallelIterator};
use tracing::{debug, info};

/// Input files and how to read them.
pub struct Inputs<'a> {
    pub paths: &'a [PathBuf],
    pub format: InputFormat,
    pub mask: MaskPolicy,
    /// Bases per piece when a contig is read or normalized in parallel
    /// (`--chunk-size`, DESIGN §8.4; 0 = whole contigs).
    pub chunk_size: u64,
    /// Let [`Work::contig_with_original`] give the bases before soft-masking.
    pub keep_original: bool,
}

/// A contig handed to a worker.
pub struct Work {
    /// Position in the event order.
    pub seq_no: u64,
    /// Index of the contig among processed contigs.
    pub contig_idx: u32,
    seq: Loaded,
}

/// A contig as the producer hands it over.
enum Loaded {
    /// Read by the sequential reader; the worker normalizes it.
    Raw {
        raw: RawContig,
        mask: MaskPolicy,
        chunk_size: u64,
    },
    /// Read and normalized in parallel pieces by the worker itself.
    Normalized(Contig),
}

impl Work {
    /// The normalized contig.
    pub fn contig(self) -> Contig {
        match self.seq {
            Loaded::Raw {
                raw,
                mask,
                chunk_size,
            } => {
                let RawContig { name, mut seq } = raw;
                let report = normalize_chunked(&mut seq, mask, chunk_size);
                Contig { name, seq, report }
            }
            Loaded::Normalized(c) => c,
        }
    }

    /// The normalized contig and, if `keep` and normalizing it turns
    /// soft-masked bases into N, its bases as read (needs
    /// [`Inputs::keep_original`]).
    pub fn contig_with_original(self, keep: bool) -> (Contig, Option<Vec<u8>>) {
        let original = match &self.seq {
            Loaded::Raw {
                raw,
                mask: MaskPolicy::SoftToN,
                ..
            } if keep => Some(raw.seq.clone()),
            _ => None,
        };
        (self.contig(), original)
    }
}

/// A message to the collector, handled in sequence order.
pub enum Event<T> {
    /// A processed contig.
    Contig(T),
    /// An input file contained no sequences.
    EmptyInput(String),
    /// Reading finished; contigs skipped by the selection, requested names
    /// that were never seen, and required contigs (those of an island BED)
    /// missing from the inputs; total length of the sequences whose k-mers
    /// will be counted.
    ReaderDone {
        skipped: u64,
        missing: Vec<String>,
        absent: Vec<String>,
        counted_len: u64,
    },
    /// Reading or processing failed; earlier output is still written.
    Failed(anyhow::Error),
}

/// Resolve the contig selection, reading `--contigs-file` if given.
///
/// # Errors
/// If the names file cannot be read.
pub fn resolve_selection(sel: &ContigSelection) -> anyhow::Result<Selection> {
    let text = match &sel.names_file {
        Some(path) => Some(
            fs::read_to_string(path)
                .with_context(|| format!("reading --contigs-file {}", path.display()))?,
        ),
        None => None,
    };
    Ok(Selection::resolve(sel, text.as_deref()))
}

/// The end-of-input event for what `adm` saw.
fn reader_done<T>(adm: Admission, required: &[String]) -> Event<T> {
    let AdmissionReport {
        skipped,
        missing,
        absent,
        counted_len,
    } = adm.done(required);
    Event::ReaderDone {
        skipped,
        missing,
        absent,
        counted_len,
    }
}

/// Open every input, for [`produce`]. Runs that write open their inputs
/// before they create an output file, so a mistyped input name leaves existing
/// files alone.
///
/// # Errors
/// If an input cannot be opened or is not a sequence file.
pub fn open_all(src: &Inputs) -> anyhow::Result<Vec<Source>> {
    src.paths
        .iter()
        .map(|p| {
            let s =
                open_source(p, src.format).with_context(|| format!("opening {}", p.display()))?;
            match &s {
                Source::Indexed(r) => {
                    debug!("{}: {}, {} contigs", r.input(), r.kind(), r.contigs().len());
                }
                Source::Stream(_) => debug!("{}: sequential FASTA", p.display()),
            }
            Ok(s)
        })
        .collect()
}

/// Send every admitted contig of `sources` (from [`open_all`]), processed by `process` on
/// the pool, to `events` (module docs). Returns when everything was sent or
/// `cancel` was set.
#[allow(clippy::too_many_arguments)]
pub fn produce<T: Send>(
    src: &Inputs,
    sources: Vec<Source>,
    sel: &Selection,
    required: &[String],
    pool: &rayon::ThreadPool,
    events: &Sender<(u64, Event<T>)>,
    cancel: &AtomicBool,
    process: &(dyn Fn(Work) -> anyhow::Result<T> + Sync),
) {
    if sources.iter().all(|s| matches!(s, Source::Indexed(_))) {
        let indexed: Vec<Box<dyn RandomAccess>> = sources
            .into_iter()
            .filter_map(|s| match s {
                Source::Indexed(r) => Some(r),
                Source::Stream(_) => None,
            })
            .collect();
        produce_indexed(src, &indexed, sel, required, pool, events, cancel, process);
    } else {
        produce_sequential(src, sources, sel, required, pool, events, cancel, process);
    }
}

/// A contig of a random-access input, scheduled for a worker.
struct Planned {
    seq_no: u64,
    contig_idx: u32,
    source: usize,
    index: usize,
    len: u64,
}

/// Random access: admit every contig up front, then let the workers read and
/// process them largest first (LPT, DESIGN §8.2).
#[allow(clippy::too_many_arguments)]
fn produce_indexed<T: Send>(
    src: &Inputs,
    sources: &[Box<dyn RandomAccess>],
    sel: &Selection,
    required: &[String],
    pool: &rayon::ThreadPool,
    events: &Sender<(u64, Event<T>)>,
    cancel: &AtomicBool,
    process: &(dyn Fn(Work) -> anyhow::Result<T> + Sync),
) {
    // Plan first, send afterwards: if admission fails (a duplicate name),
    // nothing is processed and the error is the only event.
    let mut adm = Admission::new(sel);
    let mut plan = Vec::new();
    let mut other: Vec<(u64, Event<T>)> = Vec::new();
    let mut seq_no = 0u64;
    'inputs: for (source, r) in sources.iter().enumerate() {
        if r.contigs().is_empty() {
            other.push((seq_no, Event::EmptyInput(r.input().to_owned())));
            seq_no += 1;
        }
        for (index, info) in r.contigs().iter().enumerate() {
            match adm.admit(&info.name, info.len, r.input()) {
                Err(e) => {
                    let _ = events.send((0, Event::Failed(e)));
                    return;
                }
                Ok(None) => {}
                Ok(Some(contig_idx)) => {
                    plan.push(Planned {
                        seq_no,
                        contig_idx,
                        source,
                        index,
                        len: info.len,
                    });
                    seq_no += 1;
                    if adm.all_found() {
                        break 'inputs;
                    }
                }
            }
        }
    }
    other.push((seq_no, reader_done(adm, required)));
    for event in other {
        let _ = events.send(event);
    }
    // Largest first; ties in input order.
    plan.sort_by_key(|p| (std::cmp::Reverse(p.len), p.seq_no));
    info!("random access: {} contigs, largest first", plan.len());
    let next = AtomicUsize::new(0);
    pool.broadcast(|_| {
        loop {
            let k = next.fetch_add(1, Ordering::Relaxed);
            if k >= plan.len() || cancel.load(Ordering::Relaxed) {
                return;
            }
            let p = &plan[k];
            let r = &sources[p.source];
            let loaded = if src.keep_original {
                r.read(p.index).map(|raw| Loaded::Raw {
                    raw,
                    mask: src.mask,
                    chunk_size: src.chunk_size,
                })
            } else {
                r.read_normalized(p.index, src.mask, src.chunk_size)
                    .map(Loaded::Normalized)
            };
            let event = loaded
                .with_context(|| format!("reading {}", r.input()))
                .and_then(|seq| {
                    process(Work {
                        seq_no: p.seq_no,
                        contig_idx: p.contig_idx,
                        seq,
                    })
                })
                .map_or_else(Event::Failed, Event::Contig);
            let _ = events.send((p.seq_no, event));
        }
    });
}

/// Sequential: a reader thread reads the inputs in order (only the admitted
/// contigs of random-access inputs) and hands contigs to the workers through
/// a bounded channel; at most `threads + 2` sequences are resident.
#[allow(clippy::too_many_arguments)]
fn produce_sequential<T: Send>(
    src: &Inputs,
    sources: Vec<Source>,
    sel: &Selection,
    required: &[String],
    pool: &rayon::ThreadPool,
    events: &Sender<(u64, Event<T>)>,
    cancel: &AtomicBool,
    process: &(dyn Fn(Work) -> anyhow::Result<T> + Sync),
) {
    let (work_tx, work_rx) = crossbeam_channel::bounded::<Work>(1);
    std::thread::scope(|s| {
        let (mask, chunk_size) = (src.mask, src.chunk_size);
        s.spawn(move || {
            read_sequential(
                sources, sel, required, &work_tx, events, cancel, mask, chunk_size,
            );
        });
        pool.install(|| {
            work_rx
                .into_iter()
                .par_bridge()
                .for_each_with(events.clone(), |tx, work| {
                    if cancel.load(Ordering::Relaxed) {
                        return; // drain the channel so the reader can stop
                    }
                    let seq_no = work.seq_no;
                    let event = process(work).map_or_else(Event::Failed, Event::Contig);
                    let _ = tx.send((seq_no, event));
                });
        });
    });
}

/// Reader thread of [`produce_sequential`].
#[allow(clippy::too_many_arguments)]
fn read_sequential<T>(
    sources: Vec<Source>,
    sel: &Selection,
    required: &[String],
    work_tx: &Sender<Work>,
    events: &Sender<(u64, Event<T>)>,
    cancel: &AtomicBool,
    mask: MaskPolicy,
    chunk_size: u64,
) {
    let mut seq_no = 0u64;
    let emit = |seq_no: &mut u64, event: Event<T>| {
        let _ = events.send((*seq_no, event));
        *seq_no += 1;
    };
    let mut adm = Admission::new(sel);
    // Admit and send one contig; `Err` stops reading (an error was emitted
    // or the workers are gone), `Ok(true)` means every requested contig was
    // found.
    let mut take = |seq_no: &mut u64,
                    name: &str,
                    len: u64,
                    input: &str,
                    load: &mut dyn FnMut() -> anyhow::Result<RawContig>|
     -> Result<bool, ()> {
        match adm.admit(name, len, input) {
            Err(e) => {
                emit(seq_no, Event::Failed(e));
                Err(())
            }
            Ok(None) => Ok(false),
            Ok(Some(contig_idx)) => {
                let raw = load().map_err(|e| emit(seq_no, Event::Failed(e)))?;
                let work = Work {
                    seq_no: *seq_no,
                    contig_idx,
                    seq: Loaded::Raw {
                        raw,
                        mask,
                        chunk_size,
                    },
                };
                work_tx.send(work).map_err(|_| ())?;
                *seq_no += 1;
                Ok(adm.all_found())
            }
        }
    };
    'inputs: for source in sources {
        let input = source.input().to_owned();
        let mut in_file = 0u64;
        match source {
            Source::Stream(reader) => {
                for rec in reader {
                    if cancel.load(Ordering::Relaxed) {
                        return;
                    }
                    let raw = match rec {
                        Ok(raw) => raw,
                        Err(e) => {
                            emit(
                                &mut seq_no,
                                Event::Failed(anyhow!(e).context(format!("reading {input}"))),
                            );
                            return;
                        }
                    };
                    in_file += 1;
                    let (name, len) = (raw.name.clone(), raw.seq.len() as u64);
                    let mut raw = Some(raw);
                    let mut load = || raw.take().ok_or_else(|| anyhow!("contig read twice"));
                    match take(&mut seq_no, &name, len, &input, &mut load) {
                        Err(()) => return,
                        Ok(true) => break 'inputs,
                        Ok(false) => {}
                    }
                }
            }
            Source::Indexed(r) => {
                for (i, info) in r.contigs().iter().enumerate() {
                    if cancel.load(Ordering::Relaxed) {
                        return;
                    }
                    in_file += 1;
                    let mut load = || r.read(i).with_context(|| format!("reading {input}"));
                    match take(&mut seq_no, &info.name, info.len, &input, &mut load) {
                        Err(()) => return,
                        Ok(true) => break 'inputs,
                        Ok(false) => {}
                    }
                }
            }
        }
        if in_file == 0 {
            emit(&mut seq_no, Event::EmptyInput(input));
        }
    }
    emit(&mut seq_no, reader_done(adm, required));
}
