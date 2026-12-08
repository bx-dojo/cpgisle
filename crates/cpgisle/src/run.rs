//! `detect`, `annotate` and `stats` runners. `detect` and `annotate --genome`
//! (DESIGN §8.1):
//!
//! ```text
//! reader thread ──(bounded channel)──▶ rayon workers ──▶ collector (this thread)
//!   reads + selects contigs              normalize, detect     reorders by input order,
//!   duplicate-name check                 (or take BED islands), assigns IDs, writes
//!                                        merge, flank, cluster
//! ```
//!
//! Every message carries a sequence number assigned by the reader, and the
//! collector handles messages strictly in that order. Output, IDs and
//! warnings are therefore identical for any number of threads (invariant 6).
//! At most `threads + 2` sequences are resident: one per worker, one queued
//! in the channel and one being read.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::{Context, anyhow, bail};
use cpgisle_core::detect::{Detector, RawIsland};
use cpgisle_core::pipeline::{
    ContigResult, PipelineOptions, Target, annotate_contig, process_contig,
};
use cpgisle_core::region::{FeatureKind, IdAssigner};
use cpgisle_core::seq::{ContigView, MaskPolicy, NormalizeReport};
use cpgisle_core::stats::{CompositionSummary, ContigStats, GenomeStats};
use cpgisle_io::input::bed::{IslandBed, read_chrom_sizes, read_islands};
use cpgisle_io::input::{FastaReader, InputFormat, RawContig};
use cpgisle_io::output::stats::StatsWriter;
use cpgisle_io::output::{FeatureWriter, SplitWriter, kind_file_part, new_writer};
use crossbeam_channel::{Receiver, Sender};
use indicatif::ProgressBar;
use rayon::iter::{ParallelBridge, ParallelIterator};
use regex::Regex;
use tracing::{debug, info, warn};

use crate::config::{
    AnnotateConfig, ContigSelection, OutputConfig, OutputTarget, Reference, RunConfig, StatsConfig,
};
use crate::progress;

/// Run `detect` with a validated configuration.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn detect(cfg: &RunConfig) -> anyhow::Result<()> {
    let mut detector = cfg.algorithm.detector()?;
    let selection = Selection::resolve(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
    };
    if detector.needs_genome_stats() {
        let stats = genome_stats(&src, &selection, &pool)?;
        info!(
            "genome statistics: {} contigs, {} bp, {} CpGs",
            stats.per_contig.len(),
            stats.total_len,
            stats.cpg
        );
        detector.prepare(&stats)?;
    }
    let job = Job {
        src: &src,
        selection: &selection,
        source: IslandSource::Detect(detector.as_ref()),
        opts: cfg.pipeline,
        output: &cfg.output,
        progress: cfg.progress,
    };
    run_contigs(&job, &pool)
}

/// Run `annotate`: flanks, merging and clusters for the islands of a BED
/// file, over the contigs of the genome (with statistics) or a chrom-sizes
/// file (without).
///
/// # Errors
/// On unreadable or malformed input, overlapping islands (without
/// `--merge-gap`), islands outside their contig, islands on contigs missing
/// from the reference, or write failure.
pub fn annotate(cfg: &AnnotateConfig) -> anyhow::Result<()> {
    let bed = read_islands(&cfg.islands)
        .with_context(|| format!("reading islands from {}", cfg.islands.display()))?;
    if cfg.pipeline.merge.is_none() {
        check_overlaps(&bed)?;
    }
    info!("{} islands on {} contigs", bed.count, bed.order.len());
    let islands: HashMap<String, Vec<RawIsland>> = bed
        .by_contig
        .iter()
        .map(|(name, v)| {
            let raw = v
                .iter()
                .map(|&(start, end)| RawIsland {
                    start,
                    end,
                    score: None,
                    p_value: None,
                })
                .collect();
            (name.clone(), raw)
        })
        .collect();
    let selection = Selection::resolve(&cfg.selection)?;
    match &cfg.reference {
        Reference::Genome { path, format, mask } => {
            let paths = [path.clone()];
            let src = Inputs {
                paths: &paths,
                format: *format,
                mask: *mask,
            };
            let job = Job {
                src: &src,
                selection: &selection,
                source: IslandSource::Given {
                    islands: &islands,
                    contigs: &bed.order,
                },
                opts: cfg.pipeline,
                output: &cfg.output,
                progress: cfg.progress,
            };
            run_contigs(&job, &worker_pool(cfg.threads)?)
        }
        Reference::ChromSizes(path) => annotate_sizes(cfg, path, &bed, &islands, &selection),
    }
}

/// Islands must not overlap unless they are merged (decision 2026-12-02).
fn check_overlaps(bed: &IslandBed) -> anyhow::Result<()> {
    for name in &bed.order {
        if let Some(w) = bed.by_contig[name].windows(2).find(|w| w[1].0 < w[0].1) {
            bail!(
                "overlapping islands {name}:{}-{} and {name}:{}-{}; merge them with --merge-gap 0",
                w[0].0,
                w[0].1,
                w[1].0,
                w[1].1
            );
        }
    }
    Ok(())
}

/// `contig X` / `N contigs (A, B, … and M more)`: at most ten names.
fn name_list<S: AsRef<str>>(names: &[S]) -> String {
    let shown = names
        .iter()
        .take(10)
        .map(AsRef::as_ref)
        .collect::<Vec<_>>()
        .join(", ");
    match names.len() {
        1 => format!("contig {shown}"),
        n if n > 10 => format!("{n} contigs ({shown} and {} more)", n - 10),
        n => format!("{n} contigs ({shown})"),
    }
}

/// Error if an island ends beyond its contig.
fn check_bounds(name: &str, islands: &[RawIsland], len: u64) -> anyhow::Result<()> {
    if let Some(i) = islands.iter().find(|i| i.end > len) {
        bail!(
            "island {name}:{}-{} extends past the end of contig {name} ({len} bp)",
            i.start,
            i.end
        );
    }
    Ok(())
}

/// Algorithm label of islands read from a BED file (an empty field).
const EXTERNAL: &str = ".";

/// `annotate --chrom-sizes`: no sequence, so no threads are needed.
fn annotate_sizes(
    cfg: &AnnotateConfig,
    path: &Path,
    bed: &IslandBed,
    islands: &HashMap<String, Vec<RawIsland>>,
    selection: &Selection,
) -> anyhow::Result<()> {
    let sizes = read_chrom_sizes(path)
        .with_context(|| format!("reading chrom sizes from {}", path.display()))?;
    let known: HashSet<&str> = sizes.iter().map(|(n, _)| n.as_str()).collect();
    let missing: Vec<&str> = bed
        .order
        .iter()
        .map(String::as_str)
        .filter(|n| selection.accepts_name(n) && !known.contains(n))
        .collect();
    if !missing.is_empty() {
        bail!(
            "islands on {} not listed in {}",
            name_list(&missing),
            path.display()
        );
    }
    if let Some((names, _)) = &selection.names {
        let absent: Vec<&str> = names
            .iter()
            .map(String::as_str)
            .filter(|n| !known.contains(n))
            .collect();
        if !absent.is_empty() {
            warn!("requested contigs not found: {}", absent.join(", "));
        }
    }
    let mut writer = open_writer(&cfg.output)?;
    writer.begin().context("writing output")?;
    let mut ids = IdAssigner::new();
    let mut sum = Summary::default();
    let mut contig_idx = 0u32;
    for (name, len) in &sizes {
        if !selection.accepts_name(name) || *len < selection.min_length {
            continue;
        }
        let isl = islands.get(name).map_or(&[][..], Vec::as_slice);
        check_bounds(name, isl, *len)?;
        let target = Target {
            contig_idx,
            len: *len,
            seq: None,
            algorithm: EXTERNAL,
        };
        let features = annotate_contig(&target, isl, None, &cfg.pipeline);
        let labels = ids.assign(&features);
        writer
            .write_contig(name, &features, &labels)
            .context("writing output")?;
        sum.add(*len, &features);
        contig_idx += 1;
    }
    writer.finish().context("writing output")?;
    sum.log();
    Ok(())
}

/// Open the feature writer(s): one stream, or one file per kind.
fn open_writer(o: &OutputConfig) -> anyhow::Result<Box<dyn FeatureWriter>> {
    Ok(match &o.target {
        OutputTarget::Single(path) => new_writer(
            o.format,
            o.writer_options(None),
            open_output(path.as_ref())?,
        ),
        OutputTarget::Prefix(prefix) => {
            let mut parts = Vec::with_capacity(o.kinds.len());
            for &kind in &o.kinds {
                let path = PathBuf::from(format!(
                    "{prefix}.{}.{}",
                    kind_file_part(kind),
                    o.format.extension()
                ));
                let out = open_output(Some(&path))?;
                parts.push((
                    kind,
                    new_writer(o.format, o.writer_options(Some(kind)), out),
                ));
            }
            Box::new(SplitWriter::new(parts))
        }
    })
}

/// What `run_contigs` does with each contig.
struct Job<'a> {
    src: &'a Inputs<'a>,
    selection: &'a Selection,
    source: IslandSource<'a>,
    opts: PipelineOptions,
    output: &'a OutputConfig,
    progress: bool,
}

/// Read, process and write every selected contig with the threaded
/// pipeline (module docs).
fn run_contigs(job: &Job, pool: &rayon::ThreadPool) -> anyhow::Result<()> {
    let mut writer = open_writer(job.output)?;
    writer.begin().context("writing output")?;
    let bar = job.progress.then(progress::start);

    let (work_tx, work_rx) = crossbeam_channel::bounded::<Work>(1);
    let (event_tx, event_rx) = crossbeam_channel::unbounded::<(u64, Event)>();
    let cancel = AtomicBool::new(false);
    let worker = Worker {
        source: job.source,
        opts: job.opts,
        mask: job.src.mask,
    };
    let required = match job.source {
        IslandSource::Given { contigs, .. } => contigs,
        IslandSource::Detect(_) => &[],
    };

    let summary = std::thread::scope(|s| {
        let reader_tx = event_tx.clone();
        let cancel = &cancel;
        let (src, selection) = (job.src, job.selection);
        s.spawn(move || read_inputs(src, selection, required, &work_tx, &reader_tx, cancel));
        s.spawn(move || {
            pool.install(|| {
                work_rx
                    .into_iter()
                    .par_bridge()
                    .for_each_with(event_tx, |tx, work| {
                        if cancel.load(Ordering::Relaxed) {
                            return; // drain the channel so the reader can stop
                        }
                        let seq_no = work.seq_no;
                        let _ = tx.send((seq_no, worker.process(work)));
                    });
            });
        });
        let summary = collect(&event_rx, writer.as_mut(), bar);
        if summary.is_err() {
            cancel.store(true, Ordering::Relaxed);
        }
        drop(event_rx);
        summary
    });
    if let Some(bar) = bar {
        bar.finish_and_clear();
    }
    let summary = summary?;
    writer.finish().context("writing output")?;
    summary.log();
    Ok(())
}

/// Run `stats`: the composition of every selected contig, in input order,
/// then a `#total` line.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn stats(cfg: &StatsConfig) -> anyhow::Result<()> {
    let selection = Selection::resolve(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
    };
    let stats = genome_stats(&src, &selection, &pool)?;
    if let Some((names, _)) = &selection.names {
        let seen: HashSet<&str> = stats.per_contig.iter().map(|c| c.name.as_str()).collect();
        let missing: Vec<&str> = names
            .iter()
            .map(String::as_str)
            .filter(|n| !seen.contains(n))
            .collect();
        if !missing.is_empty() {
            warn!("requested contigs not found: {}", missing.join(", "));
        }
    }
    let mut w = StatsWriter::new(open_output(cfg.output.as_ref())?);
    let write = |w: &mut StatsWriter<_>| -> io::Result<()> {
        w.begin(cfg.provenance.as_deref())?;
        for c in &stats.per_contig {
            let k = &c.composition;
            let s = CompositionSummary::new(k, &c.background.distances, cfg.formula);
            w.row(&c.name, k, &s)?;
        }
        let k = stats.composition();
        w.total(
            &k,
            &CompositionSummary::new(&k, &stats.background.distances, cfg.formula),
        )?;
        w.finish()
    };
    write(&mut w).context("writing output")?;
    info!(
        "{} contigs, {} bp, {} CpGs",
        stats.per_contig.len(),
        stats.total_len,
        stats.cpg
    );
    Ok(())
}

fn worker_pool(threads: usize) -> anyhow::Result<rayon::ThreadPool> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .thread_name(|i| format!("cpgisle-worker-{i}"))
        .build()
        .context("starting worker threads")?;
    debug!("{} worker threads", pool.current_num_threads());
    Ok(pool)
}

fn open_output(path: Option<&PathBuf>) -> anyhow::Result<Box<dyn Write>> {
    Ok(match path {
        None => Box::new(io::stdout().lock()),
        Some(path) => {
            Box::new(File::create(path).with_context(|| format!("creating {}", path.display()))?)
        }
    })
}

/// Input files and how to read them.
struct Inputs<'a> {
    paths: &'a [PathBuf],
    format: InputFormat,
    mask: MaskPolicy,
}

/// Statistics of every selected contig (the `stats` subcommand, and the
/// genome-stats pre-pass of DESIGN §8.3), computed on the workers and folded
/// in input order.
fn genome_stats(
    src: &Inputs,
    sel: &Selection,
    pool: &rayon::ThreadPool,
) -> anyhow::Result<GenomeStats> {
    let (tx, rx) = crossbeam_channel::bounded::<(usize, RawContig)>(1);
    let (read, mut per_contig) = std::thread::scope(|s| {
        let reader = s.spawn(move || -> anyhow::Result<()> {
            let mut idx = 0;
            let mut seen = HashSet::new();
            for input in src.paths {
                let reader = FastaReader::open(input, src.format)
                    .with_context(|| format!("opening {}", input.display()))?;
                for rec in reader {
                    let raw = rec.with_context(|| format!("reading {}", input.display()))?;
                    if !seen.insert(raw.name.clone()) {
                        return Err(anyhow!(
                            "duplicate contig name '{}' (in {}); contig names must be unique across inputs",
                            raw.name,
                            input.display()
                        ));
                    }
                    if sel.accepts(&raw) {
                        if tx.send((idx, raw)).is_err() {
                            return Ok(());
                        }
                        idx += 1;
                    }
                }
            }
            Ok(())
        });
        let mask = src.mask;
        let stats: Vec<(usize, ContigStats)> = pool.install(|| {
            rx.into_iter()
                .par_bridge()
                .map(|(idx, raw)| {
                    let contig = raw.normalize(mask);
                    (idx, ContigStats::compute(&contig.name, &contig.seq))
                })
                .collect()
        });
        let read = reader
            .join()
            .unwrap_or_else(|_| Err(anyhow!("reader thread panicked")));
        (read, stats)
    });
    read.context("genome statistics pre-pass")?;
    per_contig.sort_unstable_by_key(|(idx, _)| *idx);
    let mut stats = GenomeStats::default();
    for (_, contig) in per_contig {
        stats.push(contig);
    }
    Ok(stats)
}

/// A contig handed from the reader to the workers.
struct Work {
    /// Position in the reader's message order.
    seq_no: u64,
    /// Index of the contig among processed contigs.
    contig_idx: u32,
    raw: RawContig,
}

/// A message to the collector, handled in `seq_no` order.
enum Event {
    /// A processed contig.
    Contig(Box<ContigDone>),
    /// An input file contained no sequences.
    EmptyInput(String),
    /// Reading finished; contigs skipped by the selection, requested names
    /// that were never seen, and island contigs missing from the genome.
    ReaderDone {
        skipped: u64,
        missing: Vec<String>,
        absent: Vec<String>,
    },
    /// Reading or processing failed; earlier output is still written.
    Failed(anyhow::Error),
}

struct ContigDone {
    name: String,
    len: u64,
    all_n: bool,
    report: NormalizeReport,
    result: ContigResult,
}

/// Where a contig's islands come from.
#[derive(Clone, Copy)]
enum IslandSource<'a> {
    /// Run the detector.
    Detect(&'a dyn Detector),
    /// Islands read from a BED file, and its contigs in order.
    Given {
        islands: &'a HashMap<String, Vec<RawIsland>>,
        contigs: &'a [String],
    },
}

/// Worker-side processing of one contig.
#[derive(Clone, Copy)]
struct Worker<'a> {
    source: IslandSource<'a>,
    opts: PipelineOptions,
    mask: MaskPolicy,
}

impl Worker<'_> {
    fn process(self, work: Work) -> Event {
        let contig = work.raw.normalize(self.mask);
        let view = ContigView::whole(&contig.name, &contig.seq);
        let result = match self.source {
            IslandSource::Detect(detector) => {
                process_contig(&view, work.contig_idx, detector, &self.opts).map_err(|e| anyhow!(e))
            }
            IslandSource::Given { islands, .. } => {
                let isl = islands.get(&contig.name).map_or(&[][..], Vec::as_slice);
                let len = contig.seq.len() as u64;
                check_bounds(&contig.name, isl, len).map(|()| {
                    let target = Target {
                        contig_idx: work.contig_idx,
                        len,
                        seq: Some(&contig.seq),
                        algorithm: EXTERNAL,
                    };
                    ContigResult {
                        features: annotate_contig(&target, isl, None, &self.opts),
                        track: None,
                    }
                })
            }
        };
        match result {
            Ok(result) => Event::Contig(Box::new(ContigDone {
                all_n: contig.seq.iter().all(|&b| b == b'N'),
                len: contig.seq.len() as u64,
                report: contig.report,
                result,
                name: contig.name,
            })),
            Err(e) => Event::Failed(e.context(format!("processing contig {}", contig.name))),
        }
    }
}

/// Resolved contig selection.
struct Selection {
    /// Requested names, in the order given, and as a set.
    names: Option<(Vec<String>, HashSet<String>)>,
    exclude: Option<Regex>,
    min_length: u64,
}

impl Selection {
    fn resolve(sel: &ContigSelection) -> anyhow::Result<Self> {
        let mut names: Option<Vec<String>> = sel.names.clone();
        if let Some(path) = &sel.names_file {
            let list = read_names_file(path)?;
            names.get_or_insert_with(Vec::new).extend(list);
        }
        let names = names.map(|list| {
            let mut seen = HashSet::new();
            let ordered: Vec<String> = list
                .into_iter()
                .filter(|n| seen.insert(n.clone()))
                .collect();
            (ordered, seen)
        });
        Ok(Self {
            names,
            exclude: sel.exclude.clone(),
            min_length: sel.min_length,
        })
    }

    fn accepts(&self, raw: &RawContig) -> bool {
        self.accepts_name(&raw.name) && raw.seq.len() as u64 >= self.min_length
    }

    /// The name-based part of the selection (list and exclusion pattern).
    fn accepts_name(&self, name: &str) -> bool {
        self.names
            .as_ref()
            .is_none_or(|(_, set)| set.contains(name))
            && self.exclude.as_ref().is_none_or(|re| !re.is_match(name))
    }
}

/// One name per line; blank lines and `#` comments are ignored; anything after
/// the first whitespace is ignored (so a `.fai` or chrom.sizes file works).
fn read_names_file(path: &Path) -> anyhow::Result<Vec<String>> {
    let text = fs::read_to_string(path)
        .with_context(|| format!("reading --contigs-file {}", path.display()))?;
    Ok(text
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .filter(|n| !n.starts_with('#'))
        .map(str::to_owned)
        .collect())
}

/// Reader thread: read every input in order, check names, apply the
/// selection, and hand contigs to the workers. `required` contigs (those of
/// an island BED) that pass the name selection must be present.
fn read_inputs(
    src: &Inputs,
    sel: &Selection,
    required: &[String],
    work_tx: &Sender<Work>,
    events: &Sender<(u64, Event)>,
    cancel: &AtomicBool,
) {
    let mut seq_no = 0u64;
    let emit = |seq_no: &mut u64, event: Event| {
        let _ = events.send((*seq_no, event));
        *seq_no += 1;
    };
    let mut contig_idx = 0u32;
    let mut skipped = 0u64;
    let mut seen = HashSet::new();
    let mut remaining = sel.names.as_ref().map(|(_, set)| set.clone());

    'inputs: for input in src.paths {
        let reader = match FastaReader::open(input, src.format) {
            Ok(r) => r,
            Err(e) => {
                emit(
                    &mut seq_no,
                    Event::Failed(anyhow!(e).context(format!("opening {}", input.display()))),
                );
                return;
            }
        };
        let mut in_file = 0u64;
        for rec in reader {
            if cancel.load(Ordering::Relaxed) {
                return;
            }
            let raw = match rec {
                Ok(raw) => raw,
                Err(e) => {
                    emit(
                        &mut seq_no,
                        Event::Failed(anyhow!(e).context(format!("reading {}", input.display()))),
                    );
                    return;
                }
            };
            in_file += 1;
            if !seen.insert(raw.name.clone()) {
                emit(
                    &mut seq_no,
                    Event::Failed(anyhow!(
                        "duplicate contig name '{}' (in {}); contig names must be unique across inputs",
                        raw.name,
                        input.display()
                    )),
                );
                return;
            }
            if !sel.accepts(&raw) {
                debug!("skipping contig {} ({} bp)", raw.name, raw.seq.len());
                skipped += 1;
                continue;
            }
            if let Some(rem) = &mut remaining {
                rem.remove(&raw.name);
            }
            let work = Work {
                seq_no,
                contig_idx,
                raw,
            };
            if work_tx.send(work).is_err() {
                return;
            }
            seq_no += 1;
            contig_idx += 1;
            if remaining.as_ref().is_some_and(HashSet::is_empty) {
                // Every requested contig was found; nothing else is needed.
                break 'inputs;
            }
        }
        if in_file == 0 {
            emit(&mut seq_no, Event::EmptyInput(input.display().to_string()));
        }
    }
    let missing = match (&sel.names, &remaining) {
        (Some((ordered, _)), Some(rem)) => ordered
            .iter()
            .filter(|n| rem.contains(*n))
            .cloned()
            .collect(),
        _ => Vec::new(),
    };
    let absent = required
        .iter()
        .filter(|n| sel.accepts_name(n) && !seen.contains(*n))
        .cloned()
        .collect();
    emit(
        &mut seq_no,
        Event::ReaderDone {
            skipped,
            missing,
            absent,
        },
    );
}

/// Totals reported at the end of a run.
#[derive(Debug, Default)]
struct Summary {
    contigs: u64,
    bases: u64,
    islands: u64,
    /// Shores, shelves, open sea and clusters.
    annotation: u64,
    report: NormalizeReport,
}

impl Summary {
    fn add(&mut self, len: u64, features: &[cpgisle_core::region::Feature]) {
        let islands = features
            .iter()
            .filter(|f| f.kind == FeatureKind::Island)
            .count() as u64;
        self.contigs += 1;
        self.bases += len;
        self.islands += islands;
        self.annotation += features.len() as u64 - islands;
    }

    fn log(&self) {
        if self.report.other > 0 {
            warn!(
                "{} non-ACGTN characters (IUPAC codes, gaps, …) were treated as N",
                self.report.other
            );
        }
        if self.report.soft_masked > 0 {
            info!(
                "{} soft-masked bases were treated as N (--mask soft)",
                self.report.soft_masked
            );
        }
        info!(
            "{} contigs, {} bp, {} islands, {} annotation features",
            self.contigs, self.bases, self.islands, self.annotation
        );
    }
}

/// Collector: handle events in reader order, assign IDs, write.
#[allow(clippy::cast_precision_loss)] // Mb in the progress message
fn collect(
    events: &Receiver<(u64, Event)>,
    writer: &mut dyn FeatureWriter,
    bar: Option<&ProgressBar>,
) -> anyhow::Result<Summary> {
    let mut pending: BTreeMap<u64, Event> = BTreeMap::new();
    let mut next = 0u64;
    let mut ids = IdAssigner::new();
    let mut sum = Summary::default();
    for (seq_no, event) in events {
        pending.insert(seq_no, event);
        while let Some(event) = pending.remove(&next) {
            next += 1;
            match event {
                Event::Contig(done) => {
                    let ContigDone {
                        name,
                        len,
                        all_n,
                        report,
                        result,
                    } = *done;
                    if len == 0 {
                        warn!("contig {name} is empty");
                    } else if all_n {
                        warn!("contig {name} consists only of N");
                    }
                    debug!("{name}: {len} bp, {} features", result.features.len());
                    let labels = ids.assign(&result.features);
                    writer
                        .write_contig(&name, &result.features, &labels)
                        .context("writing output")?;
                    sum.report.merge(&report);
                    sum.add(len, &result.features);
                    if let Some(bar) = bar {
                        bar.set_message(format!(
                            "{} contigs, {:.1} Mb, {} islands (last: {name})",
                            sum.contigs,
                            sum.bases as f64 / 1e6,
                            sum.islands
                        ));
                    }
                }
                Event::EmptyInput(input) => warn!("{input}: no sequences found"),
                Event::ReaderDone {
                    skipped,
                    missing,
                    absent,
                } => {
                    if !absent.is_empty() {
                        bail!("islands on {} not in the genome", name_list(&absent));
                    }
                    if skipped > 0 {
                        info!("{skipped} contigs skipped by the contig selection");
                    }
                    if !missing.is_empty() {
                        warn!("requested contigs not found: {}", missing.join(", "));
                    }
                }
                Event::Failed(e) => return Err(e),
            }
        }
    }
    debug_assert!(
        pending.is_empty(),
        "collector missed sequence number {next}"
    );
    Ok(sum)
}
