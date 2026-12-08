//! `detect`, `annotate`, `stats` and `profile` runners. `detect` and `annotate --genome`
//! (DESIGN §8.1, §8.2):
//!
//! ```text
//! feed (feed.rs) ──────────▶ rayon workers ──────────▶ collector (this thread)
//!   opens inputs, selects     normalize, detect          reorders by input order,
//!   contigs, duplicate check  (or take BED islands),     assigns IDs, writes
//!   (reader thread, or LPT    merge, flank, cluster
//!   over indexed inputs)
//! ```
//!
//! Every message carries a sequence number assigned in input order, and the
//! collector handles messages strictly in that order. Output, IDs and
//! warnings are therefore identical for any number of threads and either way
//! of reading (invariant 6).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::{Context, anyhow, bail};
use cpgisle_core::detect::{Detector, RawIsland};
use cpgisle_core::pipeline::{
    ContigResult, PipelineOptions, Target, annotate_contig, process_contig,
};
use cpgisle_core::profile::profile_chunked;
use cpgisle_core::region::{FeatureKind, IdAssigner};
use cpgisle_core::seq::{ContigView, NormalizeReport};
use cpgisle_core::stats::{CompositionSummary, ContigStats, GenomeStats};
use cpgisle_io::input::bed::{IslandBed, read_chrom_sizes, read_islands};
use cpgisle_io::output::profile::{BedGraph, ProfileFormat, ProfileTsv};
use cpgisle_io::output::stats::StatsWriter;
use cpgisle_io::output::{
    BgzfOutput, FeatureWriter, SplitWriter, is_bgzip_path, kind_file_part, new_writer,
};
use crossbeam_channel::Receiver;
use indicatif::ProgressBar;
use tracing::{debug, info, warn};

use crate::config::{
    AnnotateConfig, OutputConfig, OutputTarget, ProfileConfig, ProfileOutput, Reference, RunConfig,
    StatsConfig,
};
use crate::feed::{Event, Inputs, Selection, Work, produce};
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
        chunk_size: cfg.pipeline.chunk_size,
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
                chunk_size: cfg.pipeline.chunk_size,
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
    let mut writer = open_writer(&cfg.output, 1)?;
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
fn open_writer(o: &OutputConfig, threads: usize) -> anyhow::Result<Box<dyn FeatureWriter>> {
    Ok(match &o.target {
        OutputTarget::Single(path) => new_writer(
            o.format,
            o.writer_options(None),
            open_output(path.as_ref(), threads)?,
        ),
        OutputTarget::Prefix(prefix) => {
            let mut parts = Vec::with_capacity(o.kinds.len());
            for &kind in &o.kinds {
                let path = PathBuf::from(format!(
                    "{prefix}.{}.{}",
                    kind_file_part(kind),
                    o.format.extension()
                ));
                let out = open_output(Some(&path), threads)?;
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
    let mut writer = open_writer(job.output, pool.current_num_threads())?;
    writer.begin().context("writing output")?;
    let bar = job.progress.then(progress::start);

    let (event_tx, event_rx) = crossbeam_channel::unbounded::<(u64, Event<ContigDone>)>();
    let cancel = AtomicBool::new(false);
    let worker = Worker {
        source: job.source,
        opts: job.opts,
    };
    let required = match job.source {
        IslandSource::Given { contigs, .. } => contigs,
        IslandSource::Detect(_) => &[],
    };
    let process = |work: Work| worker.process(work);

    let summary = std::thread::scope(|s| {
        let cancel = &cancel;
        let (src, selection) = (job.src, job.selection);
        s.spawn(move || {
            produce(src, selection, required, pool, &event_tx, cancel, &process);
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
        chunk_size: cfg.chunk_size,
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
    let mut w = StatsWriter::new(open_output(
        cfg.output.as_ref(),
        pool.current_num_threads(),
    )?);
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

/// Run `profile`: sliding-window metrics of every selected contig, in input
/// order, as TSV or bedGraph.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn profile_run(cfg: &ProfileConfig) -> anyhow::Result<()> {
    let selection = Selection::resolve(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.chunk_size,
    };
    // One renderer per output file; workers render every contig for each.
    let threads = pool.current_num_threads();
    let bedgraph = |m| -> Box<dyn ProfileFormat> {
        Box::new(BedGraph::new(
            m,
            cfg.formula,
            cfg.track_line.then(|| cfg.track_line(m)),
        ))
    };
    let outputs: Vec<(Box<dyn ProfileFormat>, Box<dyn Write>)> = match &cfg.output {
        ProfileOutput::Tsv(path) => vec![(
            Box::new(ProfileTsv::new(
                cfg.metrics.clone(),
                cfg.formula,
                cfg.provenance.clone(),
            )),
            open_output(path.as_ref(), threads)?,
        )],
        ProfileOutput::BedGraph(path) => {
            vec![(
                bedgraph(cfg.metrics[0]),
                open_output(path.as_ref(), threads)?,
            )]
        }
        ProfileOutput::BedGraphPrefix(prefix) => {
            let mut v = Vec::new();
            for &m in &cfg.metrics {
                let path = PathBuf::from(format!("{prefix}.{}.bedgraph", m.cli_name()));
                v.push((bedgraph(m), open_output(Some(&path), threads)?));
            }
            v
        }
    };
    let (formats, mut sinks): (Vec<_>, Vec<_>) = outputs.into_iter().unzip();
    let mut buf = Vec::new();
    for (format, out) in formats.iter().zip(&mut sinks) {
        buf.clear();
        format.header(&mut buf);
        out.write_all(&buf).context("writing output")?;
    }

    let (tx, rx) = crossbeam_channel::unbounded::<(u64, Event<RenderedProfile>)>();
    let cancel = AtomicBool::new(false);
    let (params, chunk_size) = (cfg.params, cfg.chunk_size);
    let process = |work: Work| {
        let contig = work.contig();
        let p = profile_chunked(&contig.seq, params, chunk_size);
        let text = formats
            .iter()
            .map(|f| {
                let mut out = Vec::new();
                f.contig(&contig.name, &p, &mut out);
                out
            })
            .collect();
        Ok(RenderedProfile {
            name: contig.name,
            windows: p.windows.len(),
            text,
        })
    };
    let result = std::thread::scope(|s| {
        let cancel = &cancel;
        let (src, selection, pool) = (&src, &selection, &pool);
        s.spawn(move || produce(src, selection, &[], pool, &tx, cancel, &process));
        let r = collect_profiles(&rx, &mut sinks, params.window);
        if r.is_err() {
            cancel.store(true, Ordering::Relaxed);
        }
        drop(rx);
        r
    });
    result?;
    for out in &mut sinks {
        out.flush().context("writing output")?;
    }
    Ok(())
}

/// One contig's profile, rendered by a worker: one text per output file.
struct RenderedProfile {
    name: String,
    windows: usize,
    text: Vec<Vec<u8>>,
}

/// Collector of `profile`: write the rendered contigs in input order.
fn collect_profiles(
    events: &Receiver<(u64, Event<RenderedProfile>)>,
    sinks: &mut [Box<dyn Write>],
    window: u64,
) -> anyhow::Result<()> {
    let mut pending = BTreeMap::new();
    let mut next = 0u64;
    let (mut contigs, mut windows, mut short) = (0u64, 0u64, 0u64);
    for (seq_no, event) in events {
        pending.insert(seq_no, event);
        while let Some(event) = pending.remove(&next) {
            next += 1;
            match event {
                Event::Contig(p) => {
                    contigs += 1;
                    windows += p.windows as u64;
                    if p.windows == 0 {
                        debug!("contig {} is shorter than the window ({window} bp)", p.name);
                        short += 1;
                    }
                    for (sink, text) in sinks.iter_mut().zip(&p.text) {
                        sink.write_all(text).context("writing output")?;
                    }
                }
                Event::EmptyInput(input) => warn!("{input}: no sequences found"),
                Event::ReaderDone {
                    skipped, missing, ..
                } => {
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
    if short > 0 {
        info!("{short} contigs are shorter than the window ({window} bp) and have no windows");
    }
    info!("{contigs} contigs, {windows} windows");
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

/// Standard output, or a file; bgzip-compressed if the name ends in `.gz`
/// or `.bgz`.
fn open_output(path: Option<&PathBuf>, threads: usize) -> anyhow::Result<Box<dyn Write>> {
    Ok(match path {
        None => Box::new(io::stdout().lock()),
        Some(path) => {
            let file =
                File::create(path).with_context(|| format!("creating {}", path.display()))?;
            if is_bgzip_path(path) {
                Box::new(BgzfOutput::new(file, threads))
            } else {
                Box::new(file)
            }
        }
    })
}

/// Statistics of every selected contig (the `stats` subcommand, and the
/// genome-stats pre-pass of DESIGN §8.3), computed on the workers and folded
/// in input order.
fn genome_stats(
    src: &Inputs,
    sel: &Selection,
    pool: &rayon::ThreadPool,
) -> anyhow::Result<GenomeStats> {
    let (tx, rx) = crossbeam_channel::unbounded::<(u64, Event<ContigStats>)>();
    let chunk_size = src.chunk_size;
    let cancel = AtomicBool::new(false);
    let process = |work: Work| {
        let contig = work.contig();
        Ok(ContigStats::compute_chunked(
            &contig.name,
            &contig.seq,
            chunk_size,
        ))
    };
    let mut events: Vec<(u64, Event<ContigStats>)> = std::thread::scope(|s| {
        let cancel = &cancel;
        s.spawn(move || produce(src, sel, &[], pool, &tx, cancel, &process));
        rx.iter().collect()
    });
    events.sort_unstable_by_key(|(seq_no, _)| *seq_no);
    let mut per_contig = Vec::new();
    for (_, event) in events {
        match event {
            Event::Contig(c) => per_contig.push(c),
            Event::Failed(e) => return Err(e.context("genome statistics pre-pass")),
            Event::EmptyInput(_) | Event::ReaderDone { .. } => {}
        }
    }
    let mut stats = GenomeStats::default();
    for contig in per_contig {
        stats.push(contig);
    }
    Ok(stats)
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
}

impl Worker<'_> {
    fn process(self, work: Work) -> anyhow::Result<ContigDone> {
        let contig_idx = work.contig_idx;
        let contig = work.contig();
        let view = ContigView::whole(&contig.name, &contig.seq);
        let result = match self.source {
            IslandSource::Detect(detector) => {
                process_contig(&view, contig_idx, detector, &self.opts).map_err(|e| anyhow!(e))
            }
            IslandSource::Given { islands, .. } => {
                let isl = islands.get(&contig.name).map_or(&[][..], Vec::as_slice);
                let len = contig.seq.len() as u64;
                check_bounds(&contig.name, isl, len).map(|()| {
                    let target = Target {
                        contig_idx,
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
        let result = result.with_context(|| format!("processing contig {}", contig.name))?;
        Ok(ContigDone {
            all_n: contig.seq.iter().all(|&b| b == b'N'),
            len: contig.seq.len() as u64,
            report: contig.report,
            result,
            name: contig.name,
        })
    }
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
    events: &Receiver<(u64, Event<ContigDone>)>,
    writer: &mut dyn FeatureWriter,
    bar: Option<&ProgressBar>,
) -> anyhow::Result<Summary> {
    let mut pending: BTreeMap<u64, Event<ContigDone>> = BTreeMap::new();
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
                    } = done;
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
