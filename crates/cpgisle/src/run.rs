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
use cpgisle_core::detect::hmm::{HmmCounts, HmmModel, count_labelled};
use cpgisle_core::detect::{Detector, RawIsland};
use cpgisle_core::measures::IslandBases;
use cpgisle_core::pipeline::{
    ContigResult, PipelineOptions, Target, annotate_contig, process_contig,
};
use cpgisle_core::profile::profile_chunked;
use cpgisle_core::region::IdAssigner;
use cpgisle_core::seq::{ContigView, MaskPolicy, NormalizeReport};
use cpgisle_core::stats::{CompositionSummary, ContigStats, GenomeStats};
use cpgisle_io::hmm_params::{format_params, read_params};
use cpgisle_io::input::bed::{IslandBed, read_chrom_sizes, read_islands};
use cpgisle_io::output::profile::{BedGraph, ProfileFormat, ProfileTsv};
use cpgisle_io::output::stats::StatsWriter;
use cpgisle_io::output::track::render_track;
use cpgisle_io::output::{BgzfOutput, FeatureWriter, SplitWriter, is_bgzip_path, new_writer};
use crossbeam_channel::Receiver;
use indicatif::ProgressBar;
use tracing::{debug, info, warn};

use crate::feed::{Event, Inputs, Work, open_all, produce, resolve_selection};
use crate::progress;
use cpgisle::config::{
    AnnotateConfig, ContigSelection, FitMethod, HmmFitConfig, KmerCounting, OutputConfig,
    OutputTarget, ProfileConfig, ProfileOutput, Reference, RunConfig, StatsConfig, TrackOutput,
};
use cpgisle::held::{Held, HeldContig, kmer_message};
use cpgisle::report::{Level, Summary, check_bounds, check_overlaps, name_list};
use cpgisle::select::Selection;

/// Run `detect` with a validated configuration.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn detect(cfg: &RunConfig) -> anyhow::Result<()> {
    let mut detector = cfg.algorithm.with_model_file()?.detector()?;
    let selection = island_selection(&cfg.selection, cfg.kmer.as_ref())?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.pipeline.chunk_size,
        keep_original: cfg.kmer.is_some() && cfg.mask == MaskPolicy::SoftToN,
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
        kmer: cfg.kmer.as_ref(),
        output: &cfg.output,
        track: cfg.track.as_ref(),
        progress: cfg.progress,
    };
    run_contigs(&job, &pool)
}

/// The contigs islands are reported on; with `kmer`, the length of everything
/// whose k-mers will be counted is measured on the way.
fn island_selection(
    sel: &ContigSelection,
    kmer: Option<&KmerCounting>,
) -> anyhow::Result<Selection> {
    let selection = resolve_selection(sel)?;
    Ok(match kmer {
        Some(k) => selection.measuring_counted(k.exclude.as_ref()),
        None => selection,
    })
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
    let selection = island_selection(&cfg.selection, cfg.kmer.as_ref())?;
    match &cfg.reference {
        Reference::Genome { path, format, mask } => {
            let paths = [path.clone()];
            let src = Inputs {
                paths: &paths,
                format: *format,
                mask: *mask,
                chunk_size: cfg.pipeline.chunk_size,
                keep_original: cfg.kmer.is_some() && *mask == MaskPolicy::SoftToN,
            };
            let job = Job {
                src: &src,
                selection: &selection,
                source: IslandSource::Given {
                    islands: &islands,
                    contigs: &bed.order,
                },
                opts: cfg.pipeline,
                kmer: cfg.kmer.as_ref(),
                output: &cfg.output,
                track: None,
                progress: cfg.progress,
            };
            run_contigs(&job, &worker_pool(cfg.threads)?)
        }
        Reference::ChromSizes(path) => annotate_sizes(cfg, path, &bed, &islands, &selection),
    }
}

/// Run `hmm-fit`: supervised counts or Baum–Welch, then write the
/// parameter file.
///
/// # Errors
/// On unreadable or malformed input, islands outside their contig or on
/// contigs missing from the genome, an invalid fitted model, or write
/// failure.
pub fn hmm_fit(cfg: &HmmFitConfig) -> anyhow::Result<()> {
    let selection = resolve_selection(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let paths = [cfg.genome.clone()];
    let src = Inputs {
        paths: &paths,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.chunk_size,
        keep_original: false,
    };
    let mut comments = vec![cfg.describe()];
    let model = match &cfg.method {
        FitMethod::Labelled(path) => {
            fit_labelled(cfg, path, &src, &selection, &pool, &mut comments)?
        }
        FitMethod::BaumWelch {
            start,
            max_iterations,
            tolerance,
        } => {
            let start = match start {
                Some(p) => read_params(p)?,
                None => HmmModel::durbin(),
            };
            let limits = (*max_iterations, *tolerance);
            fit_baum_welch(cfg, &start, limits, &src, &selection, &pool, &mut comments)?
        }
    };
    let text = format_params(&model, &comments);
    let mut out = open_output(cfg.output.as_ref(), 1)?;
    out.write_all(text.as_bytes())
        .and_then(|()| out.flush())
        .context("writing the parameter file")?;
    Ok(())
}

/// `hmm-fit --islands`: observed counts inside and outside the islands.
fn fit_labelled(
    cfg: &HmmFitConfig,
    path: &Path,
    src: &Inputs,
    selection: &Selection,
    pool: &rayon::ThreadPool,
    comments: &mut Vec<String>,
) -> anyhow::Result<HmmModel> {
    let bed =
        read_islands(path).with_context(|| format!("reading islands from {}", path.display()))?;
    check_overlaps(&bed)?;
    let break_n = cfg.break_n;
    let count = |work: Work| {
        let contig = work.contig();
        let isl = bed
            .by_contig
            .get(&contig.name)
            .map_or(&[][..], Vec::as_slice);
        let len = contig.seq.len() as u64;
        if let Some(&(s, e)) = isl.iter().find(|i| i.1 > len) {
            bail!(
                "island {0}:{s}-{e} extends past the end of contig {0} ({len} bp)",
                contig.name
            );
        }
        Ok(count_labelled(&contig.seq, isl, break_n))
    };
    let parts = map_contigs(src, selection, &bed.order, pool, &count)?;
    let mut total = HmmCounts::default();
    for c in &parts {
        total.merge(c);
    }
    info!("{} islands on {} contigs", bed.count, bed.order.len());
    comments.push(format!(
        "{} islands; {} island and {} background dinucleotides",
        bed.count,
        table_total(&total.island),
        table_total(&total.background)
    ));
    Ok(total.model(cfg.pseudocount)?)
}

/// `hmm-fit --baum-welch`: expectation–maximization from `start`, reading
/// the genome once per iteration; `limits` = (maximum iterations, minimum
/// log-likelihood gain per base).
fn fit_baum_welch(
    cfg: &HmmFitConfig,
    start: &HmmModel,
    (max_iterations, tolerance): (u32, f64),
    src: &Inputs,
    selection: &Selection,
    pool: &rayon::ThreadPool,
    comments: &mut Vec<String>,
) -> anyhow::Result<HmmModel> {
    let (break_n, chunk_size) = (cfg.break_n, cfg.chunk_size);
    let mut model = *start;
    let mut previous: Option<f64> = None;
    let mut outcome = format!("stopped after --max-iterations {max_iterations}");
    for iteration in 1..=max_iterations {
        let m = model;
        let e_step = |work: Work| {
            let contig = work.contig();
            m.expected_counts(&contig.seq, break_n, chunk_size)
                .map_err(|e| anyhow!(e))
        };
        let parts = map_contigs(src, selection, &[], pool, &e_step)?;
        let mut total = HmmCounts::default();
        let mut log_likelihood = 0.0;
        for (c, l) in &parts {
            total.merge(c);
            log_likelihood += l;
        }
        let bases = table_total(&total.island) + table_total(&total.background);
        if bases <= 0.0 {
            bail!("no ACGT dinucleotides to fit");
        }
        model = total.model(cfg.pseudocount)?;
        info!(
            "Baum–Welch iteration {iteration}: log-likelihood {log_likelihood:.6} \
             ({:.8} per base); island length {:.1}, background length {:.1}",
            log_likelihood / bases,
            model.island_length,
            model.background_length
        );
        let gain = previous.map(|p| (log_likelihood - p) / bases);
        previous = Some(log_likelihood);
        if gain.is_some_and(|g| g < tolerance) {
            outcome = format!(
                "converged after {iteration} iterations (gain below {tolerance:e} per base)"
            );
            break;
        }
    }
    comments.push(format!(
        "Baum–Welch {outcome}; last log-likelihood {:.6}",
        previous.unwrap_or(f64::NAN)
    ));
    Ok(model)
}

/// Sum of a count table.
fn table_total(t: &[[f64; 4]; 4]) -> f64 {
    t.iter().flatten().sum()
}

/// Process every selected contig on the workers and return the results in
/// input order. `required` contigs (those of an island BED) must be in the
/// inputs.
fn map_contigs<T: Send>(
    src: &Inputs,
    sel: &Selection,
    required: &[String],
    pool: &rayon::ThreadPool,
    process: &(dyn Fn(Work) -> anyhow::Result<T> + Sync),
) -> anyhow::Result<Vec<T>> {
    let (tx, rx) = crossbeam_channel::unbounded::<(u64, Event<T>)>();
    let cancel = AtomicBool::new(false);
    let sources = open_all(src)?;
    let mut events: Vec<(u64, Event<T>)> = std::thread::scope(|s| {
        let cancel = &cancel;
        s.spawn(move || produce(src, sources, sel, required, pool, &tx, cancel, process));
        rx.iter().collect()
    });
    events.sort_unstable_by_key(|(seq_no, _)| *seq_no);
    let mut out = Vec::new();
    for (_, event) in events {
        match event {
            Event::Contig(c) => out.push(c),
            Event::Failed(e) => return Err(e),
            Event::EmptyInput(input) => warn!("{input}: no sequences found"),
            Event::ReaderDone {
                skipped,
                missing,
                absent,
                ..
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
        }
    }
    Ok(out)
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
    log_summary(&sum);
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
                let path = o.prefix_file(prefix, kind);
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
    /// K-mer counting, if the copy numbers are needed.
    kmer: Option<&'a KmerCounting>,
    output: &'a OutputConfig,
    /// Score track output (`detect hmm --track`).
    track: Option<&'a TrackOutput>,
    progress: bool,
}

/// Read, process and write every selected contig with the threaded
/// pipeline (module docs).
fn run_contigs(job: &Job, pool: &rayon::ThreadPool) -> anyhow::Result<()> {
    let sources = open_all(job.src)?;
    let mut writer = open_writer(job.output, pool.current_num_threads())?;
    writer.begin().context("writing output")?;
    let mut track = match job.track {
        Some(t) => {
            let mut out = open_output(t.path.as_ref(), pool.current_num_threads())?;
            if let Some(line) = &t.track_line {
                writeln!(out, "{line}").context("writing the track")?;
            }
            Some(out)
        }
        None => None,
    };
    let bar = job.progress.then(progress::start);

    let (event_tx, event_rx) = crossbeam_channel::unbounded::<(u64, Event<ContigDone>)>();
    let cancel = AtomicBool::new(false);
    let worker = Worker {
        source: job.source,
        // The filter comes before flanks, open sea and clusters.
        opts: if job.kmer.is_some_and(|k| k.max_copies.is_some()) {
            job.opts.islands_only()
        } else {
            job.opts
        },
        kmer: job.kmer.is_some(),
        render_track: job.track.map(|t| usize::from(t.decimals)),
    };
    let required = match job.source {
        IslandSource::Given { contigs, .. } => contigs,
        IslandSource::Detect(_) => &[],
    };
    let process = |work: Work| worker.process(work);
    let mut held = job.kmer.map(|_| Held::default());

    let summary = std::thread::scope(|s| {
        let cancel = &cancel;
        let (src, selection) = (job.src, job.selection);
        s.spawn(move || {
            produce(
                src, sources, selection, required, pool, &event_tx, cancel, &process,
            );
        });
        let summary = collect(
            &event_rx,
            writer.as_mut(),
            held.as_mut(),
            track.as_deref_mut(),
            bar,
        );
        if summary.is_err() {
            cancel.store(true, Ordering::Relaxed);
        }
        drop(event_rx);
        summary
    });
    let summary = summary.and_then(|mut summary| {
        if let (Some(held), Some(kmer)) = (held, job.kmer) {
            write_with_copies(held, kmer, job, pool, bar, writer.as_mut(), &mut summary)?;
        }
        Ok(summary)
    });
    if let Some(bar) = bar {
        bar.finish_and_clear();
    }
    let summary = summary?;
    writer.finish().context("writing output")?;
    if let Some(mut t) = track {
        t.flush().context("writing the track")?;
    }
    log_summary(&summary);
    Ok(())
}

/// The later passes (DESIGN §8.6): count the k-mers of the held islands in
/// the whole input, unmasked; with `--max-kmer-copies`, drop islands and read
/// the contigs again to annotate those left; then write the features.
fn write_with_copies(
    mut held: Held,
    kmer: &KmerCounting,
    job: &Job,
    pool: &rayon::ThreadPool,
    bar: Option<&ProgressBar>,
    writer: &mut dyn FeatureWriter,
    summary: &mut Summary,
) -> anyhow::Result<()> {
    let progress = |msg: &'static str| {
        if let Some(bar) = bar {
            bar.set_message(msg);
        }
    };
    progress("counting k-mers (second pass)");
    let table = pool.install(|| held.table())?;
    let src = Inputs {
        mask: MaskPolicy::Ignore,
        keep_original: false,
        ..*job.src
    };
    let chunk_size = src.chunk_size;
    let count = |work: Work| Ok(table.count(&work.contig().seq, chunk_size));
    let counted = pre_pass(
        &src,
        &Selection::counted(kmer.exclude.as_ref()),
        pool,
        &count,
    )
    .context("counting k-mers")?;
    info!("{}", kmer_message(&table, counted.iter().sum()));
    pool.install(|| held.fill(&table));
    if let Some(max) = kmer.max_copies {
        // Not inside `warn!`, which skips its arguments with `--quiet`.
        let filtered = held.filter(max);
        warn!("{}", filtered.message(max));
        if job.opts.annotates() {
            progress("annotating the islands left (third pass)");
            let src = Inputs {
                keep_original: false,
                ..*job.src
            };
            let annotate = |work: Work| {
                let contig_idx = work.contig_idx;
                let contig = work.contig();
                let target = Target {
                    contig_idx,
                    len: contig.seq.len() as u64,
                    seq: Some(&contig.seq),
                    algorithm: job.source.algorithm(),
                };
                held.annotated(&contig.name, &target, &job.opts)
            };
            let features = pre_pass(&src, &job.selection.without_counted(), pool, &annotate)
                .context("annotating the islands left")?;
            held.replace(features)?;
        }
        summary.recount(held.contigs().iter().map(|c| &c.features[..]));
    }
    held.label();
    held.write(writer)
}

/// Run `stats`: the composition of every selected contig, in input order,
/// then a `#total` line.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn stats(cfg: &StatsConfig) -> anyhow::Result<()> {
    let selection = resolve_selection(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.chunk_size,
        keep_original: false,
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
    let selection = resolve_selection(&cfg.selection)?;
    let pool = worker_pool(cfg.threads)?;
    let src = Inputs {
        paths: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.chunk_size,
        keep_original: false,
    };
    let sources = open_all(&src)?;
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
                let path = ProfileConfig::prefix_file(prefix, m);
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
        s.spawn(move || produce(src, sources, selection, &[], pool, &tx, cancel, &process));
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
    let chunk_size = src.chunk_size;
    let process = |work: Work| {
        let contig = work.contig();
        Ok(ContigStats::compute_chunked(
            &contig.name,
            &contig.seq,
            chunk_size,
        ))
    };
    let mut stats = GenomeStats::default();
    for contig in pre_pass(src, sel, pool, &process).context("genome statistics pre-pass")? {
        stats.push(contig);
    }
    Ok(stats)
}

/// Process every selected contig on the workers and return the results in
/// input order, without the messages of the main pass (which repeats the
/// reading, or came before).
fn pre_pass<T: Send>(
    src: &Inputs,
    sel: &Selection,
    pool: &rayon::ThreadPool,
    process: &(dyn Fn(Work) -> anyhow::Result<T> + Sync),
) -> anyhow::Result<Vec<T>> {
    let (tx, rx) = crossbeam_channel::unbounded::<(u64, Event<T>)>();
    let cancel = AtomicBool::new(false);
    let sources = open_all(src)?;
    let mut events: Vec<(u64, Event<T>)> = std::thread::scope(|s| {
        let cancel = &cancel;
        s.spawn(move || produce(src, sources, sel, &[], pool, &tx, cancel, process));
        rx.iter().collect()
    });
    events.sort_unstable_by_key(|(seq_no, _)| *seq_no);
    let mut out = Vec::new();
    for (_, event) in events {
        match event {
            Event::Contig(c) => out.push(c),
            Event::Failed(e) => return Err(e),
            Event::EmptyInput(_) | Event::ReaderDone { .. } => {}
        }
    }
    Ok(out)
}

struct ContigDone {
    name: String,
    len: u64,
    all_n: bool,
    report: NormalizeReport,
    result: ContigResult,
    /// The islands' bases, for the k-mer counts.
    bases: Option<IslandBases>,
    /// The score track rendered as bedGraph (`--track`).
    track_text: Option<Vec<u8>>,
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

impl IslandSource<'_> {
    /// The algorithm name of the features.
    fn algorithm(self) -> &'static str {
        match self {
            Self::Detect(detector) => detector.name(),
            Self::Given { .. } => EXTERNAL,
        }
    }
}

/// Worker-side processing of one contig.
#[derive(Clone, Copy)]
struct Worker<'a> {
    source: IslandSource<'a>,
    opts: PipelineOptions,
    /// Keep the islands' bases for the k-mer counts.
    kmer: bool,
    /// Render the detector's score track with this many decimals
    /// (`--track`).
    render_track: Option<usize>,
}

impl Worker<'_> {
    fn process(self, work: Work) -> anyhow::Result<ContigDone> {
        let contig_idx = work.contig_idx;
        let (contig, original) = work.contig_with_original(self.kmer);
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
        let mut result = result.with_context(|| format!("processing contig {}", contig.name))?;
        let track_text = self.render_track.map(|decimals| {
            let mut out = Vec::new();
            if let Some(t) = result.track.take() {
                render_track(&contig.name, &t, decimals, &mut out);
            }
            out
        });
        let bases = self.kmer.then(|| {
            let seq = original.as_ref().unwrap_or(&contig.seq);
            IslandBases::new(seq, &result.features)
        });
        Ok(ContigDone {
            all_n: contig.seq.iter().all(|&b| b == b'N'),
            len: contig.seq.len() as u64,
            report: contig.report,
            result,
            bases,
            track_text,
            name: contig.name,
        })
    }
}

/// Log the end-of-run summary.
fn log_summary(sum: &Summary) {
    for (level, msg) in sum.messages() {
        match level {
            Level::Warn => warn!("{msg}"),
            Level::Info => info!("{msg}"),
        }
    }
}

/// Collector: handle events in reader order, assign IDs, write (or hold, if
/// the k-mers must be counted first).
#[allow(clippy::cast_precision_loss)] // Mb in the progress message
fn collect(
    events: &Receiver<(u64, Event<ContigDone>)>,
    writer: &mut dyn FeatureWriter,
    mut held: Option<&mut Held>,
    mut track: Option<&mut (dyn Write + '_)>,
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
                        bases,
                        track_text,
                    } = done;
                    if len == 0 {
                        warn!("contig {name} is empty");
                    } else if all_n {
                        warn!("contig {name} consists only of N");
                    }
                    debug!("{name}: {len} bp, {} features", result.features.len());
                    sum.add(len, &result.features);
                    if let (Some(held), Some(bases)) = (held.as_deref_mut(), bases) {
                        held.push(HeldContig {
                            name: name.clone(),
                            len,
                            features: result.features,
                            bases,
                            labels: Vec::new(),
                        });
                    } else {
                        let labels = ids.assign(&result.features);
                        writer
                            .write_contig(&name, &result.features, &labels)
                            .context("writing output")?;
                    }
                    if let (Some(out), Some(text)) = (track.as_deref_mut(), &track_text) {
                        out.write_all(text).context("writing the track")?;
                    }
                    sum.report.merge(&report);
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
                    counted_len,
                } => {
                    if let Some(held) = held.as_deref_mut() {
                        held.counted_len = counted_len;
                    }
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
