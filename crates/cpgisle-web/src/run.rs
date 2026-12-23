//! The runner of the web version: `detect` and `annotate` on one thread,
//! contig by contig in input order (DESIGN §16).
//!
//! It follows the binary's runner (`crates/cpgisle/src/run.rs`) step by
//! step (selection and admission, genome-statistics pre-pass, per-contig
//! pipeline, ID assignment in output order, the same writers), so the
//! outputs are byte-identical; `crates/cpgisle/tests/web.rs` checks this.

use std::collections::HashMap;
use std::io::{self, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use anyhow::{Context, anyhow, bail};
use clap::error::ErrorKind;
use clap::{CommandFactory, Parser};
use cpgisle::cli::{Cli, Command};
use cpgisle::config::{
    AlgorithmParams, AnnotateConfig, KmerCounting, OutputConfig, OutputTarget, Reference,
    RunConfig, TrackOutput, UsageError,
};
use cpgisle::held::{Held, HeldContig, kmer_message};
pub use cpgisle::report::Level;
use cpgisle::report::{Summary, check_bounds, check_overlaps, name_list};
use cpgisle::select::{Admission, AdmissionReport, Selection};
use cpgisle_core::detect::RawIsland;
use cpgisle_core::measures::IslandBases;
use cpgisle_core::pipeline::{
    ContigResult, PipelineOptions, Target, annotate_contig, process_contig,
};
use cpgisle_core::profile::{Metric, ProfileParams, profile};
use cpgisle_core::region::{Feature, FeatureLabels, IdAssigner};
use cpgisle_core::seq::MaskPolicy;
use cpgisle_core::seq::{ContigView, normalize_chunked};
use cpgisle_core::stats::{ContigStats, GenomeStats, ObsExpFormula};
use cpgisle_io::hmm_params::parse_params;
use cpgisle_io::input::bed::{IslandBed, parse_chrom_sizes, parse_islands};
use cpgisle_io::input::{ByteSource, Contig, InputFormat, RawContig, Source, open_byte_source};
use cpgisle_io::output::track::render_track;
use cpgisle_io::output::{
    BgzfOutput, FeatureWriter, SplitWriter, is_bgzip_path, kind_file_part, new_writer,
};
use serde_json::{Value, json};

use crate::files::FileSet;

/// Features kept for the page's table and plot; the output files always
/// have all of them.
pub const MAX_VIEW_FEATURES: usize = 200_000;

/// Bins of the per-contig GC and obs/exp plot data.
const PLOT_BINS: u64 = 1000;

/// Smallest plot bin (bp).
const MIN_PLOT_BIN: u64 = 50;

/// Algorithm label of islands read from a BED file (as in the binary).
const EXTERNAL: &str = ".";

/// An output file of a run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OutputFile {
    /// Name, as on the command line (`-o`, `--prefix`, `--track`).
    pub name: String,
    /// Content.
    pub data: Vec<u8>,
}

/// Result of a successful run.
#[derive(Debug, Clone)]
pub struct RunOutput {
    /// Output files, in the order the CLI creates them.
    pub outputs: Vec<OutputFile>,
    /// Warnings and information, in the order the CLI logs them.
    pub messages: Vec<(Level, String)>,
    /// Data for the page: contigs with their features (at most
    /// [`MAX_VIEW_FEATURES`] in all) and binned GC / obs/exp.
    pub view: Value,
    /// Text to show instead of a run (`--help`, `--version`).
    pub text: Option<String>,
}

/// A failed run.
#[derive(Debug, Clone)]
pub struct RunFailure {
    /// The error, as the CLI prints it.
    pub error: String,
    /// True for command-line errors (the CLI's exit code 2).
    pub usage: bool,
    /// Messages logged before the failure.
    pub messages: Vec<(Level, String)>,
}

/// Run a `cpgisle` command line (without the program name) on `files`.
/// `progress` receives a short status line per contig.
///
/// # Errors
/// As the CLI: usage errors, unreadable or malformed input, and so on.
pub fn run(
    args: &[String],
    files: &dyn FileSet,
    progress: &mut dyn FnMut(&str),
) -> Result<RunOutput, RunFailure> {
    let usage = |error: String| RunFailure {
        error,
        usage: true,
        messages: Vec::new(),
    };
    let command_line = std::iter::once("cpgisle".to_owned()).chain(args.iter().cloned());
    let cli = match Cli::try_parse_from(command_line) {
        Ok(cli) => cli,
        Err(e) if matches!(e.kind(), ErrorKind::DisplayHelp | ErrorKind::DisplayVersion) => {
            return Ok(RunOutput {
                outputs: Vec::new(),
                messages: Vec::new(),
                view: json!({ "contigs": [], "truncated": false }),
                text: Some(e.render().to_string()),
            });
        }
        Err(e) => return Err(usage(e.render().to_string())),
    };
    let render = |e: UsageError| Cli::command().error(e.kind, e.msg).render().to_string();
    let mut ctx = Ctx {
        files,
        progress,
        messages: Vec::new(),
        outputs: Vec::new(),
        view: View::default(),
    };
    let result = match &cli.command {
        Command::Detect { algorithm } => {
            let cfg = RunConfig::from_detect(algorithm).map_err(|e| usage(render(e)))?;
            detect(&cfg, &mut ctx)
        }
        Command::Annotate(a) => {
            let cfg = AnnotateConfig::from_args(a).map_err(|e| usage(render(e)))?;
            annotate(&cfg, &mut ctx)
        }
        Command::Stats(_) | Command::Profile(_) | Command::HmmFit(_) => Err(anyhow!(
            "the web version runs `detect` and `annotate`; use the command-line tool for this subcommand"
        )),
    };
    match result {
        Ok(()) => Ok(RunOutput {
            outputs: ctx
                .outputs
                .into_iter()
                .map(|(name, sink)| OutputFile {
                    name,
                    data: sink.take(),
                })
                .collect(),
            messages: ctx.messages,
            view: ctx.view.into_json(),
            text: None,
        }),
        Err(e) => Err(RunFailure {
            error: format!("{e:#}"),
            usage: false,
            messages: ctx.messages,
        }),
    }
}

/// An in-memory output file.
#[derive(Debug, Clone, Default)]
struct Sink(Arc<Mutex<Vec<u8>>>);

impl Sink {
    fn take(&self) -> Vec<u8> {
        self.0
            .lock()
            .map(|mut v| std::mem::take(&mut *v))
            .unwrap_or_default()
    }
}

impl Write for Sink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0
            .lock()
            .map_err(|_| io::Error::other("output buffer poisoned"))?
            .extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// State of one run.
struct Ctx<'a> {
    files: &'a dyn FileSet,
    progress: &'a mut dyn FnMut(&str),
    messages: Vec<(Level, String)>,
    outputs: Vec<(String, Sink)>,
    view: View,
}

/// How the sequence inputs are read.
struct Reading<'a> {
    inputs: &'a [PathBuf],
    format: InputFormat,
    mask: MaskPolicy,
    chunk_size: u64,
    /// Pass on the bases as read if soft-masked bases become N.
    keep_original: bool,
}

/// A normalized contig and, on request, its bases before soft-masking.
struct Loaded {
    contig: Contig,
    original: Option<Vec<u8>>,
}

impl Reading<'_> {
    /// Normalize a contig.
    fn load(&self, raw: RawContig) -> Loaded {
        let RawContig { name, mut seq } = raw;
        let original = self.keep_original.then(|| seq.clone());
        let report = normalize_chunked(&mut seq, self.mask, self.chunk_size);
        Loaded {
            contig: Contig { name, seq, report },
            original,
        }
    }
}

impl Ctx<'_> {
    fn warn(&mut self, msg: String) {
        self.messages.push((Level::Warn, msg));
    }

    fn info(&mut self, msg: String) {
        self.messages.push((Level::Info, msg));
    }

    /// The file a command-line path names.
    fn source(&self, path: &Path) -> anyhow::Result<Box<dyn ByteSource>> {
        if path.as_os_str() == "-" {
            bail!("standard input is not available in the web version; add the file to the page");
        }
        let name = path.to_string_lossy();
        self.files
            .get(&name)
            .ok_or_else(|| anyhow!("{name}: no such file; add it to the page"))
    }

    /// A buffered stream of a command-line path.
    fn stream(
        &self,
        path: &Path,
    ) -> anyhow::Result<BufReader<Box<dyn cpgisle_io::input::ReadSeek>>> {
        let src = self.source(path)?;
        let stream = src
            .open()
            .with_context(|| format!("opening {}", path.display()))?;
        Ok(BufReader::new(stream))
    }

    /// The whole text of a command-line path.
    fn read_text(&self, path: &Path) -> anyhow::Result<String> {
        let mut text = String::new();
        self.stream(path)?
            .read_to_string(&mut text)
            .with_context(|| format!("reading {}", path.display()))?;
        Ok(text)
    }

    /// A new output file; bgzip-compressed if the name ends in `.gz` or
    /// `.bgz` (as the CLI's `open_output`, on one thread).
    fn create(&mut self, name: &str) -> Box<dyn Write> {
        let sink = Sink::default();
        self.outputs.retain(|(n, _)| n != name);
        self.outputs.push((name.to_owned(), sink.clone()));
        if is_bgzip_path(Path::new(name)) {
            Box::new(BgzfOutput::new(sink, 1))
        } else {
            Box::new(sink)
        }
    }

    /// The feature writer(s): one stream, or one file per kind (the CLI's
    /// `open_writer`). Standard output becomes `cpgisle.<ext>`.
    fn open_writer(&mut self, o: &OutputConfig) -> Box<dyn FeatureWriter> {
        match &o.target {
            OutputTarget::Single(path) => {
                let name = path.as_ref().map_or_else(
                    || format!("cpgisle.{}", o.format.extension()),
                    |p| p.display().to_string(),
                );
                let out = self.create(&name);
                new_writer(o.format, o.writer_options(None), out)
            }
            OutputTarget::Prefix(prefix) => {
                let mut parts = Vec::with_capacity(o.kinds.len());
                for &kind in &o.kinds {
                    let name =
                        format!("{prefix}.{}.{}", kind_file_part(kind), o.format.extension());
                    let out = self.create(&name);
                    parts.push((
                        kind,
                        new_writer(o.format, o.writer_options(Some(kind)), out),
                    ));
                }
                Box::new(SplitWriter::new(parts))
            }
        }
    }

    /// Read every input in order and call `f` with each admitted contig,
    /// normalized (the binary's sequential reader and its collector's
    /// handling of the reader events). With `report`, end-of-input messages
    /// are logged and `required` contigs (of an island BED) must be present.
    /// Returns the total length of the sequences whose k-mers will be counted.
    fn read_contigs(
        &mut self,
        r: &Reading,
        sel: &Selection,
        required: &[String],
        report: bool,
        f: &mut dyn FnMut(&mut Self, u32, Loaded) -> anyhow::Result<()>,
    ) -> anyhow::Result<u64> {
        let mut sources = Vec::with_capacity(r.inputs.len());
        for p in r.inputs {
            let src = self.source(p)?;
            sources.push(
                open_byte_source(src, r.format)
                    .with_context(|| format!("opening {}", p.display()))?,
            );
        }
        let mut adm = Admission::new(sel);
        'inputs: for source in sources {
            let input = source.input().to_owned();
            let mut in_file = 0u64;
            match source {
                Source::Stream(reader) => {
                    for rec in reader {
                        let raw =
                            rec.map_err(|e| anyhow!(e).context(format!("reading {input}")))?;
                        in_file += 1;
                        let len = raw.seq.len() as u64;
                        if let Some(idx) = adm.admit(&raw.name, len, &input)? {
                            f(self, idx, r.load(raw))?;
                            if adm.all_found() {
                                break 'inputs;
                            }
                        }
                    }
                }
                Source::Indexed(ra) => {
                    for (i, info) in ra.contigs().iter().enumerate() {
                        in_file += 1;
                        if let Some(idx) = adm.admit(&info.name, info.len, &input)? {
                            let loaded = if r.keep_original {
                                ra.read(i).map(|raw| r.load(raw))
                            } else {
                                ra.read_normalized(i, r.mask, r.chunk_size)
                                    .map(|contig| Loaded {
                                        contig,
                                        original: None,
                                    })
                            }
                            .with_context(|| format!("reading {input}"))?;
                            f(self, idx, loaded)?;
                            if adm.all_found() {
                                break 'inputs;
                            }
                        }
                    }
                }
            }
            if in_file == 0 && report {
                self.warn(format!("{input}: no sequences found"));
            }
        }
        let AdmissionReport {
            skipped,
            missing,
            absent,
            counted_len,
        } = adm.done(required);
        if report {
            if !absent.is_empty() {
                bail!("islands on {} not in the genome", name_list(&absent));
            }
            if skipped > 0 {
                self.info(format!("{skipped} contigs skipped by the contig selection"));
            }
            if !missing.is_empty() {
                self.warn(format!(
                    "requested contigs not found: {}",
                    missing.join(", ")
                ));
            }
        }
        Ok(counted_len)
    }

    /// Resolve the contig selection, reading `--contigs-file` from the page.
    fn selection(&self, sel: &cpgisle::config::ContigSelection) -> anyhow::Result<Selection> {
        let text = match &sel.names_file {
            Some(path) => Some(
                self.read_text(path)
                    .with_context(|| format!("reading --contigs-file {}", path.display()))?,
            ),
            None => None,
        };
        Ok(Selection::resolve(sel, text.as_deref()))
    }

    fn log_summary(&mut self, sum: &Summary) {
        self.messages.extend(sum.messages());
    }
}

/// Writes the processed contigs (the binary's collector).
struct Collector {
    writer: Box<dyn FeatureWriter>,
    /// Score track output and its decimals (`detect hmm --track`).
    track: Option<(Box<dyn Write>, usize)>,
    ids: IdAssigner,
    sum: Summary,
    /// Options of the whole run; see [`Collector::first_pass`].
    opts: PipelineOptions,
    algorithm: &'static str,
    kmer: Option<KmerCounting>,
    /// Features waiting for the k-mer counts.
    held: Option<Held>,
}

impl Collector {
    fn open(
        ctx: &mut Ctx,
        output: &OutputConfig,
        track: Option<&TrackOutput>,
        opts: PipelineOptions,
        algorithm: &'static str,
        kmer: Option<&KmerCounting>,
    ) -> anyhow::Result<Self> {
        let mut writer = ctx.open_writer(output);
        writer.begin().context("writing output")?;
        let track = match track {
            Some(t) => {
                let name = t.path.as_ref().map_or_else(
                    || "cpgisle.track.bedGraph".to_owned(),
                    |p| p.display().to_string(),
                );
                let mut out = ctx.create(&name);
                if let Some(line) = &t.track_line {
                    writeln!(out, "{line}").context("writing the track")?;
                }
                Some((out, usize::from(t.decimals)))
            }
            None => None,
        };
        Ok(Self {
            writer,
            track,
            ids: IdAssigner::new(),
            sum: Summary::default(),
            opts,
            algorithm,
            kmer: kmer.cloned(),
            held: kmer.map(|_| Held::default()),
        })
    }

    /// Options of the first pass: `--max-kmer-copies` comes before flanks,
    /// open sea and clusters.
    fn first_pass(&self) -> PipelineOptions {
        if self.kmer.as_ref().is_some_and(|k| k.max_copies.is_some()) {
            self.opts.islands_only()
        } else {
            self.opts
        }
    }

    /// Write one processed contig.
    fn contig(
        &mut self,
        ctx: &mut Ctx,
        loaded: &Loaded,
        mut result: ContigResult,
    ) -> anyhow::Result<()> {
        let contig = &loaded.contig;
        let (name, len) = (&contig.name, contig.seq.len() as u64);
        if len == 0 {
            ctx.warn(format!("contig {name} is empty"));
        } else if contig.seq.iter().all(|&b| b == b'N') {
            ctx.warn(format!("contig {name} consists only of N"));
        }
        if let Some((out, decimals)) = &mut self.track {
            let mut text = Vec::new();
            if let Some(t) = result.track.take() {
                render_track(name, &t, *decimals, &mut text);
            }
            out.write_all(&text).context("writing the track")?;
        }
        self.sum.report.merge(&contig.report);
        self.sum.add(len, &result.features);
        ctx.view
            .add_contig(name, len, Some(&contig.seq), self.opts.formula);
        if let Some(held) = &mut self.held {
            let seq = loaded.original.as_ref().unwrap_or(&contig.seq);
            held.push(HeldContig {
                name: name.clone(),
                len,
                bases: IslandBases::new(seq, &result.features),
                features: result.features,
                labels: Vec::new(),
            });
        } else {
            let labels = self.ids.assign(&result.features);
            self.writer
                .write_contig(name, &result.features, &labels)
                .context("writing output")?;
            ctx.view.add_features(&result.features, &labels);
        }
        Ok(())
    }

    /// The later passes over what `reading` reads (the binary's
    /// `write_with_copies`): count the k-mers of the held islands; with
    /// `--max-kmer-copies`, drop islands and annotate those left on the
    /// contigs of `selection`; then write the features.
    fn write_with_copies(
        &mut self,
        mut held: Held,
        kmer: &KmerCounting,
        ctx: &mut Ctx,
        reading: &Reading,
        selection: &Selection,
    ) -> anyhow::Result<()> {
        let table = held.table()?;
        let unmasked = Reading {
            mask: MaskPolicy::Ignore,
            keep_original: false,
            ..*reading
        };
        let mut counted = 0u64;
        let all = Selection::counted(kmer.exclude.as_ref());
        ctx.read_contigs(&unmasked, &all, &[], false, &mut |ctx, _, loaded| {
            let contig = loaded.contig;
            (ctx.progress)(&format!("counting k-mers: {}", contig.name));
            counted += table.count(&contig.seq, reading.chunk_size);
            Ok(())
        })
        .context("counting k-mers")?;
        ctx.info(kmer_message(&table, counted));
        held.fill(&table);
        if let Some(max) = kmer.max_copies {
            ctx.warn(held.filter(max).message(max));
            if self.opts.annotates() {
                let reading = Reading {
                    keep_original: false,
                    ..*reading
                };
                let selection = selection.without_counted();
                let mut features = Vec::new();
                ctx.read_contigs(&reading, &selection, &[], false, &mut |ctx, idx, loaded| {
                    let contig = loaded.contig;
                    (ctx.progress)(&format!("annotating: {}", contig.name));
                    let target = Target {
                        contig_idx: idx,
                        len: contig.seq.len() as u64,
                        seq: Some(&contig.seq),
                        algorithm: self.algorithm,
                    };
                    features.push(held.annotated(&contig.name, &target, &self.opts)?);
                    Ok(())
                })
                .context("annotating the islands left")?;
                held.replace(features)?;
            }
            self.sum
                .recount(held.contigs().iter().map(|c| &c.features[..]));
        }
        held.label();
        held.write(self.writer.as_mut())?;
        for c in held.contigs() {
            ctx.view.add_features(&c.features, &c.labels);
        }
        Ok(())
    }

    /// Write what is held, if anything, and finish the outputs.
    fn finish(
        mut self,
        ctx: &mut Ctx,
        reading: &Reading,
        selection: &Selection,
        counted_len: u64,
    ) -> anyhow::Result<()> {
        if let (Some(mut held), Some(kmer)) = (self.held.take(), self.kmer.take()) {
            held.counted_len = counted_len;
            self.write_with_copies(held, &kmer, ctx, reading, selection)?;
        }
        self.writer.finish().context("writing output")?;
        if let Some((mut t, _)) = self.track {
            t.flush().context("writing the track")?;
        }
        ctx.log_summary(&self.sum);
        Ok(())
    }
}

/// `detect` (the binary's `run::detect`).
fn detect(cfg: &RunConfig, ctx: &mut Ctx) -> anyhow::Result<()> {
    let mut algorithm = cfg.algorithm.clone();
    if let AlgorithmParams::Hmm {
        params,
        model_file: Some(path),
    } = &mut algorithm
    {
        let text = ctx.read_text(path)?;
        params.model = parse_params(&text, &path.display().to_string())?;
    }
    let mut detector = algorithm.detector()?;
    let mut selection = ctx.selection(&cfg.selection)?;
    if let Some(k) = &cfg.kmer {
        selection = selection.measuring_counted(k.exclude.as_ref());
    }
    let reading = Reading {
        inputs: &cfg.inputs,
        format: cfg.input_format,
        mask: cfg.mask,
        chunk_size: cfg.pipeline.chunk_size,
        keep_original: cfg.kmer.is_some() && cfg.mask == MaskPolicy::SoftToN,
    };
    if detector.needs_genome_stats() {
        let mut stats = GenomeStats::default();
        let chunk_size = cfg.pipeline.chunk_size;
        ctx.read_contigs(&reading, &selection, &[], false, &mut |ctx, _, loaded| {
            let contig = loaded.contig;
            (ctx.progress)(&format!("genome statistics: {}", contig.name));
            stats.push(ContigStats::compute_chunked(
                &contig.name,
                &contig.seq,
                chunk_size,
            ));
            Ok(())
        })
        .context("genome statistics pre-pass")?;
        ctx.info(format!(
            "genome statistics: {} contigs, {} bp, {} CpGs",
            stats.per_contig.len(),
            stats.total_len,
            stats.cpg
        ));
        detector.prepare(&stats)?;
    }
    let mut out = Collector::open(
        ctx,
        &cfg.output,
        cfg.track.as_ref(),
        cfg.pipeline,
        detector.name(),
        cfg.kmer.as_ref(),
    )?;
    let opts = out.first_pass();
    let len = ctx.read_contigs(&reading, &selection, &[], true, &mut |ctx, idx, loaded| {
        let contig = &loaded.contig;
        (ctx.progress)(&format!("{}: {} bp", contig.name, contig.seq.len()));
        let view = ContigView::whole(&contig.name, &contig.seq);
        let result = process_contig(&view, idx, detector.as_ref(), &opts)
            .map_err(|e| anyhow!(e))
            .with_context(|| format!("processing contig {}", contig.name))?;
        out.contig(ctx, &loaded, result)
    })?;
    out.finish(ctx, &reading, &selection, len)
}

/// `annotate` (the binary's `run::annotate`).
fn annotate(cfg: &AnnotateConfig, ctx: &mut Ctx) -> anyhow::Result<()> {
    let bed = ctx
        .stream(&cfg.islands)
        .and_then(|s| Ok(parse_islands(s, &cfg.islands.display().to_string())?))
        .with_context(|| format!("reading islands from {}", cfg.islands.display()))?;
    if cfg.pipeline.merge.is_none() {
        check_overlaps(&bed)?;
    }
    ctx.info(format!(
        "{} islands on {} contigs",
        bed.count,
        bed.order.len()
    ));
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
    let mut selection = ctx.selection(&cfg.selection)?;
    if let Some(k) = &cfg.kmer {
        selection = selection.measuring_counted(k.exclude.as_ref());
    }
    match &cfg.reference {
        Reference::Genome { path, format, mask } => {
            let inputs = [path.clone()];
            let reading = Reading {
                inputs: &inputs,
                format: *format,
                mask: *mask,
                chunk_size: cfg.pipeline.chunk_size,
                keep_original: cfg.kmer.is_some() && *mask == MaskPolicy::SoftToN,
            };
            let mut out = Collector::open(
                ctx,
                &cfg.output,
                None,
                cfg.pipeline,
                EXTERNAL,
                cfg.kmer.as_ref(),
            )?;
            let opts = out.first_pass();
            let len = ctx.read_contigs(
                &reading,
                &selection,
                &bed.order,
                true,
                &mut |ctx, idx, loaded| {
                    let contig = &loaded.contig;
                    (ctx.progress)(&format!("{}: {} bp", contig.name, contig.seq.len()));
                    let isl = islands.get(&contig.name).map_or(&[][..], Vec::as_slice);
                    let len = contig.seq.len() as u64;
                    let result = check_bounds(&contig.name, isl, len)
                        .map(|()| {
                            let target = Target {
                                contig_idx: idx,
                                len,
                                seq: Some(&contig.seq),
                                algorithm: EXTERNAL,
                            };
                            ContigResult {
                                features: annotate_contig(&target, isl, None, &opts),
                                track: None,
                            }
                        })
                        .with_context(|| format!("processing contig {}", contig.name))?;
                    out.contig(ctx, &loaded, result)
                },
            )?;
            out.finish(ctx, &reading, &selection, len)
        }
        Reference::ChromSizes(path) => annotate_sizes(cfg, path, &bed, &islands, &selection, ctx),
    }
}

/// `annotate --chrom-sizes` (the binary's `annotate_sizes`).
fn annotate_sizes(
    cfg: &AnnotateConfig,
    path: &Path,
    bed: &IslandBed,
    islands: &HashMap<String, Vec<RawIsland>>,
    selection: &Selection,
    ctx: &mut Ctx,
) -> anyhow::Result<()> {
    let sizes = ctx
        .stream(path)
        .and_then(|s| Ok(parse_chrom_sizes(s, &path.display().to_string())?))
        .with_context(|| format!("reading chrom sizes from {}", path.display()))?;
    let known: std::collections::HashSet<&str> = sizes.iter().map(|(n, _)| n.as_str()).collect();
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
            ctx.warn(format!(
                "requested contigs not found: {}",
                absent.join(", ")
            ));
        }
    }
    let mut writer = ctx.open_writer(&cfg.output);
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
        ctx.view.add_contig(name, *len, None, cfg.pipeline.formula);
        ctx.view.add_features(&features, &labels);
        contig_idx += 1;
    }
    writer.finish().context("writing output")?;
    ctx.log_summary(&sum);
    Ok(())
}

/// Data for the page's table and plot.
#[derive(Debug, Default)]
struct View {
    contigs: Vec<Value>,
    /// Contigs that have their features.
    filled: usize,
    features: usize,
    truncated: bool,
}

/// Rounded for the page (4 decimals); undefined values become `null`.
fn round4(x: f64) -> Value {
    json!((x * 1e4).round() / 1e4)
}

impl View {
    /// Add a contig and, with a sequence, GC and obs/exp in up to
    /// [`PLOT_BINS`] bins. Its features follow with [`View::add_features`].
    fn add_contig(&mut self, name: &str, len: u64, seq: Option<&[u8]>, formula: ObsExpFormula) {
        let (bin, gc, oe) = match seq {
            Some(seq) => {
                let bin = len.div_ceil(PLOT_BINS).max(MIN_PLOT_BIN);
                let prof = profile(
                    seq,
                    ProfileParams {
                        window: bin,
                        step: bin,
                    },
                );
                let values = |m: Metric| -> Vec<Value> {
                    (0..prof.windows.len())
                        .map(|i| prof.value(i, m, formula).map_or(Value::Null, round4))
                        .collect()
                };
                (bin, values(Metric::Gc), values(Metric::ObsExp))
            }
            None => (0, Vec::new(), Vec::new()),
        };
        self.contigs.push(json!({
            "name": name,
            "len": len,
            "features": [],
            "bin": bin,
            "gc": gc,
            "obs_exp": oe,
        }));
    }

    /// Add the features of the next contig without any, in the order of
    /// [`View::add_contig`], while fewer than [`MAX_VIEW_FEATURES`] are kept.
    fn add_features(&mut self, features: &[Feature], labels: &[FeatureLabels]) {
        let room = MAX_VIEW_FEATURES.saturating_sub(self.features);
        if features.len() > room {
            self.truncated = true;
        }
        let rows: Vec<Value> = features
            .iter()
            .zip(labels)
            .take(room)
            .map(|(f, l)| {
                let s = f.stats;
                json!([
                    f.start,
                    f.end,
                    f.kind.as_str(),
                    f.side.map(cpgisle_core::region::Side::as_str),
                    l.id.to_string(),
                    s.map(|s| s.cpg),
                    s.map(|s| round4(s.gc_fraction)),
                    s.map(|s| round4(s.obs_exp)),
                    f.score.map(round4),
                    f.p_value,
                ])
            })
            .collect();
        self.features += rows.len();
        if let Some(contig) = self.contigs.get_mut(self.filled) {
            contig["features"] = Value::Array(rows);
        }
        self.filled += 1;
    }

    fn into_json(self) -> Value {
        json!({ "contigs": self.contigs, "truncated": self.truncated })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::files::MemFiles;

    fn args(s: &str) -> Vec<String> {
        s.split_whitespace().map(str::to_owned).collect()
    }

    fn planted() -> MemFiles {
        let mut files = MemFiles::default();
        let fa = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/planted.fa"
        ))
        .unwrap();
        files.insert("planted.fa", fa);
        files
    }

    #[test]
    fn detect_writes_the_named_output_and_view() {
        let files = planted();
        let mut lines = Vec::new();
        let out = run(
            &args("detect ucsc --shores -f tsv -o islands.tsv planted.fa"),
            &files,
            &mut |s| lines.push(s.to_owned()),
        )
        .unwrap();
        assert_eq!(out.outputs.len(), 1);
        assert_eq!(out.outputs[0].name, "islands.tsv");
        let text = String::from_utf8(out.outputs[0].data.clone()).unwrap();
        assert!(text.starts_with("## cpgisle "), "{text}");
        assert_ne!(lines.len(), 0);
        let contigs = out.view["contigs"].as_array().unwrap();
        assert_ne!(contigs.len(), 0);
        assert!(
            contigs[0]["features"]
                .as_array()
                .is_some_and(|f| !f.is_empty())
        );
        assert!(contigs[0]["gc"].as_array().is_some_and(|g| !g.is_empty()));
        assert!(
            out.messages
                .iter()
                .any(|(l, m)| *l == Level::Info && m.contains("islands"))
        );
    }

    #[test]
    fn errors_are_those_of_the_cli() {
        let files = planted();
        let e = run(
            &args("detect ucsc --min-gc 2 planted.fa"),
            &files,
            &mut |_| {},
        )
        .unwrap_err();
        assert!(e.usage && e.error.contains("minimum GC fraction"), "{e:?}");
        let e = run(&args("detect ucsc missing.fa"), &files, &mut |_| {}).unwrap_err();
        assert!(
            !e.usage && e.error.contains("missing.fa: no such file"),
            "{e:?}"
        );
        let e = run(&args("stats planted.fa"), &files, &mut |_| {}).unwrap_err();
        assert!(e.error.contains("`detect` and `annotate`"), "{e:?}");
        let out = run(&args("detect ucsc --help"), &files, &mut |_| {}).unwrap();
        assert!(out.text.unwrap().contains("Usage: cpgisle detect ucsc"));
    }
}
