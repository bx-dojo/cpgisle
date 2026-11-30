//! `detect` runner. M1: sequential (read contig → pipeline → label → write).
//! M2 replaces the loop body with reader → bounded channel → rayon workers →
//! ordered collector (DESIGN §8.1); the collector-side steps (ID assignment,
//! writing in input order) are already isolated here.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, Write};

use anyhow::{Context, bail};
use cpgisle_core::detect::ucsc::UcscDetector;
use cpgisle_core::pipeline::{PipelineOptions, process_contig};
use cpgisle_core::region::IdAssigner;
use cpgisle_core::seq::{ContigView, NormalizeReport};
use cpgisle_io::input::FastaReader;
use cpgisle_io::output::new_writer;
use tracing::{debug, info, warn};

use crate::config::RunConfig;

/// Run `detect` with a validated configuration.
///
/// # Errors
/// On unreadable or malformed input, duplicate contig names, or write failure.
pub fn detect(cfg: &RunConfig) -> anyhow::Result<()> {
    if cfg.threads > 1 {
        debug!(
            "--threads {} requested; M1 runs single-threaded",
            cfg.threads
        );
    }
    let detector = UcscDetector::new(cfg.ucsc)?;
    let opts = PipelineOptions {
        formula: cfg.formula,
    };

    let out: Box<dyn Write> = match &cfg.output {
        None => Box::new(io::stdout().lock()),
        Some(path) => {
            Box::new(File::create(path).with_context(|| format!("creating {}", path.display()))?)
        }
    };
    let mut writer = new_writer(cfg.format, cfg.writer.clone(), out);
    writer.begin().context("writing output")?;

    let mut ids = IdAssigner::new();
    let mut seen = HashSet::new();
    let mut report = NormalizeReport::default();
    let (mut n_contigs, mut n_islands, mut n_bases) = (0u32, 0u64, 0u64);

    for input in &cfg.inputs {
        let reader = FastaReader::open(input, cfg.input_format, cfg.mask)
            .with_context(|| format!("opening {}", input.display()))?;
        let mut in_file = 0u32;
        for contig in reader {
            let contig = contig.with_context(|| format!("reading {}", input.display()))?;
            if !seen.insert(contig.name.clone()) {
                bail!(
                    "duplicate contig name '{}' (in {}); contig names must be unique across inputs",
                    contig.name,
                    input.display()
                );
            }
            report.merge(&contig.report);
            check_contig(&contig.name, &contig.seq);

            let view = ContigView::whole(&contig.name, &contig.seq);
            let result = process_contig(&view, n_contigs, &detector, &opts)
                .with_context(|| format!("processing contig {}", contig.name))?;
            debug!(
                "{}: {} bp, {} islands",
                contig.name,
                contig.seq.len(),
                result.features.len()
            );

            // Collector side: label in output order, then write.
            let labels = ids.assign(&result.features);
            writer
                .write_contig(&contig.name, &result.features, &labels)
                .context("writing output")?;

            n_islands += result.features.len() as u64;
            n_bases += contig.seq.len() as u64;
            n_contigs += 1;
            in_file += 1;
        }
        if in_file == 0 {
            warn!("{}: no sequences found", input.display());
        }
    }
    writer.finish().context("writing output")?;

    if report.other > 0 {
        warn!(
            "{} non-ACGTN characters (IUPAC codes, gaps, …) were treated as N",
            report.other
        );
    }
    if report.soft_masked > 0 {
        info!(
            "{} soft-masked bases were treated as N (--mask soft)",
            report.soft_masked
        );
    }
    info!("{n_contigs} contigs, {n_bases} bp, {n_islands} islands");
    Ok(())
}

fn check_contig(name: &str, seq: &[u8]) {
    if seq.is_empty() {
        warn!("contig {name} is empty");
    } else if seq.iter().all(|&b| b == b'N') {
        warn!("contig {name} consists only of N");
    }
}
