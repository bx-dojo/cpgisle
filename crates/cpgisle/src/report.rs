//! Checks and end-of-run messages shared by the binary's runner and
//! `cpgisle-web`, so both fail and report in the same words.

use anyhow::bail;
use cpgisle_core::detect::RawIsland;
use cpgisle_core::region::{Feature, FeatureKind};
use cpgisle_core::seq::NormalizeReport;
use cpgisle_io::input::bed::IslandBed;

/// Severity of a [`Summary`] message.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Level {
    /// Shown by default.
    Warn,
    /// Shown with `-v`.
    Info,
}

/// Totals reported at the end of a run.
#[derive(Debug, Default)]
pub struct Summary {
    /// Contigs processed.
    pub contigs: u64,
    /// Bases processed.
    pub bases: u64,
    /// Islands written.
    pub islands: u64,
    /// Shores, shelves, open sea and clusters.
    pub annotation: u64,
    /// What normalization changed, over all contigs.
    pub report: NormalizeReport,
}

impl Summary {
    /// Count one contig of `len` bp and its features.
    pub fn add(&mut self, len: u64, features: &[Feature]) {
        let islands = features
            .iter()
            .filter(|f| f.kind == FeatureKind::Island)
            .count() as u64;
        self.contigs += 1;
        self.bases += len;
        self.islands += islands;
        self.annotation += features.len() as u64 - islands;
    }

    /// Replace the feature counts by those of `contigs`, the features of each
    /// contig after the filter.
    pub fn recount<'a>(&mut self, contigs: impl Iterator<Item = &'a [Feature]>) {
        let (n, bases) = (self.contigs, self.bases);
        (self.islands, self.annotation) = (0, 0);
        for features in contigs {
            self.add(0, features);
        }
        (self.contigs, self.bases) = (n, bases);
    }

    /// The end-of-run messages.
    pub fn messages(&self) -> Vec<(Level, String)> {
        let mut out = Vec::new();
        if self.report.other > 0 {
            out.push((
                Level::Warn,
                format!(
                    "{} non-ACGTN characters (IUPAC codes, gaps, …) were treated as N",
                    self.report.other
                ),
            ));
        }
        if self.report.soft_masked > 0 {
            out.push((
                Level::Info,
                format!(
                    "{} soft-masked bases were treated as N (--mask soft)",
                    self.report.soft_masked
                ),
            ));
        }
        out.push((
            Level::Info,
            format!(
                "{} contigs, {} bp, {} islands, {} annotation features",
                self.contigs, self.bases, self.islands, self.annotation
            ),
        ));
        out
    }
}

/// Islands must not overlap unless they are merged (decision 2026-12-02).
///
/// # Errors
/// On the first pair of overlapping islands.
pub fn check_overlaps(bed: &IslandBed) -> anyhow::Result<()> {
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
pub fn name_list<S: AsRef<str>>(names: &[S]) -> String {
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
///
/// # Errors
/// On the first island past `len`.
pub fn check_bounds(name: &str, islands: &[RawIsland], len: u64) -> anyhow::Result<()> {
    if let Some(i) = islands.iter().find(|i| i.end > len) {
        bail!(
            "island {name}:{}-{} extends past the end of contig {name} ({len} bp)",
            i.start,
            i.end
        );
    }
    Ok(())
}
