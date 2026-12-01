//! `cpgisle stats` table (DESIGN §10.9).
//!
//! Optional provenance line `## <provenance>`, the column header
//! `#chrom length acgt n c g cpg gc_fraction cpg_fraction obs_exp
//! cpg_median_distance`, one row per contig in input order, and a last line
//! `#total` with the same columns over all contigs (a comment, so tools that
//! skip `#` lines see only contigs). Fractions are over the ACGT bases, with
//! 4 decimals; undefined values are `.`.

use std::io::{self, BufWriter, Write};

use cpgisle_core::stats::{Composition, CompositionSummary};

use super::fmt::{F4, Score};

/// Column names, in order.
pub const COLUMNS: [&str; 11] = [
    "chrom",
    "length",
    "acgt",
    "n",
    "c",
    "g",
    "cpg",
    "gc_fraction",
    "cpg_fraction",
    "obs_exp",
    "cpg_median_distance",
];

/// Writer of the per-contig composition table.
pub struct StatsWriter<W: Write> {
    out: BufWriter<W>,
}

impl<W: Write> StatsWriter<W> {
    /// Create a writer.
    pub fn new(out: W) -> Self {
        Self {
            out: BufWriter::new(out),
        }
    }

    /// Write the provenance line (if any) and the column header.
    ///
    /// # Errors
    /// On write failure.
    pub fn begin(&mut self, provenance: Option<&str>) -> io::Result<()> {
        if let Some(p) = provenance {
            writeln!(self.out, "## {p}")?;
        }
        writeln!(self.out, "#{}", COLUMNS.join("\t"))
    }

    /// Write one contig's row.
    ///
    /// # Errors
    /// On write failure.
    pub fn row(&mut self, chrom: &str, k: &Composition, s: &CompositionSummary) -> io::Result<()> {
        self.line(chrom, k, s)
    }

    /// Write the `#total` line.
    ///
    /// # Errors
    /// On write failure.
    pub fn total(&mut self, k: &Composition, s: &CompositionSummary) -> io::Result<()> {
        self.line("#total", k, s)
    }

    /// Flush.
    ///
    /// # Errors
    /// On write failure.
    pub fn finish(&mut self) -> io::Result<()> {
        self.out.flush()
    }

    fn line(&mut self, name: &str, k: &Composition, s: &CompositionSummary) -> io::Result<()> {
        writeln!(
            self.out,
            "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            k.length,
            s.acgt,
            k.n,
            k.c,
            k.g,
            k.cpg,
            F4(s.gc_fraction),
            F4(s.cpg_fraction),
            F4(s.obs_exp),
            Score(s.median_cpg_distance),
        )
    }
}

#[cfg(test)]
mod tests {
    use cpgisle_core::stats::{CpgBackground, ObsExpFormula};

    use super::*;

    fn render(provenance: Option<&str>) -> String {
        let mut buf = Vec::new();
        let mut w = StatsWriter::new(&mut buf);
        w.begin(provenance).unwrap();
        let mut total = Composition::default();
        let mut all = CpgBackground::default();
        for (name, seq) in [
            ("chrA", &b"ACGTTCGCGANNNNCGTA"[..]),
            ("chrB", b"NNNN"),
            ("chrC", b"ATCGAT"),
        ] {
            let k = Composition::count(seq);
            let bg = CpgBackground::scan(seq);
            w.row(
                name,
                &k,
                &CompositionSummary::new(&k, &bg.distances, ObsExpFormula::Ggf),
            )
            .unwrap();
            total.merge(&k);
            all.merge(&bg);
        }
        w.total(
            &total,
            &CompositionSummary::new(&total, &all.distances, ObsExpFormula::Ggf),
        )
        .unwrap();
        w.finish().unwrap();
        drop(w);
        String::from_utf8(buf).unwrap()
    }

    #[test]
    fn stats_table() {
        insta::assert_snapshot!(render(Some("cpgisle TEST stats obs_exp_formula=ggf")));
    }

    #[test]
    fn stats_table_without_provenance() {
        assert!(render(None).starts_with("#chrom\tlength\tacgt\t"));
    }
}
