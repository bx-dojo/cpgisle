//! Full TSV writer (DESIGN §10.3).
//!
//! Optional provenance line `## <provenance>`, then the column header
//! `#chrom start end id kind side parents members length cpg c g n gc_fraction
//! cpg_fraction obs_exp score p_value algorithm`. Empty fields are `.`, floats
//! have 4 decimals (a whole-number `score` has none), p-values are in
//! scientific notation. Requested measures follow: `kmer_copies
//! flank_contrast`.

use std::io::{self, BufWriter, Write};

use cpgisle_core::region::{Feature, FeatureKind, FeatureLabels, Side};

use super::fmt::{F4, MeasureFields, Opt, PValue, Parents, Score, measure_columns};
use super::{FeatureWriter, WriterOptions};

/// TSV column names, in order (without the measures).
pub const COLUMNS: [&str; 19] = [
    "chrom",
    "start",
    "end",
    "id",
    "kind",
    "side",
    "parents",
    "members",
    "length",
    "cpg",
    "c",
    "g",
    "n",
    "gc_fraction",
    "cpg_fraction",
    "obs_exp",
    "score",
    "p_value",
    "algorithm",
];

/// TSV writer.
pub struct TsvWriter<W: Write> {
    out: BufWriter<W>,
    opts: WriterOptions,
}

impl<W: Write> TsvWriter<W> {
    /// Create a writer.
    pub fn new(out: W, opts: WriterOptions) -> Self {
        Self {
            out: BufWriter::new(out),
            opts,
        }
    }
}

impl<W: Write> FeatureWriter for TsvWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        if let Some(p) = &self.opts.provenance {
            writeln!(self.out, "## {p}")?;
        }
        write!(self.out, "#{}", COLUMNS.join("\t"))?;
        for name in measure_columns(self.opts.measures) {
            write!(self.out, "\t{name}")?;
        }
        writeln!(self.out)
    }

    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()> {
        for (f, l) in features.iter().zip(labels) {
            let st = f.stats.as_ref();
            writeln!(
                self.out,
                "{chrom}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}",
                f.start,
                f.end,
                l.id,
                f.kind.as_str(),
                Opt(f.side.map(Side::as_str)),
                Parents(l),
                Opt((f.kind == FeatureKind::Cluster).then_some(f.members)),
                f.end - f.start,
                Opt(st.map(|s| s.cpg)),
                Opt(st.map(|s| s.c)),
                Opt(st.map(|s| s.g)),
                Opt(st.map(|s| s.n)),
                F4(st.map(|s| s.gc_fraction)),
                F4(st.map(|s| s.cpg_fraction)),
                F4(st.map(|s| s.obs_exp)),
                Score(f.score),
                PValue(f.p_value),
                f.algorithm,
                MeasureFields(f, self.opts.measures),
            )?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::super::testdata::{BOTH, render};
    use super::super::{OutputFormat, WriterOptions};

    #[test]
    fn tsv_with_provenance() {
        insta::assert_snapshot!(render(
            OutputFormat::Tsv,
            WriterOptions {
                provenance: Some("cpgisle TEST detect algorithm=ucsc".into()),
                ..WriterOptions::default()
            }
        ));
    }

    #[test]
    fn tsv_with_measures() {
        insta::assert_snapshot!(render(
            OutputFormat::Tsv,
            WriterOptions {
                measures: BOTH,
                ..WriterOptions::default()
            }
        ));
    }

    #[test]
    fn tsv_without_provenance() {
        let out = render(OutputFormat::Tsv, WriterOptions::default());
        assert!(out.starts_with("#chrom\tstart\tend\tid\t"));
    }
}
