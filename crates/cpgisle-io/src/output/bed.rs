//! BED6 writer (DESIGN §10.1).
//!
//! `chrom start end name score strand`; `name` is the feature ID, `score` is
//! `min(1000, round(obs_exp * 1000 / 1.5))` for features with statistics and
//! 0 otherwise, strand is `.`. `--bed-extra` appends
//! `kind side parents length cpg gc_fraction obs_exp p_value`.

use std::io::{self, BufWriter, Write};

use cpgisle_core::region::{Feature, FeatureLabels, Side};

use super::fmt::{F4, Opt, PValue, Parents};
use super::{FeatureWriter, WriterOptions};

/// BED writer.
pub struct BedWriter<W: Write> {
    out: BufWriter<W>,
    opts: WriterOptions,
}

impl<W: Write> BedWriter<W> {
    /// Create a writer.
    pub fn new(out: W, opts: WriterOptions) -> Self {
        Self {
            out: BufWriter::new(out),
            opts,
        }
    }
}

/// BED score of a feature: obs/exp scaled so that 1.5 maps to 1000.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // clamped to 0..=1000
pub fn bed_score(f: &Feature) -> u16 {
    f.stats.map_or(0, |s| {
        (s.obs_exp * 1000.0 / 1.5).round().clamp(0.0, 1000.0) as u16
    })
}

impl<W: Write> FeatureWriter for BedWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        if let Some(line) = &self.opts.track_line {
            writeln!(self.out, "{line}")?;
        }
        Ok(())
    }

    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()> {
        for (f, l) in features.iter().zip(labels) {
            write!(
                self.out,
                "{chrom}\t{}\t{}\t{}\t{}\t.",
                f.start,
                f.end,
                l.id,
                bed_score(f)
            )?;
            if self.opts.bed_extra {
                let st = f.stats.as_ref();
                write!(
                    self.out,
                    "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    f.kind.as_str(),
                    Opt(f.side.map(Side::as_str)),
                    Parents(l),
                    f.end - f.start,
                    Opt(st.map(|s| s.cpg)),
                    F4(st.map(|s| s.gc_fraction)),
                    F4(st.map(|s| s.obs_exp)),
                    PValue(f.p_value),
                )?;
            }
            writeln!(self.out)?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::super::testdata::render;
    use super::super::{OutputFormat, WriterOptions};

    #[test]
    fn bed_plain() {
        insta::assert_snapshot!(render(OutputFormat::Bed, WriterOptions::default()));
    }

    #[test]
    fn bed_extra_with_track_line() {
        insta::assert_snapshot!(render(
            OutputFormat::Bed,
            WriterOptions {
                bed_extra: true,
                provenance: Some("ignored for BED".into()),
                track_line: Some("track name=\"cpgisle\" description=\"CpG islands\"".into()),
            }
        ));
    }
}
