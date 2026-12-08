//! Writers for `cpgisle profile` (DESIGN §10.6, §11).
//!
//! - TSV: optional `## <provenance>` line, header
//!   `#chrom start end <metric columns>`, one row per window (full window
//!   coordinates); undefined values are `.`.
//! - bedGraph: one metric; each window's value on its central step-wide tile,
//!   consecutive tiles with the same printed value merged, undefined windows
//!   left out; optional `track type=bedGraph` line.
//!
//! Floats have 4 decimals, counts none.

use std::io::{self, BufWriter, Write};

use cpgisle_core::profile::{ContigProfile, Metric};
use cpgisle_core::stats::ObsExpFormula;

use super::fmt::EMPTY;

/// Streaming writer of contig profiles.
pub trait ProfileWriter {
    /// Write any header. Called once, before the first contig.
    ///
    /// # Errors
    /// On write failure.
    fn begin(&mut self) -> io::Result<()>;

    /// Write the windows of one contig.
    ///
    /// # Errors
    /// On write failure.
    fn write_contig(&mut self, chrom: &str, profile: &ContigProfile) -> io::Result<()>;

    /// Flush. Called once, after the last contig.
    ///
    /// # Errors
    /// On write failure.
    fn finish(&mut self) -> io::Result<()>;
}

fn format_value(metric: Metric, v: Option<f64>) -> String {
    match v {
        None => EMPTY.to_owned(),
        Some(x) if metric.is_count() => format!("{x:.0}"),
        Some(x) => format!("{x:.4}"),
    }
}

/// TSV profile writer (all requested metrics as columns).
pub struct ProfileTsvWriter<W: Write> {
    out: BufWriter<W>,
    metrics: Vec<Metric>,
    formula: ObsExpFormula,
    provenance: Option<String>,
}

impl<W: Write> ProfileTsvWriter<W> {
    /// Create a writer.
    pub fn new(
        out: W,
        metrics: Vec<Metric>,
        formula: ObsExpFormula,
        provenance: Option<String>,
    ) -> Self {
        Self {
            out: BufWriter::new(out),
            metrics,
            formula,
            provenance,
        }
    }
}

impl<W: Write> ProfileWriter for ProfileTsvWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        if let Some(p) = &self.provenance {
            writeln!(self.out, "## {p}")?;
        }
        write!(self.out, "#chrom\tstart\tend")?;
        for m in &self.metrics {
            write!(self.out, "\t{}", m.column())?;
        }
        writeln!(self.out)
    }

    fn write_contig(&mut self, chrom: &str, profile: &ContigProfile) -> io::Result<()> {
        for i in 0..profile.windows.len() {
            let (s, e) = profile.window(i);
            write!(self.out, "{chrom}\t{s}\t{e}")?;
            for &m in &self.metrics {
                let v = profile.value(i, m, self.formula);
                write!(self.out, "\t{}", format_value(m, v))?;
            }
            writeln!(self.out)?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

/// bedGraph writer of one metric.
pub struct BedGraphWriter<W: Write> {
    out: BufWriter<W>,
    metric: Metric,
    formula: ObsExpFormula,
    track_line: Option<String>,
}

impl<W: Write> BedGraphWriter<W> {
    /// Create a writer.
    pub fn new(out: W, metric: Metric, formula: ObsExpFormula, track_line: Option<String>) -> Self {
        Self {
            out: BufWriter::new(out),
            metric,
            formula,
            track_line,
        }
    }
}

impl<W: Write> ProfileWriter for BedGraphWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        if let Some(t) = &self.track_line {
            writeln!(self.out, "{t}")?;
        }
        Ok(())
    }

    fn write_contig(&mut self, chrom: &str, profile: &ContigProfile) -> io::Result<()> {
        // The run being extended: start, end, printed value.
        let mut run: Option<(u64, u64, String)> = None;
        for i in 0..profile.windows.len() {
            let Some(v) = profile.value(i, self.metric, self.formula) else {
                if let Some((s, e, text)) = run.take() {
                    writeln!(self.out, "{chrom}\t{s}\t{e}\t{text}")?;
                }
                continue;
            };
            let (s, e) = profile.tile(i);
            let text = format_value(self.metric, Some(v));
            match &mut run {
                Some((_, end, t)) if *end == s && *t == text => *end = e,
                _ => {
                    if let Some((rs, re, rt)) = run.replace((s, e, text)) {
                        writeln!(self.out, "{chrom}\t{rs}\t{re}\t{rt}")?;
                    }
                }
            }
        }
        if let Some((s, e, text)) = run {
            writeln!(self.out, "{chrom}\t{s}\t{e}\t{text}")?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cpgisle_core::profile::{ProfileParams, profile};

    fn render(w: &mut dyn ProfileWriter) {
        w.begin().unwrap();
        let p = ProfileParams { window: 4, step: 2 };
        w.write_contig("chr1", &profile(b"CGNNACGTCGCGCGCG", p))
            .unwrap();
        w.write_contig("chr2", &profile(b"NNNNNNAAAATTTT", p))
            .unwrap();
        w.finish().unwrap();
    }

    #[test]
    fn tsv_snapshot() {
        let mut buf = Vec::new();
        render(&mut ProfileTsvWriter::new(
            &mut buf,
            vec![
                Metric::Gc,
                Metric::ObsExp,
                Metric::CpgDensity,
                Metric::CpgCount,
            ],
            ObsExpFormula::Ggf,
            Some("cpgisle TEST profile".into()),
        ));
        insta::assert_snapshot!(String::from_utf8(buf).unwrap());
    }

    #[test]
    fn bedgraph_tiles_merge_equal_values_and_skip_gaps() {
        let mut buf = Vec::new();
        render(&mut BedGraphWriter::new(
            &mut buf,
            Metric::Gc,
            ObsExpFormula::Ggf,
            Some("track type=bedGraph name=\"gc\"".into()),
        ));
        insta::assert_snapshot!(String::from_utf8(buf).unwrap());
    }
}
