//! Writers for `cpgisle profile` (DESIGN §10.6, §11).
//!
//! - TSV: optional `## <provenance>` line, header
//!   `#chrom start end <metric columns>`, one row per window (full window
//!   coordinates); undefined values are `.`.
//! - bedGraph: one metric; each window's value on its central step-wide tile,
//!   consecutive tiles with the same printed value merged, undefined windows
//!   left out; optional `track type=bedGraph` line.
//!
//! Floats have 4 decimals, counts none. Contigs are rendered on the workers
//! ([`ProfileFormat`]); the collector only writes the bytes.

use std::fmt::Arguments;
use std::io::Write;

use cpgisle_core::profile::{ContigProfile, Metric};
use cpgisle_core::stats::ObsExpFormula;

use super::fmt::EMPTY;

/// Renders profile output. A contig's text depends on that contig alone, so
/// workers render contigs in parallel and the collector writes the bytes in
/// input order (no formatting on the collector thread).
pub trait ProfileFormat: Send + Sync {
    /// Header lines, written once before the first contig.
    fn header(&self, out: &mut Vec<u8>);

    /// Append the lines of one contig to `out`.
    fn contig(&self, chrom: &str, profile: &ContigProfile, out: &mut Vec<u8>);
}

/// Append formatted text (writing into memory cannot fail).
fn put(out: &mut Vec<u8>, args: Arguments) {
    let _ = out.write_fmt(args);
}

/// Append a value as printed in profiles: 4 decimals, counts without,
/// `.` if undefined. Formats straight into `out` (no `String` per value).
fn put_value(out: &mut Vec<u8>, metric: Metric, v: Option<f64>) {
    match v {
        None => out.extend_from_slice(EMPTY.as_bytes()),
        Some(x) if metric.is_count() => put(out, format_args!("{x:.0}")),
        Some(x) => put(out, format_args!("{x:.4}")),
    }
}

/// TSV profile (all requested metrics as columns).
pub struct ProfileTsv {
    metrics: Vec<Metric>,
    formula: ObsExpFormula,
    provenance: Option<String>,
}

impl ProfileTsv {
    /// A TSV renderer.
    pub fn new(metrics: Vec<Metric>, formula: ObsExpFormula, provenance: Option<String>) -> Self {
        Self {
            metrics,
            formula,
            provenance,
        }
    }
}

impl ProfileFormat for ProfileTsv {
    fn header(&self, out: &mut Vec<u8>) {
        if let Some(p) = &self.provenance {
            put(out, format_args!("## {p}\n"));
        }
        out.extend_from_slice(b"#chrom\tstart\tend");
        for m in &self.metrics {
            put(out, format_args!("\t{}", m.column()));
        }
        out.push(b'\n');
    }

    fn contig(&self, chrom: &str, profile: &ContigProfile, out: &mut Vec<u8>) {
        for i in 0..profile.windows.len() {
            let (s, e) = profile.window(i);
            put(out, format_args!("{chrom}\t{s}\t{e}"));
            for &m in &self.metrics {
                out.push(b'\t');
                put_value(out, m, profile.value(i, m, self.formula));
            }
            out.push(b'\n');
        }
    }
}

/// bedGraph of one metric.
pub struct BedGraph {
    metric: Metric,
    formula: ObsExpFormula,
    track_line: Option<String>,
}

impl BedGraph {
    /// A bedGraph renderer.
    pub fn new(metric: Metric, formula: ObsExpFormula, track_line: Option<String>) -> Self {
        Self {
            metric,
            formula,
            track_line,
        }
    }
}

impl ProfileFormat for BedGraph {
    fn header(&self, out: &mut Vec<u8>) {
        if let Some(t) = &self.track_line {
            put(out, format_args!("{t}\n"));
        }
    }

    fn contig(&self, chrom: &str, profile: &ContigProfile, out: &mut Vec<u8>) {
        // The run being extended: start, end, printed value.
        let mut run: Option<(u64, u64)> = None;
        let mut run_text: Vec<u8> = Vec::new();
        let mut text: Vec<u8> = Vec::new();
        let emit = |out: &mut Vec<u8>, (s, e): (u64, u64), t: &[u8]| {
            put(out, format_args!("{chrom}\t{s}\t{e}\t"));
            out.extend_from_slice(t);
            out.push(b'\n');
        };
        for i in 0..profile.windows.len() {
            let Some(v) = profile.value(i, self.metric, self.formula) else {
                if let Some(r) = run.take() {
                    emit(out, r, &run_text);
                }
                continue;
            };
            let (s, e) = profile.tile(i);
            text.clear();
            put_value(&mut text, self.metric, Some(v));
            match &mut run {
                Some((_, end)) if *end == s && text == run_text => *end = e,
                _ => {
                    if let Some(r) = run.replace((s, e)) {
                        emit(out, r, &run_text);
                    }
                    std::mem::swap(&mut run_text, &mut text);
                }
            }
        }
        if let Some(r) = run {
            emit(out, r, &run_text);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cpgisle_core::profile::{ProfileParams, profile};

    fn render(f: &dyn ProfileFormat) -> String {
        let mut buf = Vec::new();
        f.header(&mut buf);
        let p = ProfileParams { window: 4, step: 2 };
        f.contig("chr1", &profile(b"CGNNACGTCGCGCGCG", p), &mut buf);
        f.contig("chr2", &profile(b"NNNNNNAAAATTTT", p), &mut buf);
        String::from_utf8(buf).unwrap()
    }

    #[test]
    fn tsv_snapshot() {
        insta::assert_snapshot!(render(&ProfileTsv::new(
            vec![
                Metric::Gc,
                Metric::ObsExp,
                Metric::CpgDensity,
                Metric::CpgCount,
            ],
            ObsExpFormula::Ggf,
            Some("cpgisle TEST profile".into()),
        )));
    }

    #[test]
    fn bedgraph_tiles_merge_equal_values_and_skip_gaps() {
        insta::assert_snapshot!(render(&BedGraph::new(
            Metric::Gc,
            ObsExpFormula::Ggf,
            Some("track type=bedGraph name=\"gc\"".into()),
        )));
    }
}
