//! JSON and NDJSON writers (DESIGN §10.5).
//!
//! Every feature is an object with the TSV column names as keys (§10.3).
//! Empty fields are `null`, `parents` is an array of IDs, and floats keep
//! their full precision (shortest representation that reads back exactly),
//! unlike the rounded text formats.
//!
//! - `ndjson`: one object per line, nothing else (no provenance line, which
//!   would break the format).
//! - `json`: one document, written as it streams:
//!   `{"tool": {"name", "version", "provenance"}, "features": [...]}`; the
//!   provenance is left out with `--no-header`.

use std::io::{self, BufWriter, Write};

use cpgisle_core::region::{Feature, FeatureKind, FeatureLabels, Side};

use super::fmt::{FLANK_CONTRAST, KMER_COPIES};
use super::{FeatureWriter, WriterOptions};

/// JSON or NDJSON writer.
pub struct JsonWriter<W: Write> {
    out: BufWriter<W>,
    opts: WriterOptions,
    /// One object per line, no envelope.
    lines: bool,
    first: bool,
}

impl<W: Write> JsonWriter<W> {
    /// A `json` writer (one document).
    pub fn json(out: W, opts: WriterOptions) -> Self {
        Self {
            out: BufWriter::new(out),
            opts,
            lines: false,
            first: true,
        }
    }

    /// An `ndjson` writer (one object per line).
    pub fn ndjson(out: W, opts: WriterOptions) -> Self {
        Self {
            lines: true,
            ..Self::json(out, opts)
        }
    }

    fn string(&mut self, s: &str) -> io::Result<()> {
        serde_json::to_writer(&mut self.out, s).map_err(io::Error::from)
    }

    fn float(&mut self, x: Option<f64>) -> io::Result<()> {
        // serde_json writes non-finite values as null.
        serde_json::to_writer(&mut self.out, &x).map_err(io::Error::from)
    }

    fn object(&mut self, chrom: &str, f: &Feature, l: &FeatureLabels) -> io::Result<()> {
        let st = f.stats.as_ref();
        self.out.write_all(b"{\"chrom\":")?;
        self.string(chrom)?;
        write!(
            self.out,
            ",\"start\":{},\"end\":{},\"id\":\"{}\",\"kind\":\"{}\",\"side\":",
            f.start,
            f.end,
            l.id,
            f.kind.as_str()
        )?;
        match f.side.map(Side::as_str) {
            Some(s) => write!(self.out, "\"{s}\"")?,
            None => self.out.write_all(b"null")?,
        }
        self.out.write_all(b",\"parents\":[")?;
        for (i, p) in l.parents.iter().enumerate() {
            if i > 0 {
                self.out.write_all(b",")?;
            }
            write!(self.out, "\"{p}\"")?;
        }
        self.out.write_all(b"],\"members\":")?;
        if f.kind == FeatureKind::Cluster {
            write!(self.out, "{}", f.members)?;
        } else {
            self.out.write_all(b"null")?;
        }
        write!(self.out, ",\"length\":{}", f.end - f.start)?;
        for (key, v) in [
            ("cpg", st.map(|s| s.cpg)),
            ("c", st.map(|s| s.c)),
            ("g", st.map(|s| s.g)),
            ("n", st.map(|s| s.n)),
        ] {
            match v {
                Some(v) => write!(self.out, ",\"{key}\":{v}")?,
                None => write!(self.out, ",\"{key}\":null")?,
            }
        }
        for (key, v) in [
            ("gc_fraction", st.map(|s| s.gc_fraction)),
            ("cpg_fraction", st.map(|s| s.cpg_fraction)),
            ("obs_exp", st.map(|s| s.obs_exp)),
            ("score", f.score),
            ("p_value", f.p_value),
        ] {
            write!(self.out, ",\"{key}\":")?;
            self.float(v)?;
        }
        self.out.write_all(b",\"algorithm\":")?;
        if f.algorithm == super::fmt::EMPTY {
            self.out.write_all(b"null")?;
        } else {
            self.string(f.algorithm)?;
        }
        let (m, set) = (&f.measures, self.opts.measures);
        for (on, key, v) in [
            (set.kmer_copies, KMER_COPIES, m.kmer_copies),
            (set.flank_contrast, FLANK_CONTRAST, m.flank_contrast),
        ] {
            if on {
                write!(self.out, ",\"{key}\":")?;
                self.float(v)?;
            }
        }
        self.out.write_all(b"}")
    }
}

impl<W: Write> FeatureWriter for JsonWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        if self.lines {
            return Ok(());
        }
        write!(
            self.out,
            "{{\"tool\":{{\"name\":\"cpgisle\",\"version\":\"{}\"",
            env!("CARGO_PKG_VERSION")
        )?;
        if let Some(p) = self.opts.provenance.clone() {
            self.out.write_all(b",\"provenance\":")?;
            self.string(&p)?;
        }
        self.out.write_all(b"},\"features\":[")
    }

    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()> {
        for (f, l) in features.iter().zip(labels) {
            if !self.lines && !self.first {
                self.out.write_all(b",")?;
            }
            if !self.lines {
                self.out.write_all(b"\n")?;
            }
            self.first = false;
            self.object(chrom, f, l)?;
            if self.lines {
                self.out.write_all(b"\n")?;
            }
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        if !self.lines {
            self.out.write_all(b"\n]}\n")?;
        }
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::super::testdata::{BOTH, render};
    use super::super::tsv::COLUMNS;
    use super::super::{OutputFormat, WriterOptions};

    #[test]
    fn json_snapshot() {
        let out = render(
            OutputFormat::Json,
            WriterOptions {
                provenance: Some("cpgisle TEST detect ucsc \"quoted\"".into()),
                ..WriterOptions::default()
            },
        );
        insta::assert_snapshot!(out.replace(env!("CARGO_PKG_VERSION"), "[VERSION]"));
        let doc: serde_json::Value = serde_json::from_str(&out).unwrap();
        assert_eq!(doc["features"].as_array().unwrap().len(), 6);
        assert_eq!(
            doc["tool"]["provenance"],
            "cpgisle TEST detect ucsc \"quoted\""
        );
    }

    #[test]
    fn ndjson_lines_parse_with_tsv_keys() {
        let out = render(OutputFormat::Ndjson, WriterOptions::default());
        insta::assert_snapshot!(out);
        for line in out.lines() {
            let v: serde_json::Value = serde_json::from_str(line).unwrap();
            let keys: Vec<&str> = v.as_object().unwrap().keys().map(String::as_str).collect();
            let mut want = COLUMNS.to_vec();
            want.sort_unstable();
            let mut got = keys.clone();
            got.sort_unstable();
            assert_eq!(got, want);
        }
    }

    #[test]
    fn ndjson_with_measures() {
        let out = render(
            OutputFormat::Ndjson,
            WriterOptions {
                measures: BOTH,
                ..WriterOptions::default()
            },
        );
        insta::assert_snapshot!(out);
        for line in out.lines() {
            let v: serde_json::Value = serde_json::from_str(line).unwrap();
            assert_eq!(v.as_object().unwrap().len(), COLUMNS.len() + 2);
        }
    }

    #[test]
    fn empty_json_is_valid() {
        let mut buf = Vec::new();
        {
            let mut w = super::JsonWriter::json(&mut buf, WriterOptions::default());
            super::FeatureWriter::begin(&mut w).unwrap();
            super::FeatureWriter::finish(&mut w).unwrap();
        }
        let doc: serde_json::Value = serde_json::from_slice(&buf).unwrap();
        assert_eq!(doc["features"], serde_json::json!([]));
    }
}
