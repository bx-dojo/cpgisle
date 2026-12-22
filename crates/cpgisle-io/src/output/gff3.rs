//! GFF3 writer (DESIGN §10.4).
//!
//! `##gff-version 3`, an optional `# <provenance>` comment, then one line per
//! feature: 1-based closed coordinates, source `cpgisle`, the detector score
//! (or `.`), no strand or phase. Islands have the Sequence Ontology type
//! `CpG_island` (SO:0000307); shores, shelves, open sea and clusters have no
//! SO term and use `CpG_shore`, `CpG_shelf`, `open_sea` and
//! `CpG_island_cluster` with a `Note` saying so (decision 2026-12-08).
//!
//! Attributes: `ID`, `Parent` (the parent islands, as in the TSV `parents`
//! column), `side`, `members` (clusters), `cpg`, `gc`, `obs_exp` (when the
//! sequence is known), `p_value`, and the requested measures `kmer_copies` and
//! `flank_contrast` where they have a value.

use std::fmt::{self, Display};
use std::io::{self, BufWriter, Write};

use cpgisle_core::region::{Feature, FeatureKind, FeatureLabels};

use super::fmt::{F4, FLANK_CONTRAST, KMER_COPIES, PValue, Parents, Score};
use super::{FeatureWriter, WriterOptions};

/// GFF3 writer.
pub struct Gff3Writer<W: Write> {
    out: BufWriter<W>,
    opts: WriterOptions,
}

impl<W: Write> Gff3Writer<W> {
    /// Create a writer.
    pub fn new(out: W, opts: WriterOptions) -> Self {
        Self {
            out: BufWriter::new(out),
            opts,
        }
    }
}

/// GFF3 type of a feature kind.
pub fn gff3_type(kind: FeatureKind) -> &'static str {
    match kind {
        FeatureKind::Island => "CpG_island",
        FeatureKind::Shore => "CpG_shore",
        FeatureKind::Shelf => "CpG_shelf",
        FeatureKind::OpenSea => "open_sea",
        FeatureKind::Cluster => "CpG_island_cluster",
    }
}

/// A seqid with every character outside `[a-zA-Z0-9.:^*$@!+_?-|]`
/// percent-encoded (GFF3 specification, column 1).
struct SeqId<'a>(&'a str);

impl Display for SeqId<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for b in self.0.bytes() {
            if b.is_ascii_alphanumeric() || b".:^*$@!+_?-|".contains(&b) {
                write!(f, "{}", char::from(b))?;
            } else {
                write!(f, "%{b:02X}")?;
            }
        }
        Ok(())
    }
}

impl<W: Write> FeatureWriter for Gff3Writer<W> {
    fn begin(&mut self) -> io::Result<()> {
        writeln!(self.out, "##gff-version 3")?;
        if let Some(p) = &self.opts.provenance {
            writeln!(self.out, "# {p}")?;
        }
        Ok(())
    }

    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()> {
        let seqid = SeqId(chrom).to_string();
        for (f, l) in features.iter().zip(labels) {
            let ty = gff3_type(f.kind);
            write!(
                self.out,
                "{seqid}\tcpgisle\t{ty}\t{}\t{}\t{}\t.\t.\tID={}",
                f.start + 1,
                f.end,
                Score(f.score),
                l.id
            )?;
            if !l.parents.is_empty() {
                write!(self.out, ";Parent={}", Parents(l))?;
            }
            if let Some(side) = f.side {
                write!(self.out, ";side={}", side.as_str())?;
            }
            if f.kind == FeatureKind::Cluster {
                write!(self.out, ";members={}", f.members)?;
            }
            if let Some(s) = &f.stats {
                write!(
                    self.out,
                    ";cpg={};gc={};obs_exp={}",
                    s.cpg,
                    F4(Some(s.gc_fraction)),
                    F4(Some(s.obs_exp))
                )?;
            }
            if f.p_value.is_some() {
                write!(self.out, ";p_value={}", PValue(f.p_value))?;
            }
            let (m, set) = (&f.measures, self.opts.measures);
            if let Some(x) = m.kmer_copies.filter(|_| set.kmer_copies) {
                write!(self.out, ";{KMER_COPIES}={x}")?;
            }
            if let Some(x) = m.flank_contrast.filter(|_| set.flank_contrast) {
                write!(self.out, ";{FLANK_CONTRAST}={}", F4(Some(x)))?;
            }
            if f.kind != FeatureKind::Island {
                write!(self.out, ";Note={ty} is not a Sequence Ontology term")?;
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
    use super::super::testdata::{BOTH, render};
    use super::super::{OutputFormat, WriterOptions};
    use super::SeqId;

    #[test]
    fn gff3_snapshot() {
        insta::assert_snapshot!(render(
            OutputFormat::Gff3,
            WriterOptions {
                provenance: Some("cpgisle TEST detect ucsc".into()),
                ..WriterOptions::default()
            }
        ));
    }

    #[test]
    fn gff3_with_measures() {
        insta::assert_snapshot!(render(
            OutputFormat::Gff3,
            WriterOptions {
                measures: BOTH,
                ..WriterOptions::default()
            }
        ));
    }

    #[test]
    fn seqid_escaping() {
        assert_eq!(
            SeqId("chr1_KI270706v1_random").to_string(),
            "chr1_KI270706v1_random"
        );
        assert_eq!(SeqId("HLA-A*01:01:01:01").to_string(), "HLA-A*01:01:01:01");
        assert_eq!(SeqId("a b;c=d%").to_string(), "a%20b%3Bc%3Dd%25");
    }
}
