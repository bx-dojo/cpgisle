//! Feature writers (DESIGN §10).
//!
//! A writer receives the features of one contig at a time, already sorted and
//! labelled by the collector, and must not reorder them.

pub mod bed;
mod fmt;
pub mod stats;
pub mod tsv;
pub mod ucsc;

use std::io::{self, Write};

use cpgisle_core::region::{Feature, FeatureLabels};

/// Output format (`--format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    /// BED6, optionally with extra columns.
    Bed,
    /// UCSC `cpgIslandExt` table layout (islands only).
    Ucsc,
    /// Tab-separated, all fields, with header.
    Tsv,
}

/// Options shared by the writers.
#[derive(Debug, Clone, Default)]
pub struct WriterOptions {
    /// BED: append `kind side parents length cpg gc_fraction obs_exp p_value`.
    pub bed_extra: bool,
    /// Provenance text (tool version and parameters) for formats with a
    /// header comment; `None` suppresses it.
    pub provenance: Option<String>,
    /// BED: a complete UCSC `track` line to write first.
    pub track_line: Option<String>,
}

/// Streaming writer of labelled features.
pub trait FeatureWriter {
    /// Write any header. Called once, before the first contig.
    ///
    /// # Errors
    /// On write failure.
    fn begin(&mut self) -> io::Result<()>;

    /// Write the features of one contig. `labels[i]` belongs to `features[i]`.
    ///
    /// # Errors
    /// On write failure.
    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()>;

    /// Flush. Called once, after the last contig.
    ///
    /// # Errors
    /// On write failure.
    fn finish(&mut self) -> io::Result<()>;
}

/// Create a writer for `format` on `out`.
pub fn new_writer<'a, W: Write + 'a>(
    format: OutputFormat,
    opts: WriterOptions,
    out: W,
) -> Box<dyn FeatureWriter + 'a> {
    match format {
        OutputFormat::Bed => Box::new(bed::BedWriter::new(out, opts)),
        OutputFormat::Ucsc => Box::new(ucsc::UcscWriter::new(out)),
        OutputFormat::Tsv => Box::new(tsv::TsvWriter::new(out, opts)),
    }
}

#[cfg(test)]
pub(crate) mod testdata {
    //! Shared sample features for writer snapshot tests.
    use cpgisle_core::region::{Feature, FeatureKind, IdAssigner, IslandStats, Side};
    use cpgisle_core::stats::ObsExpFormula;
    use smallvec::{SmallVec, smallvec};

    use super::{FeatureWriter, OutputFormat, WriterOptions, new_writer};

    fn base(contig_idx: u32, start: u64, end: u64, kind: FeatureKind) -> Feature {
        Feature {
            contig_idx,
            start,
            end,
            kind,
            side: None,
            parents: SmallVec::new(),
            members: 0,
            stats: None,
            score: None,
            p_value: None,
            algorithm: "ucsc",
        }
    }

    /// Two contigs: islands with stats, a shore with parents, a cluster.
    pub fn contigs() -> Vec<(&'static str, Vec<Feature>)> {
        let seq = {
            let mut s = b"CG".repeat(120);
            s.extend_from_slice(&[b'A'; 60]);
            s
        };
        let st = |a, b| Some(IslandStats::compute(&seq, a, b, ObsExpFormula::Ggf));

        let mut i1 = base(0, 0, 240, FeatureKind::Island);
        i1.stats = st(0, 240);
        i1.score = Some(2041.0);
        let mut i2 = base(0, 10, 300, FeatureKind::Island);
        i2.start = 1000;
        i2.end = 1290;
        i2.stats = st(10, 300);
        i2.score = Some(1500.0);
        i2.p_value = Some(3.25e-7);
        let mut shore = base(0, 240, 1000, FeatureKind::Shore);
        shore.parents = smallvec![0, 1];
        let mut cluster = base(0, 0, 1290, FeatureKind::Cluster);
        cluster.parents = smallvec![0, 1];
        cluster.members = 2;
        let mut north = base(0, 1290, 1400, FeatureKind::Shelf);
        north.side = Some(Side::South);
        north.parents = smallvec![1];
        let mut c0 = vec![i1, cluster, shore, i2, north];
        cpgisle_core::region::sort_features(&mut c0);

        let mut j1 = base(1, 5, 300, FeatureKind::Island);
        j1.stats = st(5, 300);
        j1.score = Some(17.0);
        vec![("chr1", c0), ("chr2", vec![j1])]
    }

    /// Render the sample through a writer.
    pub fn render(format: OutputFormat, opts: WriterOptions) -> String {
        let mut buf = Vec::new();
        {
            let mut w: Box<dyn FeatureWriter + '_> = new_writer(format, opts, &mut buf);
            let mut ids = IdAssigner::new();
            w.begin().unwrap();
            for (chrom, feats) in contigs() {
                let labels = ids.assign(&feats);
                w.write_contig(chrom, &feats, &labels).unwrap();
            }
            w.finish().unwrap();
        }
        String::from_utf8(buf).unwrap()
    }
}
