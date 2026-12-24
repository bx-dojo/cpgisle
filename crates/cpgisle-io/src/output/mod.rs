//! Feature writers (DESIGN §10).
//!
//! A writer receives the features of one contig at a time, already sorted and
//! labelled by the collector, and must not reorder them.

pub mod bed;
mod fmt;
pub mod gff3;
pub mod json;
pub mod profile;
pub mod stats;
pub mod track;
pub mod tsv;
pub mod ucsc;

use std::io::{self, Write};

use noodles_bgzf as bgzf;

use cpgisle_core::measures::MeasureSet;
use cpgisle_core::region::{Feature, FeatureKind, FeatureLabels};

/// Output format (`--format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    /// BED6, optionally with extra columns.
    Bed,
    /// UCSC `cpgIslandExt` table layout (islands only).
    Ucsc,
    /// Tab-separated, all fields, with header.
    Tsv,
    /// GFF3.
    Gff3,
    /// One JSON document.
    Json,
    /// One JSON object per line.
    Ndjson,
}

impl OutputFormat {
    /// File extension used with `--prefix`.
    pub fn extension(self) -> &'static str {
        match self {
            Self::Bed => "bed",
            Self::Ucsc => "txt",
            Self::Tsv => "tsv",
            Self::Gff3 => "gff3",
            Self::Json => "json",
            Self::Ndjson => "ndjson",
        }
    }
}

/// File name part of a feature kind with `--prefix` (`P.<part>.<ext>`):
/// `islands`, `shores`, `shelves`, `opensea`, `clusters`.
pub fn kind_file_part(kind: FeatureKind) -> &'static str {
    match kind {
        FeatureKind::Island => "islands",
        FeatureKind::Shore => "shores",
        FeatureKind::Shelf => "shelves",
        FeatureKind::OpenSea => "opensea",
        FeatureKind::Cluster => "clusters",
    }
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
    /// Measure columns to write after the others (all formats but `ucsc` and
    /// `bed` without `bed_extra`).
    pub measures: MeasureSet,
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
        OutputFormat::Gff3 => Box::new(gff3::Gff3Writer::new(out, opts)),
        OutputFormat::Json => Box::new(json::JsonWriter::json(out, opts)),
        OutputFormat::Ndjson => Box::new(json::JsonWriter::ndjson(out, opts)),
    }
}

/// True if output to `path` is bgzip-compressed: the name ends in `.gz` or
/// `.bgz` (DESIGN §10).
pub fn is_bgzip_path(path: &std::path::Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz") || e.eq_ignore_ascii_case("bgz"))
}

/// BGZF (bgzip) compression of a byte stream, so the output can be indexed
/// with tabix. `flush` finishes the stream (last block and the EOF marker)
/// and reports its errors; writers flush exactly once, at the end.
///
/// With more than one thread, blocks are compressed in parallel. Blocks are
/// cut at the same places and compressed at the same level either way, so
/// the bytes are identical for any number of threads.
pub struct BgzfOutput<W: Write + Send + 'static> {
    inner: Option<Bgzf<W>>,
}

enum Bgzf<W: Write + Send + 'static> {
    Single(bgzf::io::Writer<W>),
    Parallel(bgzf::io::MultithreadedWriter<W>),
}

impl<W: Write + Send + 'static> BgzfOutput<W> {
    /// Compress into `out`, using `threads` compression threads (≤ 1: on the
    /// calling thread).
    pub fn new(out: W, threads: usize) -> Self {
        let inner = match std::num::NonZero::new(threads).filter(|n| n.get() > 1) {
            Some(n) => Bgzf::Parallel(bgzf::io::MultithreadedWriter::with_worker_count(n, out)),
            None => Bgzf::Single(bgzf::io::Writer::new(out)),
        };
        Self { inner: Some(inner) }
    }
}

impl<W: Write + Send + 'static> Write for BgzfOutput<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match &mut self.inner {
            Some(Bgzf::Single(w)) => w.write(buf),
            Some(Bgzf::Parallel(w)) => w.write(buf),
            None => Err(io::Error::other(
                "write after the bgzip stream was finished",
            )),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self.inner.take() {
            Some(Bgzf::Single(w)) => w.finish()?.flush(),
            Some(Bgzf::Parallel(mut w)) => w.finish()?.flush(),
            None => Ok(()),
        }
    }
}

/// Writes each feature kind to its own writer (`--prefix`). Features of a
/// kind without a writer are an error in debug builds and dropped otherwise.
pub struct SplitWriter<'a> {
    parts: Vec<(FeatureKind, Box<dyn FeatureWriter + 'a>)>,
}

impl<'a> SplitWriter<'a> {
    /// One writer per kind.
    pub fn new(parts: Vec<(FeatureKind, Box<dyn FeatureWriter + 'a>)>) -> Self {
        Self { parts }
    }
}

impl FeatureWriter for SplitWriter<'_> {
    fn begin(&mut self) -> io::Result<()> {
        self.parts.iter_mut().try_for_each(|(_, w)| w.begin())
    }

    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        labels: &[FeatureLabels],
    ) -> io::Result<()> {
        debug_assert!(
            features
                .iter()
                .all(|f| self.parts.iter().any(|(k, _)| *k == f.kind)),
            "feature kind without a writer"
        );
        for (kind, w) in &mut self.parts {
            let (f, l): (Vec<Feature>, Vec<FeatureLabels>) = features
                .iter()
                .zip(labels)
                .filter(|(f, _)| f.kind == *kind)
                .map(|(f, l)| (f.clone(), l.clone()))
                .unzip();
            if !f.is_empty() {
                w.write_contig(chrom, &f, &l)?;
            }
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.parts.iter_mut().try_for_each(|(_, w)| w.finish())
    }
}

#[cfg(test)]
mod split_tests {
    use cpgisle_core::region::{FeatureKind, IdAssigner};

    use super::testdata::contigs;
    use super::{FeatureWriter, OutputFormat, SplitWriter, WriterOptions, new_writer};

    #[test]
    fn split_output_equals_filtered_single_stream() {
        let kinds = [
            FeatureKind::Island,
            FeatureKind::Shore,
            FeatureKind::Shelf,
            FeatureKind::Cluster,
        ];
        let mut bufs: Vec<Vec<u8>> = vec![Vec::new(); kinds.len()];
        {
            let parts = kinds
                .iter()
                .zip(bufs.iter_mut())
                .map(|(&k, b)| {
                    (
                        k,
                        new_writer(OutputFormat::Bed, WriterOptions::default(), b),
                    )
                })
                .collect();
            let mut w = SplitWriter::new(parts);
            let mut ids = IdAssigner::new();
            w.begin().unwrap();
            for (chrom, feats) in contigs() {
                let labels = ids.assign(&feats);
                w.write_contig(chrom, &feats, &labels).unwrap();
            }
            w.finish().unwrap();
        }
        let whole = super::testdata::render(OutputFormat::Bed, WriterOptions::default());
        for (k, b) in kinds.iter().zip(&bufs) {
            let part = String::from_utf8(b.clone()).unwrap();
            let prefix = format!("\t{}_", k.id_prefix());
            let expected: String = whole
                .lines()
                .filter(|l| l.contains(&prefix))
                .flat_map(|l| [l, "\n"])
                .collect();
            assert_eq!(part, expected, "{k:?}");
            assert!(!part.is_empty(), "{k:?}");
        }
    }
}

#[cfg(test)]
pub(crate) mod testdata {
    //! Shared sample features for writer snapshot tests.
    use cpgisle_core::measures::{IslandMeasures, MeasureSet};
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
            measures: IslandMeasures::default(),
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
        i1.measures = IslandMeasures {
            kmer_copies: Some(22886.5),
            flank_contrast: Some(3.485_58),
        };
        let mut i2 = base(0, 10, 300, FeatureKind::Island);
        i2.start = 1000;
        i2.end = 1290;
        i2.stats = st(10, 300);
        i2.score = Some(1500.0);
        i2.p_value = Some(3.25e-7);
        i2.measures = IslandMeasures {
            kmer_copies: Some(2.0),
            flank_contrast: Some(-0.25),
        };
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

    /// Both measures requested.
    pub const BOTH: MeasureSet = MeasureSet {
        kmer_copies: true,
        flank_contrast: true,
    };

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
