//! UCSC `cpgIslandExt` table writer (DESIGN §10.2). Islands only.
//!
//! Columns: `bin chrom chromStart chromEnd name length cpgNum gcNum perCpg
//! perGc obsExp`, no header. Number formatting follows the UCSC MySQL dumps
//! (verified against hg38 `cpgIslandExt.txt.gz`, ALGORITHMS §7): `perCpg` and
//! `perGc` to 1 decimal, `obsExp` to 2 decimals, trailing zeros removed.
//! `obsExp` is the Gardiner-Garden & Frommer ratio in single precision
//! ([`ggf_obs_exp_f32`]), which reproduces every published hg38 value (exact
//! 0.885 is published as `0.88`). `gcNum` is the true
//! C + G count; UCSC's own column is derived from the rounded `perGc` and can
//! differ by a few units (see `docs/validation/ucsc_m1.md`).

use std::io::{self, BufWriter, Write};

use cpgisle_core::region::{Feature, FeatureKind, FeatureLabels};
use cpgisle_core::stats::ggf_obs_exp_f32;

use super::FeatureWriter;
use super::fmt::trimmed;

/// UCSC table writer.
pub struct UcscWriter<W: Write> {
    out: BufWriter<W>,
}

impl<W: Write> UcscWriter<W> {
    /// Create a writer.
    pub fn new(out: W) -> Self {
        Self {
            out: BufWriter::new(out),
        }
    }
}

/// Largest end coordinate covered by the standard (non-extended) bin scheme.
const STANDARD_MAX_END: u64 = 1 << 29;

/// UCSC bin of `[start, end)` (standard scheme up to 512 Mb, extended above).
pub fn ucsc_bin(start: u64, end: u64) -> u64 {
    const STANDARD: [u64; 5] = [512 + 64 + 8 + 1, 64 + 8 + 1, 8 + 1, 1, 0];
    const EXTENDED: [u64; 6] = [
        4096 + 512 + 64 + 8 + 1,
        512 + 64 + 8 + 1,
        64 + 8 + 1,
        8 + 1,
        1,
        0,
    ];
    const EXTENDED_BASE: u64 = 4681;
    let end = end.max(start + 1);
    let (offsets, base): (&[u64], u64) = if end <= STANDARD_MAX_END {
        (&STANDARD, 0)
    } else {
        (&EXTENDED, EXTENDED_BASE)
    };
    let mut sb = start >> 17;
    let mut eb = (end - 1) >> 17;
    for &off in offsets {
        if sb == eb {
            return base + off + sb;
        }
        sb >>= 3;
        eb >>= 3;
    }
    // The coarsest level always has sb == eb for coordinates < 2^35.
    base
}

impl<W: Write> FeatureWriter for UcscWriter<W> {
    fn begin(&mut self) -> io::Result<()> {
        Ok(())
    }

    #[allow(clippy::cast_precision_loss)] // counts are far below 2^52
    fn write_contig(
        &mut self,
        chrom: &str,
        features: &[Feature],
        _labels: &[FeatureLabels],
    ) -> io::Result<()> {
        for f in features.iter().filter(|f| f.kind == FeatureKind::Island) {
            let Some(st) = f.stats else { continue };
            let gc = st.c + st.g;
            let len = st.length as f64;
            writeln!(
                self.out,
                "{}\t{chrom}\t{}\t{}\tCpG: {}\t{}\t{}\t{}\t{}\t{}\t{}",
                ucsc_bin(f.start, f.end),
                f.start,
                f.end,
                st.cpg,
                st.length,
                st.cpg,
                gc,
                trimmed(200.0 * st.cpg as f64 / len, 1),
                trimmed(100.0 * gc as f64 / len, 1),
                trimmed(f64::from(ggf_obs_exp_f32(st.cpg, st.length, st.c, st.g)), 2),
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
    use super::super::testdata::render;
    use super::super::{OutputFormat, WriterOptions};
    use super::*;

    #[test]
    fn bins_standard() {
        assert_eq!(ucsc_bin(0, 1), 585);
        assert_eq!(ucsc_bin(0, 1 << 17), 585);
        assert_eq!(ucsc_bin((1 << 17) - 1, (1 << 17) + 1), 73);
        assert_eq!(ucsc_bin(1 << 17, 2 << 17), 586);
        assert_eq!(ucsc_bin(0, 1 << 20), 73);
        assert_eq!(ucsc_bin(0, 1 << 23), 9);
        assert_eq!(ucsc_bin(0, 1 << 26), 1);
        assert_eq!(ucsc_bin(0, 1 << 29), 0);
        // Rows from hg38 cpgIslandExt.
        assert_eq!(ucsc_bin(28735, 29737), 585);
        assert_eq!(ucsc_bin(5_020_207, 5_023_177), 623);
        assert_eq!(ucsc_bin(62_683_275, 62_683_476), 1063);
    }

    #[test]
    fn bins_extended() {
        let b = ucsc_bin(1 << 29, (1 << 29) + 1);
        assert!(b > 4681);
        assert_eq!(b, 4681 + 4681 + (1 << 12));
    }

    #[test]
    fn obs_exp_single_precision() {
        // hg38 chr22:32443223-32443459 (unmasked): cpg 18, length 236, C 80, G 60.
        // Exact obs/exp is 0.885; UCSC publishes 0.88.
        assert_eq!(trimmed(18.0 * 236.0 / (80.0 * 60.0), 2), "0.89");
        assert_eq!(
            trimmed(f64::from(ggf_obs_exp_f32(18, 236, 80, 60)), 2),
            "0.88"
        );
    }

    #[test]
    fn ucsc_islands_only() {
        insta::assert_snapshot!(render(OutputFormat::Ucsc, WriterOptions::default()));
    }
}
