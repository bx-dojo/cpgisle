//! Number and field formatting shared by writers.

use std::fmt::{self, Display};

use cpgisle_core::measures::MeasureSet;
use cpgisle_core::region::{Feature, FeatureLabels};

/// Placeholder for empty fields.
pub const EMPTY: &str = ".";

/// Fixed 4-decimal float, or `.`.
pub struct F4(pub Option<f64>);

impl Display for F4 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            Some(x) => write!(f, "{x:.4}"),
            None => f.write_str(EMPTY),
        }
    }
}

/// Score: a whole number without decimals (`773`), otherwise 4 decimals; or `.`.
pub struct Score(pub Option<f64>);

impl Display for Score {
    #[allow(clippy::float_cmp)] // exact test for an integral value
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            Some(x) if x.is_finite() && x == x.trunc() => write!(f, "{x:.0}"),
            other => F4(other).fmt(f),
        }
    }
}

/// p-value in scientific notation with 3 decimals (`3.250e-7`), or `.`.
pub struct PValue(pub Option<f64>);

impl Display for PValue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            Some(x) => write!(f, "{x:.3e}"),
            None => f.write_str(EMPTY),
        }
    }
}

/// Any displayable value, or `.`.
pub struct Opt<T>(pub Option<T>);

impl<T: Display> Display for Opt<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            Some(x) => x.fmt(f),
            None => f.write_str(EMPTY),
        }
    }
}

/// Names of the measure columns, in output order.
pub fn measure_columns(set: MeasureSet) -> impl Iterator<Item = &'static str> {
    [
        (set.kmer_copies, KMER_COPIES),
        (set.flank_contrast, FLANK_CONTRAST),
    ]
    .into_iter()
    .filter_map(|(on, name)| on.then_some(name))
}

/// Column of `IslandMeasures::kmer_copies`.
pub const KMER_COPIES: &str = "kmer_copies";

/// Column of `IslandMeasures::flank_contrast`.
pub const FLANK_CONTRAST: &str = "flank_contrast";

/// The requested measures as tab-separated fields, each after a tab: the copy
/// number in its shortest form (`2`, `22886.5`), the contrast with 4 decimals.
pub struct MeasureFields<'a>(pub &'a Feature, pub MeasureSet);

impl Display for MeasureFields<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let m = &self.0.measures;
        if self.1.kmer_copies {
            write!(f, "\t{}", Opt(m.kmer_copies))?;
        }
        if self.1.flank_contrast {
            write!(f, "\t{}", F4(m.flank_contrast))?;
        }
        Ok(())
    }
}

/// Comma-separated parent IDs, or `.`.
pub struct Parents<'a>(pub &'a FeatureLabels);

impl Display for Parents<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.parents.is_empty() {
            return f.write_str(EMPTY);
        }
        for (i, p) in self.0.parents.iter().enumerate() {
            if i > 0 {
                f.write_str(",")?;
            }
            p.fmt(f)?;
        }
        Ok(())
    }
}

/// `decimals`-place float with trailing zeros (and a trailing `.`) removed,
/// matching how the UCSC MySQL dumps print `float` columns (`73`, `22.2`,
/// `0.85`). Rounding is that of Rust's formatter (exact decimal expansion of
/// the binary value, ties to even), the same as C `printf`.
pub fn trimmed(x: f64, decimals: usize) -> String {
    let mut s = format!("{x:.decimals$}");
    if s.contains('.') {
        let keep = s.trim_end_matches('0').trim_end_matches('.').len();
        s.truncate(keep);
    }
    if s == "-0" {
        "0".clone_into(&mut s);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trimmed_matches_mysql_dump_style() {
        assert_eq!(trimmed(73.0, 1), "73");
        assert_eq!(trimmed(22.15, 1), "22.1"); // 22.15 is 22.1499… in binary
        assert_eq!(trimmed(0.85, 2), "0.85");
        assert_eq!(trimmed(1.0, 2), "1");
        assert_eq!(trimmed(0.6049, 2), "0.6");
        assert_eq!(trimmed(-0.001, 2), "0");
        assert_eq!(trimmed(100.0, 1), "100");
    }

    #[test]
    fn optional_fields() {
        assert_eq!(F4(Some(0.5)).to_string(), "0.5000");
        assert_eq!(F4(None).to_string(), ".");
        assert_eq!(PValue(Some(3.25e-7)).to_string(), "3.250e-7");
        assert_eq!(Opt(Some(3)).to_string(), "3");
        assert_eq!(Score(Some(773.0)).to_string(), "773");
        assert_eq!(Score(Some(-2.0)).to_string(), "-2");
        assert_eq!(Score(Some(0.25)).to_string(), "0.2500");
        assert_eq!(Score(None).to_string(), ".");
    }
}
