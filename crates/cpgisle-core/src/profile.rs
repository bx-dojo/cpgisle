//! Sliding-window composition profiles (`cpgisle profile`, DESIGN §11, decisions
//! 2026-12-08).
//!
//! Windows are `[s, s + window)` for `s = 0, step, 2·step, …` while the window
//! fits in the contig (`step <= window`). Counts are over the window's
//! `A C G T` bases; a CpG counts if both bases are inside the window
//! (invariant 2). Metrics other than `cpg-count` are undefined (`None`) when
//! fewer than half of the window's bases are ACGT, so assembly gaps neither
//! dilute nor fake values.
//!
//! For bedGraph, a window's value is placed on its central step-wide tile
//! `[s + (window − step) / 2, + step)`; consecutive tiles neither overlap nor
//! leave gaps (a centred rolling value).

use crate::chunk::{map_pieces, pieces};
use crate::region::to_usize;
use crate::stats::ObsExpFormula;

/// A profile metric (`--metric`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Metric {
    /// `(C + G) / ACGT`.
    Gc,
    /// Observed/expected CpG ratio over the ACGT bases.
    ObsExp,
    /// CpGs per ACGT base.
    CpgDensity,
    /// Number of CpGs.
    CpgCount,
}

impl Metric {
    /// Column name (`gc`, `obs_exp`, `cpg_density`, `cpg_count`).
    pub fn column(self) -> &'static str {
        match self {
            Self::Gc => "gc",
            Self::ObsExp => "obs_exp",
            Self::CpgDensity => "cpg_density",
            Self::CpgCount => "cpg_count",
        }
    }

    /// Name on the command line and in file names (`gc`, `obs-exp`, …).
    pub fn cli_name(self) -> &'static str {
        match self {
            Self::Gc => "gc",
            Self::ObsExp => "obs-exp",
            Self::CpgDensity => "cpg-density",
            Self::CpgCount => "cpg-count",
        }
    }

    /// Whether values are integers.
    pub fn is_count(self) -> bool {
        self == Self::CpgCount
    }
}

/// Window geometry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProfileParams {
    /// Window length (≥ 1, ≤ `u32::MAX`).
    pub window: u64,
    /// Distance between window starts (1 ≤ step ≤ window).
    pub step: u64,
}

/// Counts of one window.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct WindowCounts {
    /// A, C, G and T bases.
    pub acgt: u32,
    /// C bases.
    pub c: u32,
    /// G bases.
    pub g: u32,
    /// CpGs with both bases in the window.
    pub cpg: u32,
}

/// The windows of one contig, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigProfile {
    /// Geometry.
    pub params: ProfileParams,
    /// Counts of window `i`, which starts at `i * step`.
    pub windows: Vec<WindowCounts>,
}

impl ContigProfile {
    /// Window `i` as `[start, end)`.
    pub fn window(&self, i: usize) -> (u64, u64) {
        let s = i as u64 * self.params.step;
        (s, s + self.params.window)
    }

    /// The bedGraph tile of window `i`: its central `step` bases.
    pub fn tile(&self, i: usize) -> (u64, u64) {
        let p = self.params;
        let s = i as u64 * p.step + (p.window - p.step) / 2;
        (s, s + p.step)
    }

    /// Value of `metric` in window `i` (`None` if undefined).
    pub fn value(&self, i: usize, metric: Metric, formula: ObsExpFormula) -> Option<f64> {
        let w = self.windows[i];
        if metric == Metric::CpgCount {
            return Some(f64::from(w.cpg));
        }
        if 2 * u64::from(w.acgt) < self.params.window {
            return None;
        }
        let acgt = f64::from(w.acgt);
        Some(match metric {
            Metric::Gc => f64::from(w.c + w.g) / acgt,
            Metric::CpgDensity => f64::from(w.cpg) / acgt,
            Metric::ObsExp => formula.compute(
                u64::from(w.acgt),
                u64::from(w.c),
                u64::from(w.g),
                u64::from(w.cpg),
            ),
            Metric::CpgCount => unreachable!("handled above"),
        })
    }
}

/// Signed change of the counts.
#[derive(Debug, Clone, Copy, Default)]
struct Delta {
    acgt: i64,
    c: i64,
    g: i64,
    cpg: i64,
}

/// Counts of the bases in `seq[from..to]`, and of CpGs starting at
/// `i ∈ [cpg_from, cpg_to)`.
fn counts(seq: &[u8], from: usize, to: usize, cpg_from: usize, cpg_to: usize) -> Delta {
    let mut d = Delta::default();
    for &b in &seq[from..to] {
        match b {
            b'C' => d.c += 1,
            b'G' => d.g += 1,
            b'A' | b'T' => {}
            _ => continue,
        }
        d.acgt += 1;
    }
    for i in cpg_from..cpg_to {
        if seq[i] == b'C' && seq[i + 1] == b'G' {
            d.cpg += 1;
        }
    }
    d
}

/// Windows of a normalized contig.
///
/// # Panics
/// If the parameters violate `1 <= step <= window <= u32::MAX`.
pub fn profile(seq: &[u8], params: ProfileParams) -> ContigProfile {
    let ProfileParams { window, step } = params;
    assert!(
        step >= 1 && step <= window && u32::try_from(window).is_ok(),
        "invalid profile parameters {params:?}"
    );
    let (w, st) = (to_usize(window), to_usize(step));
    let len = seq.len();
    let mut windows = Vec::new();
    if len < w {
        return ContigProfile { params, windows };
    }
    windows.reserve((len - w) / st + 1);
    // CpG starts i with both bases in [s, s + w) are i ∈ [s, s + w − 1).
    let mut cur = counts(seq, 0, w, 0, w - 1);
    let mut s = 0;
    loop {
        // Counts never exceed the window length, which fits in u32.
        let narrow = |x: i64| u32::try_from(x).expect("count within window");
        windows.push(WindowCounts {
            acgt: narrow(cur.acgt),
            c: narrow(cur.c),
            g: narrow(cur.g),
            cpg: narrow(cur.cpg),
        });
        if s + st + w > len {
            break;
        }
        let out = counts(seq, s, s + st, s, s + st);
        let inn = counts(seq, s + w, s + w + st, s + w - 1, s + w - 1 + st);
        cur.acgt += inn.acgt - out.acgt;
        cur.c += inn.c - out.c;
        cur.g += inn.g - out.g;
        cur.cpg += inn.cpg - out.cpg;
        s += st;
    }
    ContigProfile { params, windows }
}

/// [`profile`] with the windows split into pieces of about `chunk_size`
/// positions computed in parallel on the current `rayon` pool (`0` = one
/// piece). Windows depend on their own bases only, so each piece profiles
/// the bases its windows cover; the result is identical.
///
/// # Panics
/// As [`profile`].
pub fn profile_chunked(seq: &[u8], params: ProfileParams, chunk_size: u64) -> ContigProfile {
    let (w, st) = (to_usize(params.window), to_usize(params.step));
    let count = if seq.len() < w || st == 0 {
        0
    } else {
        (seq.len() - w) / st + 1
    };
    let per_piece = if chunk_size == 0 {
        0
    } else {
        (chunk_size / params.step).max(1)
    };
    let parts = pieces(count, per_piece);
    if parts.len() <= 1 {
        return profile(seq, params);
    }
    let windows = map_pieces(&parts, |r| {
        let bases = &seq[r.start * st..(r.end - 1) * st + w];
        profile(bases, params).windows
    })
    .concat();
    ContigProfile { params, windows }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::Composition;
    use proptest::prelude::*;

    #[test]
    fn by_hand() {
        //            0123456789
        let seq = b"CGNNACGTCG";
        let p = profile(seq, ProfileParams { window: 4, step: 2 });
        // [0,4) CGNN, [2,6) NNAC, [4,8) ACGT, [6,10) GTCG
        let w = |acgt, c, g, cpg| WindowCounts { acgt, c, g, cpg };
        assert_eq!(
            p.windows,
            vec![w(2, 1, 1, 1), w(2, 1, 0, 0), w(4, 1, 1, 1), w(4, 1, 2, 1)]
        );
        assert_eq!(p.window(3), (6, 10));
        assert_eq!(p.tile(0), (1, 3));
        assert_eq!(p.tile(3), (7, 9));
        let f = ObsExpFormula::Ggf;
        assert_eq!(p.value(0, Metric::Gc, f), Some(1.0)); // exactly half ACGT
        assert_eq!(p.value(1, Metric::CpgDensity, f), Some(0.0));
        assert_eq!(p.value(2, Metric::ObsExp, f), Some(4.0)); // 1·4/(1·1)
        assert_eq!(p.value(3, Metric::CpgCount, f), Some(1.0));
        // A window with < half ACGT has no value, except the CpG count.
        let q = profile(b"NNNCG", ProfileParams { window: 5, step: 5 });
        assert_eq!(q.value(0, Metric::Gc, f), None);
        assert_eq!(q.value(0, Metric::CpgCount, f), Some(1.0));
        let short = profile(b"ACG", ProfileParams { window: 4, step: 1 });
        assert_eq!(short.windows, []);
    }

    fn seq_strategy() -> impl Strategy<Value = Vec<u8>> {
        proptest::collection::vec(prop::sample::select(b"ACGTN".to_vec()), 0..300)
    }

    proptest! {
        /// Sliding counts equal direct counts of every window.
        #[test]
        fn sliding_equals_direct(seq in seq_strategy(), window in 1u64..40, step_frac in 1u64..=40) {
            let step = 1 + (step_frac - 1) % window;
            let p = profile(&seq, ProfileParams { window, step });
            let expected = if (seq.len() as u64) < window {
                0
            } else {
                (seq.len() as u64 - window) / step + 1
            };
            prop_assert_eq!(p.windows.len() as u64, expected);
            for chunk in [1, step, 2 * step + 1, 97] {
                prop_assert_eq!(&profile_chunked(&seq, ProfileParams { window, step }, chunk), &p);
            }
            for (i, wc) in p.windows.iter().enumerate() {
                let (s, e) = p.window(i);
                let k = Composition::count(&seq[to_usize(s)..to_usize(e)]);
                prop_assert_eq!(u64::from(wc.acgt), k.length - k.n);
                prop_assert_eq!((u64::from(wc.c), u64::from(wc.g), u64::from(wc.cpg)), (k.c, k.g, k.cpg));
                let (ts, te) = p.tile(i);
                prop_assert!(s <= ts && te <= e && te - ts == step);
                if i > 0 {
                    prop_assert_eq!(p.tile(i - 1).1, ts);
                }
            }
        }
    }
}
