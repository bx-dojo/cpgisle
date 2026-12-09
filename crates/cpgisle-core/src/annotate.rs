//! Island annotation (DESIGN §7, ALGORITHMS §5): merging nearby islands,
//! shores / shelves / open sea, and island clusters.
//!
//! All functions work on one contig's islands, sorted by start.

use smallvec::SmallVec;

use crate::detect::{Evaluator, RawIsland};
use crate::interval::{Interval, clip, complement, merge, subtract_into};
use crate::region::{FeatureKind, Side, to_usize};
use crate::stats::Composition;

/// A derived feature (flank or cluster) before statistics and IDs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    /// Start (0-based).
    pub start: u64,
    /// End (exclusive).
    pub end: u64,
    /// Shore, shelf, open sea or cluster.
    pub kind: FeatureKind,
    /// Set when every contributing flank lies on the same side.
    pub side: Option<Side>,
    /// Indices of the islands it derives from, ascending.
    pub parents: SmallVec<[u32; 2]>,
    /// Number of member islands (clusters).
    pub members: u32,
}

/// Which flanks to report, and their widths (DESIGN §7.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlankParams {
    /// Shore width (bp), adjacent to the island.
    pub shore_width: u64,
    /// Shelf width (bp), beyond the shore.
    pub shelf_width: u64,
    /// Report shores.
    pub shores: bool,
    /// Report shelves.
    pub shelves: bool,
    /// Report open sea.
    pub open_sea: bool,
}

impl Default for FlankParams {
    /// 2-kb shores and shelves, none reported.
    fn default() -> Self {
        Self {
            shore_width: 2000,
            shelf_width: 2000,
            shores: false,
            shelves: false,
            open_sea: false,
        }
    }
}

impl FlankParams {
    /// True if any flank kind is reported.
    pub fn any(&self) -> bool {
        self.shores || self.shelves || self.open_sea
    }
}

/// A flank piece with the island it comes from.
type Piece = (Interval, u32, Side);

/// Shores, shelves and open sea of `islands` (sorted, non-overlapping) on a
/// contig of `len` bp (DESIGN §7.1):
///
/// 1. Each island `[s, e)` has shores `[s−W1, s)` and `[e, e+W1)` and shelves
///    `[s−W1−W2, s−W1)` and `[e+W1, e+W1+W2)`, clipped to the contig.
/// 2. Precedence island > shore > shelf > open sea: islands are removed from
///    shores; islands and all shores (reported or not) from shelves.
/// 3. Overlapping or touching pieces of one kind are merged; `parents` lists
///    every contributing island, `side` is set if all pieces share it.
/// 4. Open sea is the rest of the contig.
///
/// The result is sorted by start within each kind (kinds concatenated).
pub fn flanks(islands: &[Interval], len: u64, p: &FlankParams) -> Vec<Region> {
    if !p.any() {
        return Vec::new();
    }
    let (w1, w2) = (i128::from(p.shore_width), i128::from(p.shelf_width));
    let mut shores: Vec<Piece> = Vec::new();
    let mut shelves: Vec<Piece> = Vec::new();
    for (i, &(s, e)) in islands.iter().enumerate() {
        let idx = u32::try_from(i).unwrap_or(u32::MAX);
        let (s, e) = (i128::from(s), i128::from(e));
        let add = |v: &mut Vec<Piece>, a: i128, b: i128, side: Side| {
            if let Some(iv) = clip(a, b, len) {
                v.push((iv, idx, side));
            }
        };
        add(&mut shores, s - w1, s, Side::North);
        add(&mut shores, e, e + w1, Side::South);
        add(&mut shelves, s - w1 - w2, s - w1, Side::North);
        add(&mut shelves, e + w1, e + w1 + w2, Side::South);
    }
    let island_cut = merge(islands.iter().copied());
    let mut out = Vec::new();
    if p.shores {
        out.extend(attribute(&shores, &island_cut, FeatureKind::Shore));
    }
    if p.shelves {
        let cut = merge(island_cut.iter().copied().chain(shores.iter().map(|x| x.0)));
        out.extend(attribute(&shelves, &cut, FeatureKind::Shelf));
    }
    if p.open_sea {
        let covered = merge(
            island_cut
                .iter()
                .copied()
                .chain(shores.iter().chain(&shelves).map(|x| x.0)),
        );
        out.extend(
            complement(&covered, len)
                .into_iter()
                .map(|(start, end)| Region {
                    start,
                    end,
                    kind: FeatureKind::OpenSea,
                    side: None,
                    parents: SmallVec::new(),
                    members: 0,
                }),
        );
    }
    out
}

/// Remove `cut` (merged) from every piece, then merge overlapping or
/// touching pieces into regions that keep their sources as parents.
fn attribute(pieces: &[Piece], cut: &[Interval], kind: FeatureKind) -> Vec<Region> {
    let mut parts: Vec<Piece> = Vec::with_capacity(pieces.len());
    let mut buf = Vec::new();
    for &(iv, parent, side) in pieces {
        buf.clear();
        subtract_into(iv, cut, &mut buf);
        parts.extend(buf.iter().map(|&iv| (iv, parent, side)));
    }
    parts.sort_unstable_by_key(|&((s, e), parent, _)| (s, e, parent));
    let mut out: Vec<Region> = Vec::new();
    for ((s, e), parent, side) in parts {
        match out.last_mut() {
            Some(r) if s <= r.end => {
                r.end = r.end.max(e);
                if r.side != Some(side) {
                    r.side = None;
                }
                if !r.parents.contains(&parent) {
                    r.parents.push(parent);
                }
            }
            _ => out.push(Region {
                start: s,
                end: e,
                kind,
                side: Some(side),
                parents: SmallVec::from_slice(&[parent]),
                members: 0,
            }),
        }
    }
    for r in &mut out {
        r.parents.sort_unstable();
    }
    out
}

/// Merging of nearby islands (DESIGN §7.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MergeParams {
    /// Islands with `next.start − prev.end ≤ gap` are merged (overlapping
    /// islands always are).
    pub gap: u64,
    /// Keep a merge only if the merged island passes the detector's filters.
    pub refilter: bool,
}

/// Merge islands (sorted by start) left to right (ALGORITHMS §5).
///
/// Each island is merged into the island before it (itself possibly a
/// merge) when the gap is at most `gap`. With an evaluator, a merged
/// island's score and p-value are recomputed; with `refilter`, a merge whose
/// result fails the detector's filters is not made and the island starts a
/// new group. Without an evaluator a merged island has no score.
///
/// Overlapping islands are supported only without an evaluator (they do not
/// occur in detector output).
pub fn merge_islands(
    islands: &[RawIsland],
    p: MergeParams,
    seq: Option<&[u8]>,
    eval: Option<&Evaluator<'_>>,
) -> Vec<RawIsland> {
    let judge = eval.zip(seq);
    let count = |s: &[u8], a: u64, b: u64| Composition::count(&s[to_usize(a)..to_usize(b)]);
    let mut out: Vec<(RawIsland, Option<Composition>)> = Vec::with_capacity(islands.len());
    for &isl in islands {
        let own = judge.map(|(_, s)| count(s, isl.start, isl.end));
        let close = out
            .last_mut()
            .filter(|(last, _)| isl.start <= last.end.saturating_add(p.gap));
        if let Some((last, last_k)) = close {
            let end = last.end.max(isl.end);
            let ev = judge.map(|(f, s)| {
                debug_assert!(
                    isl.start >= last.end,
                    "overlapping islands with an evaluator"
                );
                let k = match (last_k.as_ref(), own.as_ref()) {
                    (Some(l), Some(r)) => {
                        Composition::join(l, r, s, to_usize(last.end), to_usize(isl.start))
                    }
                    _ => count(s, last.start, end),
                };
                (f(&k), k)
            });
            if !(p.refilter && ev.as_ref().is_some_and(|(e, _)| !e.passes)) {
                last.end = end;
                last.score = ev.as_ref().and_then(|(e, _)| e.score);
                last.p_value = ev.as_ref().and_then(|(e, _)| e.p_value);
                *last_k = ev.map(|(_, k)| k);
                continue;
            }
        }
        out.push((isl, own));
    }
    out.into_iter().map(|(isl, _)| isl).collect()
}

/// Island clusters (DESIGN §7.3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ClusterParams {
    /// Consecutive islands with `next.start − prev.end ≤ gap` are linked.
    pub gap: u64,
    /// Smallest reported cluster.
    pub min_members: u32,
}

/// Single-linkage clusters of `islands` (sorted, non-overlapping): each
/// spans its first island's start to its last island's end.
pub fn clusters(islands: &[Interval], p: ClusterParams) -> Vec<Region> {
    let mut out = Vec::new();
    let mut group: Option<Region> = None;
    let mut flush = |g: Option<Region>| {
        if let Some(g) = g.filter(|g| g.members >= p.min_members) {
            out.push(g);
        }
    };
    for (i, &(s, e)) in islands.iter().enumerate() {
        let idx = u32::try_from(i).unwrap_or(u32::MAX);
        match &mut group {
            Some(g) if s <= g.end.saturating_add(p.gap) => {
                g.end = g.end.max(e);
                g.members += 1;
                g.parents.push(idx);
            }
            _ => {
                flush(group.take());
                group = Some(Region {
                    start: s,
                    end: e,
                    kind: FeatureKind::Cluster,
                    side: None,
                    parents: SmallVec::from_slice(&[idx]),
                    members: 1,
                });
            }
        }
    }
    flush(group);
    out
}

#[cfg(test)]
#[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)] // small test data
mod tests {
    use super::*;
    use crate::detect::Evaluation;
    use crate::interval::is_merged;
    use proptest::prelude::*;

    fn fp(shores: bool, shelves: bool, open_sea: bool) -> FlankParams {
        FlankParams {
            shore_width: 10,
            shelf_width: 5,
            shores,
            shelves,
            open_sea,
        }
    }

    fn of(v: &[Region], kind: FeatureKind) -> Vec<(u64, u64, Option<Side>, Vec<u32>)> {
        v.iter()
            .filter(|r| r.kind == kind)
            .map(|r| (r.start, r.end, r.side, r.parents.to_vec()))
            .collect()
    }

    #[test]
    fn flanks_by_hand() {
        // Islands [20,30) and [36,50) on 70 bp; shores 10, shelves 5.
        use Side::{North, South};
        let r = flanks(&[(20, 30), (36, 50)], 70, &fp(true, true, true));
        assert_eq!(
            of(&r, FeatureKind::Shore),
            vec![
                (10, 20, Some(North), vec![0]),
                (30, 36, None, vec![0, 1]),
                (50, 60, Some(South), vec![1])
            ]
        );
        // Island 1's north shelf [21,26) lies in island 0 → gone.
        assert_eq!(
            of(&r, FeatureKind::Shelf),
            vec![
                (5, 10, Some(North), vec![0]),
                (60, 65, Some(South), vec![1])
            ]
        );
        assert_eq!(
            of(&r, FeatureKind::OpenSea),
            vec![(0, 5, None, vec![]), (65, 70, None, vec![])]
        );
    }

    #[test]
    fn flanks_clip_at_contig_ends_and_shelves_respect_unreported_shores() {
        let r = flanks(&[(3, 10)], 18, &fp(false, true, false));
        assert_eq!(of(&r, FeatureKind::Shore), vec![]);
        // North shelf is clipped away; south shelf [20, 25) is beyond the end.
        assert_eq!(of(&r, FeatureKind::Shelf), vec![]);
        let r = flanks(&[(3, 10)], 23, &fp(false, true, false));
        assert_eq!(
            of(&r, FeatureKind::Shelf),
            vec![(20, 23, Some(Side::South), vec![0])]
        );
        assert_eq!(flanks(&[(3, 10)], 23, &fp(false, false, false)), vec![]);
        // No islands: the whole contig is open sea.
        let r = flanks(&[], 23, &fp(true, true, true));
        assert_eq!(of(&r, FeatureKind::OpenSea), vec![(0, 23, None, vec![])]);
    }

    #[test]
    fn clusters_by_hand() {
        let isl = [(0, 10), (15, 20), (40, 50), (52, 60), (61, 70), (100, 110)];
        let c = clusters(
            &isl,
            ClusterParams {
                gap: 5,
                min_members: 2,
            },
        );
        let got: Vec<_> = c
            .iter()
            .map(|r| (r.start, r.end, r.members, r.parents.to_vec()))
            .collect();
        assert_eq!(
            got,
            vec![(0, 20, 2, vec![0, 1]), (40, 70, 3, vec![2, 3, 4])]
        );
        let c = clusters(
            &isl,
            ClusterParams {
                gap: 5,
                min_members: 3,
            },
        );
        assert_eq!(c.len(), 1);
        let c = clusters(
            &isl,
            ClusterParams {
                gap: 0,
                min_members: 1,
            },
        );
        assert_eq!(c.len(), 6);
    }

    fn raw(start: u64, end: u64, score: Option<f64>) -> RawIsland {
        RawIsland {
            start,
            end,
            score,
            p_value: None,
        }
    }

    #[test]
    fn merge_by_hand() {
        let isl = [
            raw(0, 10, Some(1.0)),
            raw(13, 20, Some(2.0)),
            raw(30, 40, Some(3.0)),
        ];
        let m = merge_islands(
            &isl,
            MergeParams {
                gap: 3,
                refilter: false,
            },
            None,
            None,
        );
        assert_eq!(m, vec![raw(0, 20, None), raw(30, 40, Some(3.0))]);
        // Overlaps merge even with gap 0; touching islands too.
        let isl = [
            raw(0, 10, None),
            raw(5, 12, None),
            raw(12, 14, None),
            raw(15, 16, None),
        ];
        let m = merge_islands(
            &isl,
            MergeParams {
                gap: 0,
                refilter: false,
            },
            None,
            None,
        );
        assert_eq!(m, vec![raw(0, 14, None), raw(15, 16, None)]);
    }

    #[test]
    fn merge_rescores_and_refilters() {
        //          0         1         2
        //          0123456789012345678901234
        let seq = b"CGCGCGAAAACGCGAAAAAAAACGCG";
        let isl = [raw(0, 6, None), raw(10, 14, None), raw(22, 26, None)];
        // Score = CpG count; passes if GC ≥ 50%.
        let eval: Evaluator = Box::new(|k: &Composition| Evaluation {
            score: Some(k.cpg as f64),
            p_value: None,
            passes: 2 * (k.c + k.g) >= k.length,
        });
        let p = MergeParams {
            gap: 10,
            refilter: false,
        };
        let m = merge_islands(&isl, p, Some(seq), Some(&eval));
        assert_eq!(m, vec![raw(0, 26, Some(7.0))]);
        // [0,14) has GC 10/14 → passes; adding [22,26) gives 14/26 → passes too.
        let p = MergeParams {
            gap: 10,
            refilter: true,
        };
        assert_eq!(
            merge_islands(&isl, p, Some(seq), Some(&eval)),
            vec![raw(0, 26, Some(7.0))]
        );
        // A stricter filter (GC ≥ 60%) keeps the last island apart.
        let strict: Evaluator = Box::new(|k: &Composition| Evaluation {
            score: Some(k.cpg as f64),
            p_value: None,
            passes: 5 * (k.c + k.g) >= 3 * k.length,
        });
        assert_eq!(
            merge_islands(&isl, p, Some(seq), Some(&strict)),
            vec![raw(0, 14, Some(5.0)), raw(22, 26, None)]
        );
    }

    fn islands() -> impl Strategy<Value = (Vec<Interval>, u64)> {
        proptest::collection::vec((0u64..30, 1u64..20), 0..10).prop_map(|v| {
            let mut out = Vec::new();
            let mut pos = 0;
            for (gap, len) in v {
                out.push((pos + gap, pos + gap + len));
                pos += gap + len;
            }
            (out, pos + 25)
        })
    }

    fn cover(v: impl IntoIterator<Item = Interval>, len: u64) -> Vec<bool> {
        let mut c = vec![false; len as usize];
        for (s, e) in v {
            for x in s..e {
                c[x as usize] = true;
            }
        }
        c
    }

    proptest! {
        #[test]
        fn flank_algebra((isl, len) in islands(), w1 in 0u64..15, w2 in 0u64..15) {
            let p = FlankParams { shore_width: w1, shelf_width: w2, shores: true, shelves: true, open_sea: true };
            let r = flanks(&isl, len, &p);
            let kind = |k| r.iter().filter(move |x| x.kind == k).map(|x| (x.start, x.end));
            let (sh, sf, os) = (
                kind(FeatureKind::Shore).collect::<Vec<_>>(),
                kind(FeatureKind::Shelf).collect::<Vec<_>>(),
                kind(FeatureKind::OpenSea).collect::<Vec<_>>(),
            );
            for v in [&sh, &sf, &os] {
                prop_assert!(is_merged(v));
                prop_assert!(v.iter().all(|&(_, e)| e <= len));
            }
            // The kinds partition the contig.
            let ci = cover(isl.iter().copied(), len);
            let (csh, csf, cos) = (cover(sh.clone(), len), cover(sf.clone(), len), cover(os.clone(), len));
            for x in 0..len as usize {
                prop_assert_eq!(u8::from(ci[x]) + u8::from(csh[x]) + u8::from(csf[x]) + u8::from(cos[x]), 1);
            }
            // Shores are exactly the bases within w1 of an island (bedtools
            // `slop | merge | subtract`); shelves within w1 + w2 but not w1.
            let dist = |x: u64| isl.iter().map(|&(s, e)| if x < s { s - x } else if x >= e { x + 1 - e } else { 0 }).min();
            for x in 0..len {
                let d = dist(x);
                prop_assert_eq!(csh[x as usize], d.is_some_and(|d| d >= 1 && d <= w1));
                prop_assert_eq!(csf[x as usize], d.is_some_and(|d| d > w1 && d <= w1 + w2));
            }
            // Every flank is next to (within reach of) each of its parents.
            for f in r.iter().filter(|x| x.kind != FeatureKind::OpenSea) {
                prop_assert!(!f.parents.is_empty());
                for &pi in &f.parents {
                    let (s, e) = isl[pi as usize];
                    prop_assert!(f.end + w1 + w2 >= s && f.start <= e + w1 + w2);
                }
            }
        }

        #[test]
        fn clusters_cover_members((isl, _) in islands(), gap in 0u64..20, k in 1u32..4) {
            let c = clusters(&isl, ClusterParams { gap, min_members: k });
            for r in &c {
                prop_assert!(r.members >= k);
                prop_assert_eq!(r.parents.len(), r.members as usize);
                prop_assert_eq!(r.start, isl[r.parents[0] as usize].0);
                prop_assert_eq!(r.end, isl[*r.parents.last().unwrap() as usize].1);
                for w in r.parents.windows(2) {
                    prop_assert_eq!(w[1], w[0] + 1);
                    prop_assert!(isl[w[1] as usize].0 - isl[w[0] as usize].1 <= gap);
                }
            }
            // With k = 1, clusters partition the islands.
            let all = clusters(&isl, ClusterParams { gap, min_members: 1 });
            prop_assert_eq!(all.iter().map(|r| r.members as usize).sum::<usize>(), isl.len());
        }

        #[test]
        fn merge_is_idempotent_and_covers((isl, len) in islands(), gap in 0u64..20) {
            let raws: Vec<RawIsland> = isl.iter().map(|&(s, e)| raw(s, e, None)).collect();
            let p = MergeParams { gap, refilter: false };
            let m = merge_islands(&raws, p, None, None);
            prop_assert_eq!(merge_islands(&m, p, None, None), m.clone());
            let iv: Vec<Interval> = m.iter().map(|r| (r.start, r.end)).collect();
            prop_assert!(iv.windows(2).all(|w| w[1].0 > w[0].1 + gap));
            // Merged islands cover every original island.
            let (cm, ci) = (cover(iv.iter().copied(), len), cover(isl.iter().copied(), len));
            prop_assert!((0..len as usize).all(|x| !ci[x] || cm[x]));
        }
    }
}
