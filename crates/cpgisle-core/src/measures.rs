//! Island quality measures (ALGORITHMS §8, DESIGN §7.5 and §8.6): the median
//! genome-wide copy number of an island's k-mers, and its CpG density against
//! its flanks. They describe the reported islands and never change which
//! islands are reported.
//!
//! The k-mer measure applies the idea of `WindowMasker` (Morgulis et al. 2006,
//! Bioinformatics 22:134–141) and Red (Girgis 2015, BMC Bioinformatics
//! 16:227), repeats found from the genome's own k-mer counts, to one island at
//! a time. Only the k-mers of the islands are counted:
//!
//! 1. [`IslandBases`] keeps the bases of a contig's islands,
//! 2. [`KmerTable::new`] collects their distinct canonical k-mers,
//! 3. [`KmerTable::count`] counts them in every contig of the input,
//! 4. [`KmerTable::fill`] sets the medians.

use std::sync::atomic::{AtomicU32, Ordering};

use rayon::prelude::*;

use crate::chunk::{map_pieces, pieces};
use crate::error::CoreError;
use crate::region::{Feature, FeatureKind, to_usize};
use crate::stats::Composition;

/// Which measures are requested (`--measures`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct MeasureSet {
    /// `kmer`: [`IslandMeasures::kmer_copies`].
    pub kmer_copies: bool,
    /// `flank`: [`IslandMeasures::flank_contrast`].
    pub flank_contrast: bool,
}

impl MeasureSet {
    /// True if any measure is requested.
    pub fn any(self) -> bool {
        self.kmer_copies || self.flank_contrast
    }
}

/// Quality measures of an island; `None` where not requested or undefined.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct IslandMeasures {
    /// Median, over the island's k-mers, of the k-mer's number of occurrences
    /// in the whole input (both strands).
    pub kmer_copies: Option<f64>,
    /// log2 of the island's CpG density over that of its flanks.
    pub flank_contrast: Option<f64>,
}

/// Flank length on each side (bp).
const FLANK: u64 = 2000;

/// Fewest A, C, G, T bases in both flanks together.
const MIN_FLANK_BASES: u64 = 500;

/// Flank CpG contrast of `seq[start..end]` in the normalized contig `seq`:
/// `log2((CpG_i / N_i) / ((CpG_f + 0.5) / N_f))` with `N` the A, C, G, T
/// bases, `i` the island and `f` the 2,000 bp on both sides, pooled and
/// clipped at the contig ends. `None` if the flanks have fewer than 500 bases
/// or the island has no CpG.
///
/// # Panics
/// If `start > end` or `end > seq.len()`.
#[allow(clippy::cast_precision_loss)] // counts are far below 2^52
pub fn flank_contrast(seq: &[u8], start: u64, end: u64) -> Option<f64> {
    let len = seq.len() as u64;
    let count = |a: u64, b: u64| Composition::count(&seq[to_usize(a)..to_usize(b)]);
    let island = count(start, end);
    let mut flanks = count(start.saturating_sub(FLANK), start);
    flanks.merge(&count(end, end.saturating_add(FLANK).min(len)));
    let flank_bases = flanks.length - flanks.n;
    if flank_bases < MIN_FLANK_BASES || island.cpg == 0 {
        return None;
    }
    let inside = island.cpg as f64 / (island.length - island.n) as f64;
    let outside = (flanks.cpg as f64 + 0.5) / flank_bases as f64;
    Some((inside / outside).log2())
}

/// The k-mer length for `len` counted bases: the smallest `k ≥ 1` with
/// `4^k ≥ len` (at most 32).
pub fn kmer_size(len: u64) -> u32 {
    (1..32)
        .find(|&k| 1u128 << (2 * k) >= u128::from(len))
        .unwrap_or(32)
}

/// K-mers looked up together ([`KmerTable::count`]).
const BLOCK: usize = 256;

/// 2-bit base codes, in either case; 4 = not a base.
static BASE: [u8; 256] = {
    let mut t = [4u8; 256];
    let (upper, lower) = (b"ACGT", b"acgt");
    let mut code = 0u8;
    while code < 4 {
        t[upper[code as usize] as usize] = code;
        t[lower[code as usize] as usize] = code;
        code += 1;
    }
    t
};

/// Call `f` with the canonical code of every k-mer of `seq` without a base
/// other than A, C, G, T (in either case), in order. The code is the smaller
/// of the k-mer's and its reverse complement's.
#[inline]
fn for_each_kmer(seq: &[u8], k: u32, mut f: impl FnMut(u64)) {
    let mask = u64::MAX >> (64 - 2 * k);
    let top = 2 * (k - 1);
    let (mut forward, mut reverse, mut run) = (0u64, 0u64, 0u32);
    for &b in seq {
        let code = u64::from(BASE[usize::from(b)]);
        if code > 3 {
            run = 0;
            continue;
        }
        forward = ((forward << 2) | code) & mask;
        reverse = (reverse >> 2) | ((3 - code) << top);
        run += 1;
        if run >= k {
            run = k;
            f(forward.min(reverse));
        }
    }
}

/// Spread k-mer codes evenly over 64 bits. Bijective (xor-shifts and odd
/// multipliers), so distinct k-mers stay distinct.
#[inline]
fn mix(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// The bases of one contig's islands, kept until the k-mers are counted.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct IslandBases {
    bases: Vec<u8>,
    /// End of each island in `bases`.
    ends: Vec<usize>,
}

impl IslandBases {
    /// Copy the bases of every island in `features` from the contig `seq`
    /// (in either case: k-mers ignore soft-masking).
    ///
    /// # Panics
    /// If an island ends after `seq`.
    pub fn new(seq: &[u8], features: &[Feature]) -> Self {
        let mut out = Self::default();
        for f in features.iter().filter(|f| f.kind == FeatureKind::Island) {
            out.bases
                .extend_from_slice(&seq[to_usize(f.start)..to_usize(f.end)]);
            out.ends.push(out.bases.len());
        }
        out
    }

    /// The islands' bases, in feature order.
    fn islands(&self) -> impl Iterator<Item = &[u8]> {
        let starts = std::iter::once(0).chain(self.ends.iter().copied());
        starts.zip(&self.ends).map(|(a, &b)| &self.bases[a..b])
    }
}

/// Occurrences of the islands' distinct canonical k-mers.
///
/// `keys` holds their mixed codes in ascending order; `index[b]` is the first
/// key whose top bits are at least `b`, so a lookup reads one short bucket.
/// Most k-mers of a genome are not in the table; `filter` (one bit per value
/// of a few more top bits, at most 1 in 8 set) rejects most of those with a
/// single memory access.
#[derive(Debug)]
pub struct KmerTable {
    k: u32,
    keys: Vec<u64>,
    /// One counter per key. 32 bits: a k-mer would have to occur more than
    /// 4 × 10⁹ times to overflow it.
    counts: Vec<AtomicU32>,
    index: Vec<u32>,
    shift: u32,
    filter: Vec<u64>,
    filter_shift: u32,
}

impl KmerTable {
    /// The distinct canonical `k`-mers of `islands`, with counts of zero.
    /// Runs in parallel on the current `rayon` pool.
    ///
    /// # Errors
    /// If `k` is not in 1–32, or the islands have more than 2³² distinct
    /// k-mers.
    pub fn new(k: u32, islands: &[&IslandBases]) -> Result<Self, CoreError> {
        if !(1..=32).contains(&k) {
            return Err(CoreError::InvalidParameter(format!(
                "k-mer length must be 1–32, got {k}"
            )));
        }
        let parts: Vec<Vec<u64>> = islands
            .par_iter()
            .map(|c| {
                let mut keys = Vec::new();
                for bases in c.islands() {
                    for_each_kmer(bases, k, |code| keys.push(mix(code)));
                }
                keys.par_sort_unstable();
                keys.dedup();
                keys
            })
            .collect();
        let mut keys = Vec::with_capacity(parts.iter().map(Vec::len).sum());
        for part in parts {
            keys.extend(part);
        }
        keys.par_sort_unstable();
        keys.dedup();
        keys.shrink_to_fit();

        // Between one and two keys per bucket on average.
        let bits = keys.len().max(2).ilog2();
        let shift = 64 - bits;
        let mut index = Vec::with_capacity((1usize << bits) + 1);
        index.push(0);
        let mut i = 0usize;
        for bucket in 0..1u64 << bits {
            while i < keys.len() && keys[i] >> shift == bucket {
                i += 1;
            }
            index.push(u32::try_from(i).map_err(|_| {
                CoreError::InvalidParameter("too many distinct island k-mers (over 2^32)".into())
            })?);
        }
        // 8 to 16 filter bits per key.
        let filter_shift = shift - 4;
        let mut filter = vec![0u64; 1usize << (bits + 4).saturating_sub(6)];
        for key in &keys {
            let bit = key >> filter_shift;
            filter[to_usize(bit >> 6)] |= 1 << (bit & 63);
        }
        let counts = std::iter::repeat_with(AtomicU32::default)
            .take(keys.len())
            .collect();
        Ok(Self {
            k,
            keys,
            counts,
            index,
            shift,
            filter,
            filter_shift,
        })
    }

    /// The k-mer length.
    pub fn k(&self) -> u32 {
        self.k
    }

    /// Number of distinct k-mers in the table.
    pub fn len(&self) -> usize {
        self.keys.len()
    }

    /// True if no island has a valid k-mer.
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    /// False if the k-mer is certainly not in the table.
    #[inline]
    fn may_contain(&self, key: u64) -> bool {
        let bit = key >> self.filter_shift;
        self.filter[to_usize(bit >> 6)] >> (bit & 63) & 1 == 1
    }

    /// The counter of a mixed code, if the k-mer is in the table.
    #[inline]
    fn counter(&self, key: u64) -> Option<&AtomicU32> {
        let bucket = to_usize(key >> self.shift);
        let (a, b) = (self.index[bucket] as usize, self.index[bucket + 1] as usize);
        let i = self.keys[a..b].iter().position(|&x| x == key)?;
        self.counts.get(a + i)
    }

    /// Count a block of mixed codes: first the filter for all of them, then
    /// the table for those left. The memory accesses of a loop without
    /// unpredictable branches overlap, which makes this much faster than
    /// one k-mer at a time.
    fn count_block(&self, block: &[u64]) {
        let mut left = [0u64; BLOCK];
        let mut n = 0;
        for &key in block {
            left[n] = key;
            n += usize::from(self.may_contain(key));
        }
        for &key in &left[..n] {
            if let Some(c) = self.counter(key) {
                c.fetch_add(1, Ordering::Relaxed);
            }
        }
    }

    /// Count the k-mers of one contig, in pieces of `chunk_size` positions in
    /// parallel on the current `rayon` pool (`0` = one piece). Contigs may be
    /// counted concurrently: additions commute, so the counts depend neither
    /// on the order nor on the pieces. Returns the number of valid k-mers of
    /// the contig, in the table or not.
    pub fn count(&self, seq: &[u8], chunk_size: u64) -> u64 {
        let overlap = self.k as usize - 1;
        let starts = seq.len().saturating_sub(overlap);
        map_pieces(&pieces(starts, chunk_size), |r| {
            let mut valid = 0u64;
            let (mut block, mut n) = ([0u64; BLOCK], 0);
            let end = (r.end + overlap).min(seq.len());
            for_each_kmer(&seq[r.start..end], self.k, |code| {
                block[n] = mix(code);
                n += 1;
                if n == BLOCK {
                    self.count_block(&block);
                    valid += BLOCK as u64;
                    n = 0;
                }
            });
            self.count_block(&block[..n]);
            valid += n as u64;
            valid
        })
        .into_iter()
        .sum()
    }

    /// Median count over the k-mers of an island (every position counts; the
    /// mean of the two middle values for an even number); `None` without a
    /// valid k-mer.
    fn median(&self, island: &[u8]) -> Option<f64> {
        let mut counts = Vec::with_capacity(island.len());
        for_each_kmer(island, self.k, |code| {
            counts.push(
                self.counter(mix(code))
                    .map_or(0, |c| c.load(Ordering::Relaxed)),
            );
        });
        if counts.is_empty() {
            return None;
        }
        let mid = counts.len() / 2;
        let even = counts.len() % 2 == 0;
        let (below, &mut upper, _) = counts.select_nth_unstable(mid);
        let lower = match below.iter().max() {
            Some(&x) if even => x,
            _ => upper,
        };
        Some(f64::midpoint(f64::from(lower), f64::from(upper)))
    }

    /// Set [`IslandMeasures::kmer_copies`] of the islands in `features`;
    /// `bases` must come from the same features.
    pub fn fill(&self, features: &mut [Feature], bases: &IslandBases) {
        let islands = features
            .iter_mut()
            .filter(|f| f.kind == FeatureKind::Island);
        for (f, island) in islands.zip(bases.islands()) {
            f.measures.kmer_copies = self.median(island);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use proptest::prelude::*;
    use smallvec::SmallVec;

    use super::*;
    use crate::chunk::mosaic;

    fn island(start: u64, end: u64) -> Feature {
        Feature {
            contig_idx: 0,
            start,
            end,
            kind: FeatureKind::Island,
            side: None,
            parents: SmallVec::new(),
            members: 0,
            stats: None,
            score: None,
            p_value: None,
            measures: IslandMeasures::default(),
            algorithm: "test",
        }
    }

    /// `kmer_copies` of `spans` (contig, start, end) with all `contigs`
    /// counted.
    fn copies(
        contigs: &[&[u8]],
        k: u32,
        spans: &[(usize, u64, u64)],
        chunk: u64,
    ) -> Vec<Option<f64>> {
        let mut features: Vec<Vec<Feature>> = vec![Vec::new(); contigs.len()];
        for &(c, s, e) in spans {
            features[c].push(island(s, e));
        }
        let bases: Vec<IslandBases> = contigs
            .iter()
            .zip(&features)
            .map(|(seq, f)| IslandBases::new(seq, f))
            .collect();
        let table = KmerTable::new(k, &bases.iter().collect::<Vec<_>>()).unwrap();
        for seq in contigs {
            table.count(seq, chunk);
        }
        for (f, b) in features.iter_mut().zip(&bases) {
            table.fill(f, b);
        }
        features
            .iter()
            .flatten()
            .map(|f| f.measures.kmer_copies)
            .collect()
    }

    #[test]
    fn smallest_k_covering_the_input() {
        assert_eq!(kmer_size(0), 1);
        assert_eq!(kmer_size(4), 1);
        assert_eq!(kmer_size(5), 2);
        assert_eq!(kmer_size(16), 2);
        assert_eq!(kmer_size(17), 3);
        // 4^15 = 1 073 741 824.
        assert_eq!(kmer_size(1 << 30), 15);
        assert_eq!(kmer_size((1 << 30) + 1), 16);
        assert_eq!(kmer_size(3_209_286_105), 16); // hg38
        assert_eq!(kmer_size(u64::MAX), 32);
    }

    #[test]
    fn copies_by_hand() {
        // 3-mers of AACGTT: AAC, ACG, CGT, GTT. Canonical: AAC (= GTT) twice,
        // ACG (= CGT) twice.
        assert_eq!(copies(&[b"AACGTT"], 3, &[(0, 0, 6)], 0), [Some(2.0)]);
        // [0, 4) has AAC (2) and ACG (2); a second contig adds two AAC / GTT.
        let contigs: [&[u8]; 2] = [b"AACGTT", b"GTTNAAC"];
        // AAC 4, ACG 2: the mean of the two middle values.
        assert_eq!(copies(&contigs, 3, &[(0, 0, 4)], 0), [Some(3.0)]);
        // Every position counts: AAC, ACG, CGT, GTT = 4, 2, 2, 4.
        assert_eq!(copies(&contigs, 3, &[(0, 0, 6)], 0), [Some(3.0)]);
        // CGT, GTT, i.e. 2 and 4; and the N k-mers of the second contig.
        assert_eq!(
            copies(&contigs, 3, &[(0, 2, 6), (1, 0, 7), (1, 1, 6)], 0),
            [Some(3.0), Some(4.0), None]
        );
        // Shorter than k: no value.
        assert_eq!(copies(&contigs, 3, &[(0, 0, 2)], 0), [None]);
        // A palindromic k-mer counts once per position.
        assert_eq!(copies(&[b"ACGTNACGT"], 4, &[(0, 0, 4)], 0), [Some(2.0)]);
        // Half values.
        let contigs: [&[u8]; 2] = [b"AACG", b"AAC"];
        assert_eq!(copies(&contigs, 3, &[(0, 0, 4)], 0), [Some(1.5)]);
    }

    #[test]
    fn case_is_ignored() {
        let contigs: [&[u8]; 2] = [b"aacgTT", b"gttNaac"];
        assert_eq!(copies(&contigs, 3, &[(0, 0, 4)], 0), [Some(3.0)]);
    }

    #[test]
    fn largest_k_uses_all_64_bits() {
        let seq = b"ACGTTGCAACGTACGGTCATTGCAACGTTAGG"; // 32 bases
        assert_eq!(copies(&[seq, seq], 32, &[(0, 0, 32)], 0), [Some(2.0)]);
        assert!(KmerTable::new(33, &[]).is_err());
        assert!(KmerTable::new(0, &[]).is_err());
        let empty = KmerTable::new(16, &[]).unwrap();
        assert!(empty.is_empty());
        assert_eq!(empty.count(seq, 0), 17);
    }

    #[test]
    fn contrast_by_hand() {
        // Island [600, 700): 50 CpGs on 100 bases. Flanks: 600 A on the left,
        // clipped at the start; 400 A on the right, clipped at the end.
        let mut seq = vec![b'A'; 600];
        seq.extend(b"CG".repeat(50));
        seq.extend(vec![b'A'; 400]);
        let got = flank_contrast(&seq, 600, 700).unwrap();
        // (50/100) / (0.5/1000) = 1000.
        assert!((got - 1000f64.log2()).abs() < 1e-12, "{got}");
        // N is left out of the bases, in the island and in the flanks.
        seq[..200].fill(b'N');
        seq[600..620].fill(b'N');
        let got = flank_contrast(&seq, 600, 700).unwrap();
        // (40/80) / (0.5/800) = 800.
        assert!((got - 800f64.log2()).abs() < 1e-12, "{got}");
        // 500 flank bases are enough, 499 are not.
        seq[..500].fill(b'N');
        assert!(flank_contrast(&seq, 600, 700).is_some());
        seq[500] = b'N';
        assert_eq!(flank_contrast(&seq, 600, 700), None);
        // An island without a CpG has no value.
        assert_eq!(flank_contrast(&[b'A'; 2000], 700, 900), None);
    }

    #[test]
    fn contrast_flanks_reach_2000_bp_and_skip_boundary_cpgs() {
        // The CpGs at 0 and 4099 are outside the flanks [2, 2002) and
        // [2100, 4100); the one across the island's start, C at 2001 and G at
        // 2002, belongs to neither.
        let mut seq = vec![b'A'; 4200];
        seq[0..2].copy_from_slice(b"CG");
        seq[4099..4101].copy_from_slice(b"CG");
        seq[2001..2003].copy_from_slice(b"CG");
        seq[2050..2052].copy_from_slice(b"CG");
        seq[3000..3002].copy_from_slice(b"CG");
        let got = flank_contrast(&seq, 2002, 2100).unwrap();
        let want = ((1.0 / 98.0) / (1.5 / 4000.0f64)).log2();
        assert!((got - want).abs() < 1e-12, "{got} {want}");
    }

    /// Reverse complement of an upper-case k-mer.
    fn reverse_complement(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// The canonical k-mers of `s` as strings, straight from the definition.
    fn naive_kmers(s: &[u8], k: usize) -> Vec<Vec<u8>> {
        s.windows(k)
            .filter(|w| !w.contains(&b'N'))
            .map(|w| w.to_vec().min(reverse_complement(w)))
            .collect()
    }

    proptest! {
        #[test]
        fn copies_match_brute_force(
            a in mosaic(), b in mosaic(),
            spans in proptest::collection::vec((0usize..2, 0u64..900, 1u64..200), 0..6),
            k in 1u32..9, chunk in 0u64..40,
        ) {
            let contigs: [&[u8]; 2] = [&a, &b];
            let mut counts: HashMap<Vec<u8>, u32> = HashMap::new();
            for seq in contigs {
                for w in naive_kmers(seq, k as usize) {
                    *counts.entry(w).or_default() += 1;
                }
            }
            let mut spans: Vec<(usize, u64, u64)> = spans
                .into_iter()
                .map(|(c, s, l)| {
                    let n = contigs[c].len() as u64;
                    (c, s.min(n), (s + l).min(n))
                })
                .collect();
            spans.sort_unstable();
            let want: Vec<Option<f64>> = spans
                .iter()
                .map(|&(c, s, e)| {
                    let mut v: Vec<f64> =
                        naive_kmers(&contigs[c][to_usize(s)..to_usize(e)], k as usize)
                            .iter()
                            .map(|w| f64::from(counts[w]))
                            .collect();
                    v.sort_by(f64::total_cmp);
                    let n = v.len();
                    (n > 0).then(|| f64::midpoint(v[(n - 1) / 2], v[n / 2]))
                })
                .collect();
            prop_assert_eq!(copies(&contigs, k, &spans, chunk), want);
        }

        #[test]
        fn count_returns_the_valid_kmers(seq in mosaic(), k in 1u32..9, chunk in 0u64..40) {
            let table = KmerTable::new(k, &[]).unwrap();
            prop_assert_eq!(table.count(&seq, chunk), naive_kmers(&seq, k as usize).len() as u64);
        }

        #[test]
        #[allow(clippy::naive_bytecount, clippy::cast_precision_loss)] // simple reference
        fn contrast_matches_brute_force(
            blocks in proptest::collection::vec((0usize..4, 1usize..900), 1..12),
            a in 0usize..5000, l in 1usize..600,
        ) {
            let units: [&[u8]; 4] = [b"CG", b"ACGTT", b"N", b"AT"];
            let seq: Vec<u8> = blocks
                .iter()
                .flat_map(|&(u, n)| units[u].iter().copied().cycle().take(n))
                .collect();
            let (s, e) = (a.min(seq.len()), (a + l).min(seq.len()));
            let (lo, hi) = (s.saturating_sub(2000), (e + 2000).min(seq.len()));
            let bases = |x: usize, y: usize| (x..y).filter(|&i| seq[i] != b'N').count();
            let cpgs = |x: usize, y: usize| {
                (x..y).filter(|&i| i + 1 < y && seq[i] == b'C' && seq[i + 1] == b'G').count()
            };
            let (ni, ci) = (bases(s, e), cpgs(s, e));
            let (nf, cf) = (bases(lo, s) + bases(e, hi), cpgs(lo, s) + cpgs(e, hi));
            let want = (nf >= 500 && ci > 0)
                .then(|| ((ci as f64 / ni as f64) / ((cf as f64 + 0.5) / nf as f64)).log2());
            prop_assert_eq!(flank_contrast(&seq, s as u64, e as u64), want);
        }
    }
}
