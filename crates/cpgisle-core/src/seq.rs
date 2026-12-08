//! Sequence model and normalization (DESIGN §4).
//!
//! Every detector sees sequences normalized to the alphabet `A C G T N`
//! (uppercase). Normalization is applied once, by the readers, via
//! [`normalize`].

/// How lowercase (soft-masked) bases are treated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MaskPolicy {
    /// Lowercase bases are treated like uppercase ones.
    #[default]
    Ignore,
    /// Lowercase bases become `N` (simulates hard-masking).
    SoftToN,
}

/// Normalized, read-only view of one contig (or a chunk of one).
#[derive(Debug, Clone, Copy)]
pub struct ContigView<'a> {
    /// Contig name.
    pub name: &'a str,
    /// Normalized bytes: `A C G T N` only.
    pub seq: &'a [u8],
    /// Position of `seq[0]` in the contig: 0 for whole contigs, chunk start for chunks.
    pub offset: u64,
    /// Full contig length (for clipping flanks).
    pub contig_len: u64,
}

impl<'a> ContigView<'a> {
    /// View of a whole contig.
    pub fn whole(name: &'a str, seq: &'a [u8]) -> Self {
        Self {
            name,
            seq,
            offset: 0,
            contig_len: seq.len() as u64,
        }
    }
}

/// Counts gathered while normalizing a sequence.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct NormalizeReport {
    /// Bytes other than `ACGTN` / `acgtn` (IUPAC codes, gaps, …) turned into `N`.
    pub other: u64,
    /// Lowercase `acgt` bases turned into `N` by [`MaskPolicy::SoftToN`].
    pub soft_masked: u64,
}

impl NormalizeReport {
    /// Add another report's counts to this one.
    pub fn merge(&mut self, other: &Self) {
        self.other += other.other;
        self.soft_masked += other.soft_masked;
    }
}

const fn build_table(soft_to_n: bool) -> [u8; 256] {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'A';
    t[b'C' as usize] = b'C';
    t[b'G' as usize] = b'G';
    t[b'T' as usize] = b'T';
    if !soft_to_n {
        t[b'a' as usize] = b'A';
        t[b'c' as usize] = b'C';
        t[b'g' as usize] = b'G';
        t[b't' as usize] = b'T';
    }
    t
}

const fn build_class() -> [u8; 256] {
    // 0 = ACGTN/n, 1 = lowercase acgt, 2 = other
    let mut t = [2u8; 256];
    let upper = b"ACGTNn";
    let mut i = 0;
    while i < upper.len() {
        t[upper[i] as usize] = 0;
        i += 1;
    }
    let lower = b"acgt";
    let mut i = 0;
    while i < lower.len() {
        t[lower[i] as usize] = 1;
        i += 1;
    }
    t
}

static TABLE_IGNORE: [u8; 256] = build_table(false);
static TABLE_SOFT: [u8; 256] = build_table(true);
static CLASS: [u8; 256] = build_class();

/// Normalize `seq` in place to `A C G T N` according to `policy`.
///
/// - `ACGT` stay; `acgt` are uppercased ([`MaskPolicy::Ignore`]) or become `N`
///   ([`MaskPolicy::SoftToN`]).
/// - Every other byte (IUPAC codes, `n`, `-`, …) becomes `N`.
pub fn normalize(seq: &mut [u8], policy: MaskPolicy) -> NormalizeReport {
    let table = match policy {
        MaskPolicy::Ignore => &TABLE_IGNORE,
        MaskPolicy::SoftToN => &TABLE_SOFT,
    };
    // Register counters (no store-to-load chain through a counts array).
    let (mut soft, mut other) = (0u64, 0u64);
    for b in seq.iter_mut() {
        let class = CLASS[*b as usize];
        soft += u64::from(class == 1);
        other += u64::from(class == 2);
        *b = table[*b as usize];
    }
    NormalizeReport {
        other,
        soft_masked: if policy == MaskPolicy::SoftToN {
            soft
        } else {
            0
        },
    }
}

/// [`normalize`] over pieces of `chunk_size` bases in parallel on the current
/// `rayon` pool (`0` = one piece); same bytes and report.
pub fn normalize_chunked(seq: &mut [u8], policy: MaskPolicy, chunk_size: u64) -> NormalizeReport {
    use rayon::prelude::*;
    let size = usize::try_from(chunk_size).unwrap_or(usize::MAX);
    if size == 0 || size >= seq.len() {
        return normalize(seq, policy);
    }
    seq.par_chunks_mut(size)
        .map(|piece| normalize(piece, policy))
        .reduce(NormalizeReport::default, |mut a, b| {
            a.merge(&b);
            a
        })
}

/// True if a CpG starts at `i` (`seq[i] == C && seq[i + 1] == G`).
#[inline]
pub fn is_cpg(seq: &[u8], i: usize) -> bool {
    seq[i] == b'C' && seq.get(i + 1) == Some(&b'G')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_ignore() {
        let mut s = b"ACGTacgtNnRYkm-.*".to_vec();
        let r = normalize(&mut s, MaskPolicy::Ignore);
        assert_eq!(&s, b"ACGTACGTNNNNNNNNN");
        assert_eq!(
            r,
            NormalizeReport {
                other: 7,
                soft_masked: 0
            }
        );
    }

    #[test]
    fn normalize_soft_to_n() {
        let mut s = b"ACgtNnr".to_vec();
        let r = normalize(&mut s, MaskPolicy::SoftToN);
        assert_eq!(&s, b"ACNNNNN");
        assert_eq!(
            r,
            NormalizeReport {
                other: 1,
                soft_masked: 2
            }
        );
    }

    #[test]
    fn normalize_is_idempotent_on_normalized_input() {
        let mut s = b"ACGTN".to_vec();
        for p in [MaskPolicy::Ignore, MaskPolicy::SoftToN] {
            assert_eq!(normalize(&mut s, p), NormalizeReport::default());
            assert_eq!(&s, b"ACGTN");
        }
    }

    #[test]
    fn cpg_detection() {
        let s = b"CGACGNCG";
        let hits: Vec<usize> = (0..s.len()).filter(|&i| is_cpg(s, i)).collect();
        assert_eq!(hits, vec![0, 3, 6]);
        assert!(!is_cpg(b"C", 0));
    }

    #[test]
    fn chunked_normalization_is_identical() {
        let raw: Vec<u8> = b"ACGTacgtNnRYkm-.xACGTacgt".repeat(7);
        for policy in [MaskPolicy::Ignore, MaskPolicy::SoftToN] {
            let mut whole = raw.clone();
            let want = normalize(&mut whole, policy);
            for chunk in [1, 2, 3, 5, 16, 1000] {
                let mut s = raw.clone();
                assert_eq!(normalize_chunked(&mut s, policy, chunk), want);
                assert_eq!(s, whole);
            }
        }
    }
}
