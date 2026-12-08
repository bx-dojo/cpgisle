//! Intra-contig chunking (DESIGN §8.4, M6).
//!
//! A contig stays whole in memory; only the *work* on it is split into pieces
//! of `--chunk-size` positions that run in parallel on the current `rayon`
//! pool. Each detector then reconciles its pieces exactly (no context
//! windows, no heuristics), so the result is identical to an unsplit run for
//! every chunk size (invariant 6). The reconciliation rules are in
//! DESIGN §8.4 and in each detector's `detect_chunked`.

use std::ops::Range;

use rayon::prelude::*;

/// `[0, len)` split into consecutive pieces of `size` positions (the last
/// one may be shorter). `size` 0 or `size ≥ len` gives one piece, so
/// `len == 0` gives `[0..0]`.
pub fn pieces(len: usize, size: u64) -> Vec<Range<usize>> {
    let size = usize::try_from(size).unwrap_or(usize::MAX);
    if size == 0 || size >= len {
        return std::iter::once(0..len).collect();
    }
    (0..len.div_ceil(size))
        .map(|k| k * size..((k + 1) * size).min(len))
        .collect()
}

/// `f` applied to every piece, in parallel, results in piece order.
pub fn map_pieces<T, F>(pieces: &[Range<usize>], f: F) -> Vec<T>
where
    T: Send,
    F: Fn(Range<usize>) -> T + Sync + Send,
{
    if let [only] = pieces {
        return vec![f(only.clone())];
    }
    pieces.par_iter().map(|r| f(r.clone())).collect()
}

/// Test sequences for chunked-vs-whole equality: random blocks of CpG-rich,
/// CpG-poor and `N` sequence, so features cross every chunk boundary and
/// some are longer than a chunk.
#[cfg(test)]
pub(crate) fn mosaic() -> impl proptest::strategy::Strategy<Value = Vec<u8>> {
    use proptest::prelude::*;
    // Weights of C, G, A, T, N.
    let base = |w: [u32; 5]| {
        prop_oneof![
            w[0] => Just(b'C'), w[1] => Just(b'G'), w[2] => Just(b'A'), w[3] => Just(b'T'),
            w[4] => Just(b'N'),
        ]
    };
    let block = prop_oneof![
        3 => proptest::collection::vec(base([4, 4, 1, 1, 0]), 1..120),
        3 => proptest::collection::vec(base([1, 1, 4, 4, 0]), 1..120),
        1 => proptest::collection::vec(base([0, 0, 0, 0, 1]), 1..30),
        1 => proptest::collection::vec(base([1, 1, 1, 1, 1]), 1..60),
    ];
    proptest::collection::vec(block, 0..8).prop_map(|b| b.concat())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pieces_cover_the_range() {
        assert_eq!(pieces(10, 0), vec![0..10]);
        assert_eq!(pieces(10, 10), vec![0..10]);
        assert_eq!(pieces(10, 4), vec![0..4, 4..8, 8..10]);
        assert_eq!(pieces(8, 4), vec![0..4, 4..8]);
        assert_eq!(pieces(0, 4), vec![0..0]);
        assert_eq!(pieces(3, 1), vec![0..1, 1..2, 2..3]);
    }

    #[test]
    fn map_keeps_piece_order() {
        let p = pieces(1000, 7);
        assert_eq!(
            map_pieces(&p, |r| r.start),
            p.iter().map(|r| r.start).collect::<Vec<_>>()
        );
    }
}
