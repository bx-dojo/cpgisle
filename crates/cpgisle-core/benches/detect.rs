//! Inner-loop benchmarks (`cargo bench -p cpgisle-core`): normalization and the
//! `ucsc` detector on a 10 Mb synthetic sequence with planted islands.

#![allow(missing_docs)] // criterion macros generate undocumented functions

use std::hint::black_box;

use cpgisle_core::detect::Detector;
use cpgisle_core::detect::ucsc::{UcscDetector, UcscParams};
use cpgisle_core::seq::{ContigView, MaskPolicy, normalize};
use criterion::{Criterion, Throughput, criterion_group, criterion_main};

const LEN: usize = 10_000_000;

/// Deterministic genome-like sequence: ~41% GC with CpG depletion, a 1 kb
/// CpG-rich island every 100 kb, lowercase runs and a few `N` blocks.
fn synthetic() -> Vec<u8> {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut seq = Vec::with_capacity(LEN);
    while seq.len() < LEN {
        let pos = seq.len();
        let in_island = pos % 100_000 < 1_000;
        let r = next() % 100;
        let base = if in_island {
            b"CGAT"[usize::from(r >= 35) + usize::from(r >= 70) + usize::from(r >= 85)]
        } else {
            b"ATCG"[usize::from(r >= 30) + usize::from(r >= 59) + usize::from(r >= 80)]
        };
        // CpG depletion outside islands: most C→G steps become C→A.
        let base = if !in_island && base == b'G' && seq.last() == Some(&b'C') && r % 5 != 0 {
            b'A'
        } else {
            base
        };
        let base = if pos % 50_000 > 45_000 {
            base.to_ascii_lowercase()
        } else {
            base
        };
        seq.push(if pos % 2_000_000 < 5_000 { b'N' } else { base });
    }
    seq
}

fn benches(c: &mut Criterion) {
    let raw = synthetic();
    let mut group = c.benchmark_group("10Mb");
    group.throughput(Throughput::Bytes(LEN as u64));
    group.sample_size(20);

    group.bench_function("normalize", |b| {
        b.iter_batched_ref(
            || raw.clone(),
            |seq| black_box(normalize(seq, MaskPolicy::SoftToN)),
            criterion::BatchSize::LargeInput,
        );
    });

    let mut seq = raw.clone();
    normalize(&mut seq, MaskPolicy::Ignore);
    let detector = UcscDetector::new(UcscParams::default()).expect("default parameters");
    let view = ContigView::whole("bench", &seq);
    let islands = detector.detect(&view).expect("detect").islands.len();
    assert!(islands >= 50, "expected planted islands, found {islands}");
    group.bench_function("ucsc_detect", |b| {
        b.iter(|| black_box(detector.detect(black_box(&view)).expect("detect")));
    });
    group.finish();
}

criterion_group!(detect, benches);
criterion_main!(detect);
