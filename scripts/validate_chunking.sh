#!/usr/bin/env bash
# M6 acceptance: output is byte-identical for every --chunk-size (and equal
# to --chunk-size 0) on hg38, for every detector, input format, `profile`
# and `stats`; parallel bgzip output equals single-threaded bgzip output;
# wall time with and without chunking at 1-16 threads.
#
# Prerequisites: scripts/fetch_validation_data.sh and
# scripts/validate_formats.sh (builds hg38.fa.fai, the bgzip and 2bit copies
# in validation/formats). bgzip is looked up on PATH, then in ORACLE_BIN.
# Usage: [THREADS=16] scripts/validate_chunking.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$ROOT/validation/formats"
THREADS="${THREADS:-16}"
ORACLE_BIN="${ORACLE_BIN:-$HOME/programs/miniforge3/envs/cpgisle-oracles/bin}"
BGZIP="$(command -v bgzip || echo "$ORACLE_BIN/bgzip")"
CHUNKS=(0 10000000 1000003 100003)

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
cd "$WORK"
for f in hg38.fa.fai hg38.bgz.fa.gz hg38.2bit; do
    [ -s "$f" ] || { echo "missing $WORK/$f: run scripts/validate_formats.sh first" >&2; exit 2; }
done
mkdir -p chunking
secs() { /usr/bin/time -f "%e %M" -o time.txt "$@" && read -r t m < time.txt && echo "$t s, $((m / 1024)) MB"; }
md5() { md5sum < "$1" | cut -c1-12; }
status=0

echo "# Chunk sizes: ${CHUNKS[*]} (-t $THREADS, hg38.fa + .fai)"
echo
echo "| run | output md5 | identical for all chunk sizes |"
echo "|---|---|---|"
ANN=(--shores --shelves --open-sea --cluster-gap 1000 -f tsv --no-header)
check() { # label, args...
    local label="$1"; shift
    local ref="" same=yes
    for c in "${CHUNKS[@]}"; do
        "$BIN" "$@" -q -t "$THREADS" --chunk-size "$c" -o "chunking/$label.$c" hg38.fa
        if [ -z "$ref" ]; then ref="chunking/$label.$c"; else cmp -s "$ref" "chunking/$label.$c" || same=NO; fi
    done
    [ $same = yes ] || status=1
    echo "| $label | $(md5 "$ref") | $same |"
}
check ucsc-soft detect ucsc --mask soft "${ANN[@]}"
check ucsc-unmasked detect ucsc "${ANN[@]}"
check ucsc-reset detect ucsc --mask soft --segment-mode reset "${ANN[@]}"
check ggf detect ggf --mask soft "${ANN[@]}"
check ggf-reevaluate detect ggf --mask soft --reevaluate "${ANN[@]}"
check takai-jones detect takai-jones --mask soft "${ANN[@]}"
check cpgcluster detect cpgcluster --mask soft "${ANN[@]}"
check cpgcluster-genome detect cpgcluster --mask soft --stats-scope genome "${ANN[@]}"
check merge-refilter detect ucsc --mask soft --merge-gap 500 --merge-refilter "${ANN[@]}"
check profile profile --no-header
echo

echo "# Other inputs (default chunk size) vs hg38.fa with --chunk-size 0"
for input in hg38.bgz.fa.gz hg38.2bit; do
    "$BIN" detect ucsc --mask soft "${ANN[@]}" -q -t "$THREADS" -o "chunking/in.$input.tsv" "$input"
    cmp -s "chunking/in.$input.tsv" chunking/ucsc-soft.0 && echo "$input: identical" || { echo "$input: MISMATCH"; status=1; }
done
"$BIN" stats -q -t 1 --no-header -o chunking/stats.1 hg38.fa
"$BIN" stats -q -t "$THREADS" --no-header -o chunking/stats.n hg38.fa
cmp -s chunking/stats.1 chunking/stats.n && echo "stats -t 1 vs -t $THREADS: identical" || { echo "stats: MISMATCH"; status=1; }
echo

echo "# Parallel bgzip output"
"$BIN" profile -q -t 1 --contigs chr21,chr22 -o chunking/p.1.tsv.gz hg38.fa
"$BIN" profile -q -t "$THREADS" --contigs chr21,chr22 -o chunking/p.n.tsv.gz hg38.fa
cmp -s chunking/p.1.tsv.gz chunking/p.n.tsv.gz && echo "profile .gz -t 1 vs -t $THREADS: identical bytes" || { echo "bgzip: MISMATCH"; status=1; }
"$BGZIP" -t chunking/p.n.tsv.gz && echo "bgzip -t: ok"
echo

echo "# Wall time, detect ucsc --mask soft (hg38.fa + .fai)"
echo
echo "| threads | --chunk-size 0 | default (10 Mb) |"
echo "|---:|---|---|"
for t in 1 2 4 8 16; do
    a=$(secs "$BIN" detect ucsc --mask soft -q -t "$t" --chunk-size 0 -o chunking/s0.bed hg38.fa)
    b=$(secs "$BIN" detect ucsc --mask soft -q -t "$t" -o chunking/sd.bed hg38.fa)
    cmp -s chunking/s0.bed chunking/sd.bed || { echo "MISMATCH at -t $t"; status=1; }
    echo "| $t | $a | $b |"
done
echo
echo "# Other detectors, -t $THREADS"
echo
echo "| detector | --chunk-size 0 | default |"
echo "|---|---|---|"
for alg in ggf takai-jones cpgcluster; do
    echo "| $alg | $(secs "$BIN" detect $alg --mask soft -q -t "$THREADS" --chunk-size 0 -o /dev/null hg38.fa) | $(secs "$BIN" detect $alg --mask soft -q -t "$THREADS" -o /dev/null hg38.fa) |"
done
echo
echo "# profile, whole hg38, 200/200, -t 8"
echo "TSV, all metrics: $(secs "$BIN" profile -q -t 8 -o chunking/prof.tsv hg38.fa)"
echo "TSV, all metrics, .gz: $(secs "$BIN" profile -q -t 8 -o chunking/prof.tsv.gz hg38.fa)"
echo "bedGraph, gc: $(secs "$BIN" profile -q -t 8 -f bedgraph --metric gc -o chunking/prof.bedgraph hg38.fa)"
rm -f chunking/prof.*
exit $status
