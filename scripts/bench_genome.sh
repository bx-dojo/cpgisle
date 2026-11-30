#!/usr/bin/env bash
# Whole-genome benchmark (M2): `cpgisle detect ucsc` on hg38 at several thread
# counts, plain and gzip-compressed FASTA. Wall time via hyperfine, peak RSS
# via /usr/bin/time, and a byte-identity check of the output across thread
# counts.
#
# Prerequisites: scripts/fetch_validation_data.sh genome; hyperfine
# (`cargo install hyperfine`); GNU time at /usr/bin/time.
# Usage: scripts/bench_genome.sh [THREADS...]   (default: 1 2 4 8 16)
# Results: validation/bench/*.md (copy the tables into docs/BENCHMARKS.md).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
OUT="$ROOT/validation/bench"
mkdir -p "$OUT"
threads=("$@")
[ ${#threads[@]} -eq 0 ] && threads=(1 2 4 8 16)
list=$(IFS=,; echo "${threads[*]}")

[ -s "$DATA/hg38.fa.gz" ] || { echo "missing $DATA/hg38.fa.gz — run scripts/fetch_validation_data.sh genome" >&2; exit 1; }
if [ ! -s "$DATA/hg38.fa" ]; then
    echo "decompressing hg38.fa.gz → hg38.fa" >&2
    gzip -dc "$DATA/hg38.fa.gz" > "$DATA/hg38.fa.tmp" && mv "$DATA/hg38.fa.tmp" "$DATA/hg38.fa"
fi

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"

echo "# cpgisle $("$BIN" --version | cut -d' ' -f2) — $(nproc) logical cores, $(uname -sr)"
for input in hg38.fa hg38.fa.gz; do
    hyperfine --warmup 1 --runs 3 --parameter-list t "$list" \
        --command-name "$input -t {t}" \
        --export-markdown "$OUT/time_$input.md" \
        "$BIN detect ucsc -q -t {t} $DATA/$input -o /dev/null"
    echo "| threads | peak RSS (MB) |" > "$OUT/rss_$input.md"
    echo "|---|---|" >> "$OUT/rss_$input.md"
    for t in "${threads[@]}"; do
        kb=$( { /usr/bin/time -f "%M" "$BIN" detect ucsc -q -t "$t" "$DATA/$input" -o /dev/null; } 2>&1 | tail -1)
        echo "| $t | $((kb / 1024)) |" >> "$OUT/rss_$input.md"
    done
done

# Determinism on real data: every thread count gives the same bytes.
ref="$OUT/out_t${threads[0]}.tsv"
"$BIN" detect ucsc -q -f tsv -t "${threads[0]}" "$DATA/hg38.fa" -o "$ref"
for t in "${threads[@]:1}"; do
    "$BIN" detect ucsc -q -f tsv -t "$t" "$DATA/hg38.fa" -o "$OUT/out_t$t.tsv"
    cmp "$ref" "$OUT/out_t$t.tsv"
done
echo "identical output for -t $list ($(grep -vc '^#' "$ref") islands)"
cat "$OUT"/time_*.md "$OUT"/rss_*.md
