#!/usr/bin/env bash
# M1 acceptance: compare `cpgisle detect -a ucsc` with UCSC hg38 tracks.
#
#   --mask soft  (lowercase → N, i.e. hard-masked)  vs  cpgIslandExt
#   --mask none  (unmasked)                         vs  cpgIslandExtUnmasked
#
# UCSC builds cpgIslandExt from hard-masked sequence (`maskOutFa hard`) and
# cpgIslandExtUnmasked from unmasked sequence (track description). The UCSC
# chromosome FASTA files are soft-masked (RepeatMasker + TRF in lowercase).
#
# Prerequisite: scripts/fetch_validation_data.sh
# Usage: scripts/validate_ucsc.sh [CHROM...|genome]   (default: chr21 chr22)
#        `genome` runs on hg38.fa.gz (all contigs) and compares every table row.
# Extra cpgisle options can be passed via CPGISLE_OPTS (e.g. "--segment-mode reset").
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
OUT="$ROOT/validation/out"
mkdir -p "$OUT"
chroms=("$@")
[ ${#chroms[@]} -eq 0 ] && chroms=(chr21 chr22)
list=$(IFS=,; echo "${chroms[*]}")

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"

inputs=()
compare=$list
summary=()
if [ "${chroms[*]}" = genome ]; then
    inputs=("$DATA/hg38.fa.gz")
    compare=all
    summary=(--summary)
else
    for c in "${chroms[@]}"; do inputs+=("$DATA/$c.fa.gz"); done
fi
for f in "${inputs[@]}"; do
    [ -s "$f" ] || { echo "missing $f — run scripts/fetch_validation_data.sh" >&2; exit 1; }
done

echo "# cpgisle vs UCSC hg38 ($list)"
echo
echo "cpgisle $("$BIN" --version | cut -d' ' -f2), options: -a ucsc ${CPGISLE_OPTS:-}"
echo
for mode in soft none; do
    if [ "$mode" = soft ]; then table=cpgIslandExt; else table=cpgIslandExtUnmasked; fi
    ours="$OUT/ucsc_mask-$mode.txt"
    start=$(date +%s.%N)
    # shellcheck disable=SC2086
    "$BIN" detect -a ucsc --mask "$mode" -f ucsc ${CPGISLE_OPTS:-} "${inputs[@]}" > "$ours"
    secs=$(echo "$(date +%s.%N) - $start" | bc)
    echo "## --mask $mode vs $table"
    echo
    printf 'runtime: %.1f s\n\n' "$secs"
    python3 -I "$ROOT/scripts/compare_islands.py" "${summary[@]}" "$ours" "$DATA/$table.txt.gz" "$compare"
done
