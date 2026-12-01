#!/usr/bin/env bash
# M3 validation: `cpgisle detect cpgcluster` vs the authors' CpGcluster.pl
# (https://github.com/bioinfoUGR/cpgcluster), run as a black-box oracle on
# uppercased hg38 chromosomes (median distance, p-value 1e-5).
#
# Clean-room rule: the oracle is only run, never read.
# Prerequisites: scripts/fetch_validation_data.sh; perl; git.
# Usage: scripts/validate_cpgcluster.sh [CHROM...]   (default: chr21 chr22)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
WORK="$ROOT/validation/cpgcluster"
TOOL="$ROOT/validation/tools/cpgcluster"
chroms=("$@")
[ ${#chroms[@]} -eq 0 ] && chroms=(chr21 chr22)

[ -d "$TOOL" ] || git clone -q --depth 1 https://github.com/bioinfoUGR/cpgcluster.git "$TOOL"
cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
mkdir -p "$WORK"

pairs=()
inputs=()
for c in "${chroms[@]}"; do
    dir="$WORK/oracle_$c"
    if [ ! -s "$dir/${c}_p50_CpGcluster.txt" ]; then
        mkdir -p "$dir"
        gzip -dc "$DATA/$c.fa.gz" | awk '/^>/ { print; next } { print toupper($0) }' > "$dir/$c.fa"
        (cd "$WORK" && perl "$TOOL/CpGcluster.pl" "$dir" 50 1E-5 > "$dir/run.log" 2>&1)
    fi
    pairs+=("$c=$dir/${c}_p50_CpGcluster.txt")
    inputs+=("$DATA/$c.fa.gz")
done

echo "# cpgisle cpgcluster vs CpGcluster.pl ($(IFS=,; echo "${chroms[*]}"))"
echo
"$BIN" detect cpgcluster -q -f tsv "${inputs[@]}" -o "$WORK/ours.tsv"
python3 -I "$ROOT/scripts/compare_cpgcluster.py" "$WORK/ours.tsv" "${pairs[@]}"
