#!/usr/bin/env bash
# M4 acceptance: shores, shelves and open sea from `cpgisle annotate` for the
# UCSC hg38 `cpgIslandExt` islands vs the common bedtools recipe (and vs an
# independent Python re-implementation of it, scripts/check_flank_recipe.py)
#   shores   = slop(W1)      | merge | subtract islands
#   shelves  = slop(W1 + W2) | merge | subtract slop(W1)
#   open sea = complement(slop(W1 + W2))
# compared as merged intervals (DESIGN §7.1).
#
# Prerequisites: scripts/fetch_validation_data.sh (hg38.fa, cpgIslandExt);
# bedtools on PATH, or network for the 2.31.0 static release binary on first run.
# Usage: [SHORE=2000 SHELF=2000] scripts/validate_flanks.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
WORK="$ROOT/validation/flanks"
SHORE="${SHORE:-2000}"
SHELF="${SHELF:-2000}"
BT="$(command -v bedtools || echo "$ROOT/validation/tools/bedtools")"
if [ ! -x "$BT" ]; then
    mkdir -p "$(dirname "$BT")"
    # 2.31.1 ships no static binary; 2.31.0 is the latest release with one.
    curl -fsSL -o "$BT.part" https://github.com/arq5x/bedtools2/releases/download/v2.31.0/bedtools.static
    chmod +x "$BT.part"
    mv "$BT.part" "$BT"
fi
cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
mkdir -p "$WORK"
cd "$WORK"

# Contig sizes (all hg38 contigs, in genome order) and the islands.
[ -s hg38.sizes ] || "$BIN" stats -q --no-header "$DATA/hg38.fa" | awk '!/^#/ { print $1 "\t" $2 }' > hg38.sizes
sort -k1,1 hg38.sizes > genome.txt
# The table also has islands on patch contigs added after hg38.fa; keep the
# contigs of the genome.
gzip -dc "$DATA/cpgIslandExt.txt.gz" |
    awk 'NR == FNR { keep[$1]; next } $2 in keep { print $2 "\t" $3 "\t" $4 }' hg38.sizes - |
    sort -k1,1 -k2,2n > islands.bed

# cpgisle
start=$(date +%s.%N)
"$BIN" annotate -q --islands islands.bed --chrom-sizes hg38.sizes --no-header \
    --shores --shelves --open-sea --shore-width "$SHORE" --shelf-width "$SHELF" --prefix cpgisle
end=$(date +%s.%N)

echo "## Python re-implementation of the recipe"
python3 -I "$ROOT/scripts/check_flank_recipe.py" . "$SHORE" "$SHELF"
echo

# bedtools recipe
"$BT" merge -i islands.bed > islands.merged.bed
"$BT" slop -i islands.bed -g genome.txt -b "$SHORE" | sort -k1,1 -k2,2n | "$BT" merge > slop1.bed
"$BT" slop -i islands.bed -g genome.txt -b "$((SHORE + SHELF))" | sort -k1,1 -k2,2n | "$BT" merge > slop2.bed
"$BT" subtract -a slop1.bed -b islands.merged.bed > recipe.shores.bed
"$BT" subtract -a slop2.bed -b slop1.bed > recipe.shelves.bed
"$BT" complement -i slop2.bed -g genome.txt > recipe.opensea.bed

merged() { cut -f1-3 "$1" | sort -k1,1 -k2,2n | "$BT" merge; }
bp() { awk '{ s += $3 - $2 } END { print s + 0 }' "$1"; }

echo "# Flanks vs the bedtools recipe (hg38 cpgIslandExt, shore $SHORE bp, shelf $SHELF bp)"
echo
echo "$(wc -l < islands.bed) islands on $(cut -f1 islands.bed | sort -u | wc -l) contigs; $(wc -l < hg38.sizes) contigs in hg38.fa"
echo "cpgisle annotate wall time: $(echo "$end - $start" | bc) s; bedtools $("$BT" --version)"
echo
echo "| kind | cpgisle features | recipe intervals | cpgisle bp | recipe bp | identical as merged intervals |"
echo "|---|---|---|---|---|---|"
status=0
for kind in shores shelves opensea; do
    merged "cpgisle.$kind.bed" > "a.$kind.bed"
    merged "recipe.$kind.bed" > "b.$kind.bed"
    if cmp -s "a.$kind.bed" "b.$kind.bed"; then same=yes; else same=NO; status=1; fi
    echo "| $kind | $(wc -l < "cpgisle.$kind.bed") | $(wc -l < "recipe.$kind.bed") | $(bp "a.$kind.bed") | $(bp "b.$kind.bed") | $same |"
done
exit $status
