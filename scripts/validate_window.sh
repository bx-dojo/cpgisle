#!/usr/bin/env bash
# M3 validation of the window detectors (`ggf`, `takai-jones`) against black-box
# oracles on hg38 chr21 (uppercased, so soft-masking plays no role):
#   - EMBOSS newcpgreport 6.6 (window 200, minlen 200, minoe 0.6, minpc 50)
#   - marceelrf/cpg 0.3.1 release binary (`finder --criteria gardiner|takai`)
# plus the UCSC `cpgIslandExtUnmasked` track as a reference point.
# Neither oracle implements the published procedures exactly (see
# docs/validation/window_m3.md), so this reports overlap, not identity.
#
# Clean-room rule: oracles are only run, never read.
# Prerequisites: scripts/fetch_validation_data.sh; EMBOSS on PATH (or
# EMBOSS_BIN=dir); network for the marceelrf/cpg binary on first run.
# Usage: [JOIN_GAPS="0 50 100 200 500"] scripts/validate_window.sh [CHROM]   (default: chr21)
# JOIN_GAPS: takai-jones --join-gap values for the sweep at the end.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
WORK="$ROOT/validation/window"
CPG="$ROOT/validation/tools/marceelrf-cpg-bin/cpg"
CMP=(python3 -I "$ROOT/scripts/compare_regions.py")
c="${1:-chr21}"
[ -n "${EMBOSS_BIN:-}" ] && PATH="$EMBOSS_BIN:$PATH"
command -v newcpgreport >/dev/null || { echo "newcpgreport (EMBOSS) not on PATH" >&2; exit 1; }
if [ ! -x "$CPG" ]; then
    mkdir -p "$(dirname "$CPG")"
    curl -sSL -o "$CPG" https://github.com/marceelrf/cpg/releases/download/v0.3.1/cpg-linux-x86_64
    chmod +x "$CPG"
fi
cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
mkdir -p "$WORK"
cd "$WORK"

[ -s "$c.fa" ] || gzip -dc "$DATA/$c.fa.gz" | awk '/^>/ { print; next } { print toupper($0) }' > "$c.fa"
if [ ! -s "$c.emboss.bed" ]; then
    newcpgreport -sequence "$c.fa" -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 \
        -outfile "$c.newcpgreport" -auto
    awk -v c="$c" '/^FT   CpG island/ { split($4, p, /\.\./); print c "\t" p[1] - 1 "\t" p[2] }' \
        "$c.newcpgreport" > "$c.emboss.bed"
fi
for preset in gardiner takai; do
    [ -s "$c.cpg_$preset.bed" ] ||
        "$CPG" finder -i "$c.fa" --criteria "$preset" --output bed --threads 0 | cut -f1-3 > "$c.cpg_$preset.bed"
done
gzip -dc "$DATA/cpgIslandExtUnmasked.txt.gz" | awk -v c="$c" '$2 == c { print $2 "\t" $3 "\t" $4 }' > "$c.ucsc.bed"

"$BIN" detect ggf -q "$c.fa" -o "$c.ggf.bed"
"$BIN" detect ggf -q "$c.fa" --min-gc 0.501 --min-length 201 -o "$c.ggf_strict.bed"
"$BIN" detect takai-jones -q "$c.fa" -o "$c.tj.bed"
"$BIN" detect takai-jones -q "$c.fa" --min-cpg 0 -o "$c.tj_nocpg.bed"

echo "# Window detectors vs oracles ($c)"
echo
"${CMP[@]}" "ggf (A) vs EMBOSS newcpgreport (B)" "$c.ggf.bed" "$c.emboss.bed" --header
"${CMP[@]}" "ggf with >50% GC, >200 bp (A) vs EMBOSS (B)" "$c.ggf_strict.bed" "$c.emboss.bed"
"${CMP[@]}" "ggf (A) vs marceelrf/cpg gardiner (B)" "$c.ggf.bed" "$c.cpg_gardiner.bed"
"${CMP[@]}" "takai-jones (A) vs marceelrf/cpg takai (B)" "$c.tj.bed" "$c.cpg_takai.bed"
"${CMP[@]}" "takai-jones --min-cpg 0 (A) vs marceelrf/cpg takai (B)" "$c.tj_nocpg.bed" "$c.cpg_takai.bed"
"${CMP[@]}" "ggf (A) vs UCSC unmasked (B)" "$c.ggf.bed" "$c.ucsc.bed"
"${CMP[@]}" "takai-jones (A) vs UCSC unmasked (B)" "$c.tj.bed" "$c.ucsc.bed"
"${CMP[@]}" "EMBOSS (A) vs UCSC unmasked (B)" "$c.emboss.bed" "$c.ucsc.bed"
"${CMP[@]}" "marceelrf/cpg takai (A) vs UCSC unmasked (B)" "$c.cpg_takai.bed" "$c.ucsc.bed"

echo
echo "## takai-jones --join-gap sweep ($c)"
echo
first=1
for gap in ${JOIN_GAPS:-0 50 100 200 500}; do
    "$BIN" detect takai-jones -q "$c.fa" --join-gap "$gap" -o "$c.tj_gap$gap.bed"
    flag=()
    [ "$first" = 1 ] && flag=(--header) && first=0
    "${CMP[@]}" "takai-jones --join-gap $gap (A) vs UCSC unmasked (B)" "$c.tj_gap$gap.bed" "$c.ucsc.bed" "${flag[@]}"
done
