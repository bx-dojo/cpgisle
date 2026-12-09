#!/usr/bin/env bash
# M8: cpgisle compared with other CpG island tools, run as black boxes
# (clean-room rule: oracles are only run, never read).
#   - UCSC cpg_lh (prebuilt binary from hgdownload): the cpgIslandExt method
#   - CpGIScan 1.0 (release binary from its repository): window search,
#     defaults length >= 500, GC >= 55%, O/E >= 0.65 (Takai-Jones values)
#   - marceelrf/cpg 0.3.1 (release binary): finder --criteria gardiner|takai
#   - EMBOSS newcpgreport 6.6 (window 200, GGF thresholds)
#   - CpGcluster.pl (authors' Perl script, median distance, p 1e-5)
#
# Part 1: wall time and peak RSS on chr21 (uppercased, 46.7 Mb), every tool.
# Part 2: wall time and peak RSS on whole hg38 (hg38.fa, 3.1 Gb) for the tools
#         that finish in minutes (cpg_lh, CpGIScan, cpgisle).
# Part 3: agreement on hg38 (cpgisle ucsc vs cpg_lh; takai-jones and ggf vs
#         CpGIScan with matching thresholds).
# Single runs with /usr/bin/time, inputs in the page cache.
#
# Prerequisites: scripts/fetch_validation_data.sh, scripts/validate_formats.sh
# (hg38.fa + .fai), scripts/validate_window.sh and scripts/validate_cpgcluster.sh
# (marceelrf/cpg binary, CpGcluster.pl), EMBOSS on PATH or in EMBOSS_BIN,
# network on the first run (cpg_lh, CpGIScan).
# Usage: [THREADS=16] [HG38=0] scripts/bench_tools.sh     (HG38=0 skips parts 2-3)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
TOOLS="$ROOT/validation/tools"
WORK="$ROOT/validation/tools_bench"
THREADS="${THREADS:-16}"
GENOME="$ROOT/validation/formats/hg38.fa"
[ -n "${EMBOSS_BIN:-}" ] && PATH="$EMBOSS_BIN:$PATH"
command -v newcpgreport >/dev/null || { echo "newcpgreport (EMBOSS) not on PATH" >&2; exit 1; }
CPGLH="$TOOLS/ucsc/cpg_lh"
CPGISCAN="$TOOLS/cpgiscan-bin/cpgiscan"
MARCEELRF="$TOOLS/marceelrf-cpg-bin/cpg"
CPGCLUSTER="$TOOLS/cpgcluster/CpGcluster.pl"
for f in "$MARCEELRF" "$CPGCLUSTER"; do
    [ -e "$f" ] || { echo "missing $f: run scripts/validate_window.sh and scripts/validate_cpgcluster.sh first" >&2; exit 2; }
done
if [ ! -x "$CPGLH" ]; then
    mkdir -p "$(dirname "$CPGLH")"
    curl -sSL -o "$CPGLH" https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/cpg_lh
    chmod +x "$CPGLH"
fi
if [ ! -x "$CPGISCAN" ]; then
    [ -d "$TOOLS/CpGIScan" ] || git clone -q --depth 1 https://github.com/jianzuoyi/CpGIScan.git "$TOOLS/CpGIScan"
    unzip -o -q "$TOOLS/CpGIScan/bin/cpgiscan-1.0-linux-x86_64.zip" -d "$(dirname "$CPGISCAN")"
fi
cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
CMP=(python3 -I "$ROOT/scripts/compare_regions.py")
mkdir -p "$WORK"
cd "$WORK"

# "<seconds> | <MB>" of one run; stdout of the command goes to $OUT.
OUT=/dev/null
timed() {
    /usr/bin/time -f "%e %M" -o time.txt "$@" > "$OUT"
    read -r t m < time.txt
    echo "$t | $((m / 1024))"
}
cpglh_bed() { awk 'BEGIN { OFS = "\t" } { print $1, $2 - 1, $3 }' "$1" | sort -k1,1 -k2,2n; }
gff_bed() { awk 'BEGIN { OFS = "\t" } !/^#/ && NF >= 5 { print $1, $4 - 1, $5 }' "$1" | sort -k1,1 -k2,2n; }

[ -s chr21.fa ] || gzip -dc "$DATA/chr21.fa.gz" | awk '/^>/ { print; next } { print toupper($0) }' > chr21.fa
mkdir -p cpgcluster_in
ln -sf ../chr21.fa cpgcluster_in/chr21.fa
cat chr21.fa > /dev/null

echo "# Speed: chr21 (uppercased, 46.7 Mb), single runs"
echo
echo "| tool | method | threads | wall time (s) | peak RSS (MB) | islands |"
echo "|---|---|---:|---:|---:|---:|"
# Island counts: data lines of the output, or of $COUNT when set (a counting
# command for outputs that are not one island per line).
count() { grep -cvE '^(#|track|$)' "$1" || true; }
row() { # tool, method, threads, output file, command...
    local tool="$1" method="$2" th="$3"; OUT="$4"; shift 4
    local r; r="$(timed "$@")"
    echo "| $tool | $method | $th | $r | $(${COUNT:-count} "$OUT") |"
    OUT=/dev/null
}
emboss_count() { grep -c '^FT   CpG island' "$1" || true; }
cpgcluster_count() { echo $(($(count cpgcluster_in/chr21_p50_CpGcluster.txt) - 1)); }  # minus the header
row "UCSC cpg_lh" "running score (cpgIslandExt)" 1 chr21.cpglh.txt "$CPGLH" chr21.fa
for th in 1 "$THREADS"; do
    row cpgisle "ucsc" "$th" chr21.ucsc.bed "$BIN" detect ucsc -q -t "$th" chr21.fa
done
row CpGIScan "window, ≥ 500 bp, GC ≥ 55%, O/E ≥ 0.65" "(own)" chr21.cpgiscan.gff "$CPGISCAN" chr21.fa
row "marceelrf/cpg" "takai preset" "all" chr21.cpg_takai.bed "$MARCEELRF" finder -i chr21.fa --criteria takai --output bed --threads 0
for th in 1 "$THREADS"; do
    row cpgisle "takai-jones" "$th" chr21.tj.bed "$BIN" detect takai-jones -q -t "$th" chr21.fa
done
COUNT=emboss_count row "EMBOSS newcpgreport" "window 200, GGF thresholds" 1 chr21.newcpgreport.txt \
    newcpgreport -sequence chr21.fa -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 -outfile stdout -auto
row "marceelrf/cpg" "gardiner preset" "all" chr21.cpg_gardiner.bed "$MARCEELRF" finder -i chr21.fa --criteria gardiner --output bed --threads 0
for th in 1 "$THREADS"; do
    row cpgisle "ggf" "$th" chr21.ggf.bed "$BIN" detect ggf -q -t "$th" chr21.fa
done
rm -f cpgcluster_in/*_CpGcluster.txt
COUNT=cpgcluster_count row "CpGcluster.pl" "median distance, p ≤ 1e-5" 1 cpgcluster.log perl "$CPGCLUSTER" cpgcluster_in 50 1E-5
for th in 1 "$THREADS"; do
    row cpgisle "cpgcluster" "$th" chr21.cpgcluster.bed "$BIN" detect cpgcluster -q -t "$th" chr21.fa
done
for th in 1 "$THREADS"; do
    row cpgisle "hmm (Viterbi)" "$th" chr21.hmm.bed "$BIN" detect hmm -q -t "$th" chr21.fa
done
echo
echo "cpgisle ucsc vs cpg_lh on chr21: $(cpglh_bed chr21.cpglh.txt | diff -q - <(cut -f1-3 chr21.ucsc.bed) > /dev/null && echo identical || echo DIFFERENT)"

[ "${HG38:-1}" = 1 ] || exit 0
[ -s "$GENOME.fai" ] || { echo "missing $GENOME.fai: run scripts/validate_formats.sh first" >&2; exit 2; }
cat "$GENOME" > /dev/null
echo
echo "# Speed: hg38 (hg38.fa, 455 contigs, 3.1 Gb, soft-masked; lowercase read as uppercase), single runs"
echo
echo "| tool | method | threads | wall time (s) | peak RSS (MB) | islands |"
echo "|---|---|---:|---:|---:|---:|"
row "UCSC cpg_lh" "running score (cpgIslandExt)" 1 hg38.cpglh.txt "$CPGLH" "$GENOME"
for th in 1 "$THREADS"; do
    row cpgisle "ucsc" "$th" hg38.ucsc.bed "$BIN" detect ucsc -q -t "$th" "$GENOME"
done
row CpGIScan "window, ≥ 500 bp, GC ≥ 55%, O/E ≥ 0.65" "(own)" hg38.cpgiscan.gff "$CPGISCAN" "$GENOME"
for th in 1 "$THREADS"; do
    row cpgisle "takai-jones" "$th" hg38.tj.bed "$BIN" detect takai-jones -q -t "$th" "$GENOME"
done
row CpGIScan "window, ≥ 200 bp, GC ≥ 50%, O/E ≥ 0.6" "(own)" hg38.cpgiscan_ggf.gff "$CPGISCAN" --length 200 --gcc 50 --oe 0.6 "$GENOME"
for th in 1 "$THREADS"; do
    row cpgisle "ggf" "$th" hg38.ggf.bed "$BIN" detect ggf -q -t "$th" "$GENOME"
done
for th in 1 "$THREADS"; do
    row cpgisle "cpgcluster" "$th" hg38.cpgcluster.bed "$BIN" detect cpgcluster -q -t "$th" "$GENOME"
done
for th in 1 "$THREADS"; do
    row cpgisle "hmm (Viterbi)" "$th" hg38.hmm.bed "$BIN" detect hmm -q -t "$th" "$GENOME"
done

echo
echo "# Agreement on hg38"
echo
cpglh_bed hg38.cpglh.txt > hg38.cpglh.bed
gff_bed hg38.cpgiscan.gff > hg38.cpgiscan.bed
gff_bed hg38.cpgiscan_ggf.gff > hg38.cpgiscan_ggf.bed
"${CMP[@]}" "cpgisle ucsc (A) vs cpg_lh (B)" hg38.ucsc.bed hg38.cpglh.bed --header
"${CMP[@]}" "cpgisle takai-jones (A) vs CpGIScan defaults (B)" hg38.tj.bed hg38.cpgiscan.bed
"${CMP[@]}" "cpgisle ggf (A) vs CpGIScan 200/50/0.6 (B)" hg38.ggf.bed hg38.cpgiscan_ggf.bed
"${CMP[@]}" "CpGIScan defaults (A) vs cpg_lh (B)" hg38.cpgiscan.bed hg38.cpglh.bed
echo
echo "cpgisle ucsc vs cpg_lh, coordinates: $(diff -q <(cut -f1-3 hg38.ucsc.bed | sort -k1,1 -k2,2n) hg38.cpglh.bed > /dev/null && echo identical || echo "$(diff <(cut -f1-3 hg38.ucsc.bed | sort -k1,1 -k2,2n) hg38.cpglh.bed | grep -c '^[<>]') differing lines")"
