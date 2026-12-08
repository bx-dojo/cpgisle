#!/usr/bin/env bash
# M5 acceptance: the same islands from FASTA, bgzip FASTA and 2bit of hg38;
# bgzipped output readable by tabix; `profile` vs an independent Python
# computation; LPT scaling on random-access input.
#
# Oracles (black box): samtools faidx (.fai), bgzip -i (BGZF + .gzi),
# faToTwoBit (2bit; -long = version 1), tabix. They are looked up on PATH,
# then in ORACLE_BIN (default: the cpgisle-oracles conda env).
# Prerequisites: scripts/fetch_validation_data.sh (hg38.fa, hg38.fa.gz).
# Usage: [THREADS=8] scripts/validate_formats.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
WORK="$ROOT/validation/formats"
THREADS="${THREADS:-8}"
ORACLE_BIN="${ORACLE_BIN:-$HOME/programs/miniforge3/envs/cpgisle-oracles/bin}"
tool() { command -v "$1" || { [ -x "$ORACLE_BIN/$1" ] && echo "$ORACLE_BIN/$1"; } || { echo "missing $1" >&2; exit 2; }; }
SAMTOOLS="$(tool samtools)"; BGZIP="$(tool bgzip)"; TABIX="$(tool tabix)"; FATOTWOBIT="$(tool faToTwoBit)"

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
mkdir -p "$WORK"
cd "$WORK"

# Inputs (built once).
[ -e hg38.fa ] || ln -s "$DATA/hg38.fa" hg38.fa
[ -s hg38.fa.fai ] || "$SAMTOOLS" faidx hg38.fa
[ -s hg38.bgz.fa.gz.gzi ] || "$BGZIP" -@ "$THREADS" -i -I hg38.bgz.fa.gz.gzi -c hg38.fa > hg38.bgz.fa.gz
[ -s hg38.bgz.fa.gz.fai ] || "$SAMTOOLS" faidx hg38.bgz.fa.gz
[ -s hg38.2bit ] || "$FATOTWOBIT" hg38.fa hg38.2bit
[ -s hg38.long.2bit ] || "$FATOTWOBIT" -long hg38.fa hg38.long.2bit

secs() { /usr/bin/time -f "%e %M" -o time.txt "$@" && read -r t m < time.txt && echo "$t s, $((m / 1024)) MB"; }

echo "# Input formats (hg38, detect ucsc --mask soft, -t $THREADS)"
echo
echo "| input | reading | wall time, peak RSS | output md5 |"
echo "|---|---|---|---|"
ARGS=(detect ucsc --mask soft -f tsv --no-header -t "$THREADS" --shores --shelves -q)
run() { # label, reading, input
    local label="$1" reading="$2" input="$3"
    local stats
    if [ "$input" = "-" ]; then
        stats=$(secs sh -c "\"$BIN\" ${ARGS[*]} -o out.$label.tsv - < hg38.fa")
    else
        stats=$(secs "$BIN" "${ARGS[@]}" -o "out.$label.tsv" "$input")
    fi
    echo "| $label | $reading | $stats | $(md5sum < "out.$label.tsv" | cut -c1-12) |"
}
run fasta-fai "random access (.fai)" hg38.fa
run fasta-stdin "sequential (stdin)" -
run gzip "sequential (gzip)" "$DATA/hg38.fa.gz"
run bgzip-gzi "random access (.fai + .gzi)" hg38.bgz.fa.gz
run 2bit "random access (2bit v0)" hg38.2bit
run 2bit-long "random access (2bit v1)" hg38.long.2bit
status=0
for f in out.*.tsv; do
    cmp -s "$f" out.fasta-fai.tsv || { echo "MISMATCH: $f"; status=1; }
done
echo
echo "islands: $(awk '$5 == "island"' out.fasta-fai.tsv | wc -l), all outputs identical: $([ $status = 0 ] && echo yes || echo NO)"

echo
echo "# LPT scaling (random access, hg38.fa + .fai, detect ucsc)"
echo
echo "| threads | wall time, peak RSS |"
echo "|---|---|"
for t in 1 2 4 8 16; do
    echo "| $t | $(secs "$BIN" detect ucsc --mask soft -q -t "$t" -o scale.$t.bed hg38.fa) |"
    cmp -s scale.$t.bed scale.1.bed || { echo "MISMATCH at -t $t"; status=1; }
done

echo
echo "# bgzip output and tabix"
"$BIN" detect ucsc --mask soft -q -t "$THREADS" --shores -o islands.bed hg38.fa
"$BIN" detect ucsc --mask soft -q -t "$THREADS" --shores -o islands.bed.gz hg38.fa
"$BIN" detect ucsc --mask soft -q -t "$THREADS" --shores -f gff3 -o islands.gff3.gz hg38.fa
"$BIN" detect ucsc --mask soft -q -t "$THREADS" --shores -f tsv -o islands.tsv.gz hg38.fa
"$BGZIP" -t islands.bed.gz && "$BGZIP" -dc islands.bed.gz | cmp - islands.bed && echo "bgzip -t ok; decompresses to the plain BED"
"$TABIX" -f -p bed islands.bed.gz
"$TABIX" -f -p gff islands.gff3.gz
"$TABIX" -f -s 1 -b 2 -e 3 -0 -c '#' islands.tsv.gz
q=0
for region in chr1:1000000-2000000 chr21:30000000-35000000 chrX:1-200000 chr22_KI270731v1_random:1-200000; do
    c=${region%%:*}; r=${region#*:}; s=$(( ${r%-*} - 1 )); e=${r#*-}
    want=$(awk -v c="$c" -v s="$s" -v e="$e" '$1 == c && $2 < e && $3 > s' islands.bed | md5sum)
    got=$("$TABIX" islands.bed.gz "$region" | md5sum)
    n=$("$TABIX" islands.gff3.gz "$region" | wc -l)
    m=$("$TABIX" islands.tsv.gz "$region" | wc -l)
    k=$(awk -v c="$c" -v s="$s" -v e="$e" '$1 == c && $2 < e && $3 > s' islands.bed | wc -l)
    [ "$want" = "$got" ] && [ "$n" = "$k" ] && [ "$m" = "$k" ] || { echo "tabix MISMATCH $region"; status=1; q=1; }
    echo "tabix $region: $k features (bed, gff3 and tsv queries agree with the plain file)"
done

echo
echo "# profile vs independent Python (chr21, 200/200 and 500/100)"
"$BIN" profile -q -t "$THREADS" --contigs chr21 -o profile.200.tsv hg38.fa
"$BIN" profile -q -t "$THREADS" --contigs chr21 --window 500 --step 100 -o profile.500.tsv hg38.fa
python3 -I "$ROOT/scripts/check_profile.py" hg38.fa chr21 200 200 profile.200.tsv || status=1
python3 -I "$ROOT/scripts/check_profile.py" hg38.fa chr21 500 100 profile.500.tsv || status=1
echo "profile hg38 (all metrics, 200/200, -t $THREADS): $(secs "$BIN" profile -q -t "$THREADS" -o profile.hg38.tsv.gz hg38.fa)"
exit $status
