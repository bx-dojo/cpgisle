#!/usr/bin/env bash
# M7 acceptance: simulation report (planted islands, per-base and per-island
# accuracy of every detector, HMM mean-length grid), HMM on whole hg38
# (memory, time, agreement with the UCSC tracks), posterior track checked by
# bedGraphToBigWig (UCSC/IGV readiness).
#
# Prerequisites: scripts/fetch_validation_data.sh (hg38.fa, UCSC tables) and
# scripts/validate_formats.sh (hg38.fa.fai in validation/formats).
# bedGraphToBigWig is looked up on PATH, then in ORACLE_BIN.
# Usage: [THREADS=16] [BW_HG38=1] scripts/validate_hmm.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/validation/hg38"
WORK="$ROOT/validation/hmm"
THREADS="${THREADS:-16}"
ORACLE_BIN="${ORACLE_BIN:-$HOME/programs/miniforge3/envs/cpgisle-oracles/bin}"
BG2BW="$(command -v bedGraphToBigWig || echo "$ORACLE_BIN/bedGraphToBigWig")"
HG38="$ROOT/validation/formats/hg38.fa"
[ -s "$HG38.fai" ] || { echo "missing $HG38.fai: run scripts/validate_formats.sh first" >&2; exit 2; }

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
SCORE="python3 -I $ROOT/scripts/score_islands.py"
mkdir -p "$WORK/sim" "$WORK/grid"
cd "$WORK"
secs() { /usr/bin/time -f "%e %M" -o time.txt "$@" && read -r t m < time.txt && echo "$t s, $((m / 1024)) MB"; }

# UCSC island tracks as BED.
for t in cpgIslandExt cpgIslandExtUnmasked; do
    [ -s "$t.bed" ] || zcat "$DATA/$t.txt.gz" | awk 'BEGIN{OFS="\t"}{print $2,$3,$4}' | sort -k1,1 -k2,2n > "$t.bed"
done

# Parameter files: hg38 fitted on the UCSC unmasked track (simulation
# generator and an alternative model), and Durbin's tables with other mean
# lengths (grid).
"$BIN" -q hmm-fit --genome "$HG38" --islands cpgIslandExtUnmasked.bed -t "$THREADS" -o hg38_ucsc_unmasked.toml
durbin() { # island_length background_length > file
    cat <<EOF
[transitions]
island_length = $1
background_length = $2

[island]
A = [0.180, 0.274, 0.426, 0.120]
C = [0.171, 0.368, 0.274, 0.188]
G = [0.161, 0.339, 0.375, 0.125]
T = [0.079, 0.355, 0.384, 0.182]

[background]
A = [0.300, 0.205, 0.285, 0.210]
C = [0.322, 0.298, 0.078, 0.302]
G = [0.248, 0.246, 0.298, 0.208]
T = [0.177, 0.239, 0.292, 0.292]
EOF
}

# Simulated genomes: 20 contigs x 5 Mb each.
[ -s sim/markov.fa ] || python3 -I "$ROOT/scripts/simulate_islands.py" markov hg38_ucsc_unmasked.toml cpgIslandExtUnmasked.bed sim/markov
[ -s sim/genome.fa ] || python3 -I "$ROOT/scripts/simulate_islands.py" genome "$HG38" cpgIslandExtUnmasked.bed sim/genome
"$BIN" -q hmm-fit --genome sim/genome.fa --baum-welch -t "$THREADS" -o sim/genome.bw.toml
"$BIN" -q hmm-fit --genome sim/markov.fa --baum-welch -t "$THREADS" -o sim/markov.bw.toml

HEAD="| run | sensitivity | specificity | precision | F1 | MCC | island recall | island precision | islands |
|---|---|---|---|---|---|---|---|---|"
for sim in markov genome; do
    echo "# Simulation: $sim ($(wc -l < sim/$sim.truth.bed) planted islands, $(awk '{s+=$2} END {print s / 1e6}' sim/$sim.fa.fai) Mb)"
    echo
    echo "$HEAD"
    run() { # label, args...
        local label="$1"; shift
        "$BIN" detect "$@" -q -t "$THREADS" -o sim/p.bed sim/$sim.fa
        $SCORE sim/$sim.fa.fai sim/$sim.truth.bed sim/p.bed "$label"
    }
    run "ucsc" ucsc
    run "ggf" ggf
    run "takai-jones" takai-jones
    run "cpgcluster" cpgcluster
    run "hmm viterbi (default)" hmm
    run "hmm posterior ≥ 0.5" hmm --decode posterior
    run "hmm posterior ≥ 0.9" hmm --decode posterior --min-post 0.9
    run "hmm viterbi, length ≥ 200" hmm --min-length 200
    run "hmm viterbi, hg38-fitted parameters" hmm --params hg38_ucsc_unmasked.toml
    run "hmm viterbi, Baum–Welch on this genome" hmm --params sim/$sim.bw.toml
    echo
done

echo "# Mean-length grid (Durbin tables, viterbi): per-base MCC markov / genome / mean"
echo
ISL=(300 600 1000 2000)
BGS=(5000 10000 30000 100000)
printf "| island \\\\ background |"; for b in "${BGS[@]}"; do printf " %s |" "$b"; done; echo
printf "|---|"; for b in "${BGS[@]}"; do printf "%s" "---|"; done; echo
for i in "${ISL[@]}"; do
    printf "| %s |" "$i"
    for b in "${BGS[@]}"; do
        durbin "$i" "$b" > "grid/$i.$b.toml"
        m=()
        for sim in markov genome; do
            "$BIN" detect hmm --params "grid/$i.$b.toml" -q -t "$THREADS" -o grid/p.bed sim/$sim.fa
            m+=("$($SCORE sim/$sim.fa.fai sim/$sim.truth.bed grid/p.bed x | awk -F'|' '{gsub(/ /, "", $7); print $7}')")
        done
        printf " %s / %s / %.4f |" "${m[0]}" "${m[1]}" "$(echo "${m[0]} ${m[1]}" | awk '{print ($1 + $2) / 2}')"
    done
    echo
done
echo

echo "# hg38 (-t $THREADS)"
echo
echo "| run | wall time, peak RSS | islands |"
echo "|---|---|---|"
for run in "viterbi:--mask soft" "posterior:--mask soft --decode posterior" \
           "viterbi + track:--mask soft --track hg38.track.bedgraph" \
           "viterbi, unmasked:" "ucsc:--mask soft"; do
    label="${run%%:*}"; args="${run#*:}"
    alg=hmm; [ "$label" = ucsc ] && alg=ucsc
    out="hg38.${label//[^a-z]/_}.bed"
    # shellcheck disable=SC2086
    echo "| $label | $(secs "$BIN" detect $alg $args -q -t "$THREADS" -o "$out" "$HG38") | $(wc -l < "$out") |"
done
echo
echo "Agreement with the UCSC tracks (UCSC = reference):"
echo
echo "$HEAD"
$SCORE "$HG38.fai" cpgIslandExt.bed hg38.viterbi.bed "hmm viterbi --mask soft vs cpgIslandExt"
$SCORE "$HG38.fai" cpgIslandExt.bed hg38.posterior.bed "hmm posterior --mask soft vs cpgIslandExt"
$SCORE "$HG38.fai" cpgIslandExtUnmasked.bed hg38.viterbi__unmasked.bed "hmm viterbi unmasked vs cpgIslandExtUnmasked"
$SCORE "$HG38.fai" cpgIslandExt.bed hg38.ucsc.bed "cpgisle ucsc --mask soft vs cpgIslandExt"
echo
lines=$(grep -vc '^track' hg38.track.bedgraph || true)
echo "Track: $lines bedGraph lines, $(du -h hg38.track.bedgraph | cut -f1)"
cut -f1,2 "$HG38.fai" > hg38.sizes
if "$BG2BW" hg38.track.bedgraph hg38.sizes hg38.track.bw 2> bg2bw.err; then
    echo "bedGraphToBigWig: ok ($(du -h hg38.track.bw | cut -f1) bigWig)"
else
    echo "bedGraphToBigWig: FAILED"; cat bg2bw.err; exit 1
fi
rm -f hg38.track.bedgraph grid/p.bed sim/p.bed

if [ "${BW_HG38:-0}" = 1 ]; then
    echo
    echo "# Baum–Welch on hg38 (--mask soft, from Durbin)"
    echo "$(secs "$BIN" -v hmm-fit --genome "$HG38" --mask soft --baum-welch -t "$THREADS" -o hg38.bw.toml 2> bw.log)"
    grep -E "iteration" bw.log | tail -3
    head -2 hg38.bw.toml
    "$BIN" detect hmm --params hg38.bw.toml --mask soft -q -t "$THREADS" -o hg38.bw.bed "$HG38"
    echo "$HEAD"
    $SCORE "$HG38.fai" cpgIslandExt.bed hg38.bw.bed "hmm viterbi, Baum–Welch hg38 parameters vs cpgIslandExt"
fi
