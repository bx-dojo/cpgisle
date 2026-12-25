#!/usr/bin/env bash
# M11 validation: `--max-kmer-copies` on the whole of hg38 (all sequences of
# the UCSC FASTA, `_alt`, `_fix` and `_hap` left out of the counts).
#  1. Islands kept at N = 3 and N = 5 on chr1-22, X and Y against the
#     reference counts of cpgisle-analyses (our prototype's table).
#  2. At N = 5 with shores, shelves, open sea and clusters: the same rows (IDs,
#     parents and statistics included) as filtering the table and running
#     `annotate`, the recipe the option replaces. Scores, p-values and the
#     algorithm name, which `annotate` does not know, are left out.
#  3. The run of step 2 with `-q`: the same file, byte for byte.
#
# Prerequisite: scripts/validate_formats.sh (hg38.fa with .fai).
# Usage: [THREADS=16] scripts/validate_kmer_filter.sh [ALGORITHM...]
#        (default: all five)
# Output: validation/kmer_filter/.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$ROOT/validation/kmer_filter"
FA="$ROOT/validation/formats/hg38.fa"
THREADS="${THREADS:-16}"
[ $# -eq 0 ] && set -- ucsc ggf takai-jones cpgcluster hmm
[ -s "$FA.fai" ] || { echo "missing $FA(.fai); run scripts/validate_formats.sh" >&2; exit 1; }
mkdir -p "$WORK"

# detector, all islands, kept at 3, kept at 5
reference() {
    case "$1" in
        ucsc) echo "51400 26294 27403" ;;
        ggf) echo "361921 108323 119153" ;;
        takai-jones) echo "26441 20687 21732" ;;
        cpgcluster) echo "198445 94646 99125" ;;
        hmm) echo "80428 52568 58305" ;;
        *) echo "unknown algorithm $1" >&2; exit 2 ;;
    esac
}

# Islands of a BED/TSV on chr1-22, X and Y.
primary() { awk -F'\t' '$1 ~ /^chr([0-9]+|X|Y)$/ { n++ } END { print n + 0 }' "$1"; }

# A TSV without the columns score, p_value and algorithm.
comparable() {
    awk -F'\t' '
        /^##/ { next }
        !header { header = 1; for (i = 1; i <= NF; i++) skip[i] = $i ~ /^(score|p_value|algorithm)$/ }
        { line = ""; for (i = 1; i <= NF; i++) if (!skip[i]) line = line "\t" $i; print line }' "$1"
}

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
common=(-t "$THREADS" --kmer-exclude-regex '_(alt|fix|hap\d*)$')
regions=(--shores --shelves --open-sea --cluster-gap 2000 -f tsv)
fail=0
for alg in "$@"; do
    read -r want_all want3 want5 <<< "$(reference "$alg")"
    out="$WORK/$alg"
    "$BIN" detect "$alg" "${common[@]}" -q --measures kmer -f tsv -o "$out.all.tsv" "$FA"
    "$BIN" detect "$alg" "${common[@]}" --max-kmer-copies 3 -o "$out.3.bed" "$FA" 2> "$out.3.log"
    "$BIN" detect "$alg" "${common[@]}" --max-kmer-copies 5 "${regions[@]}" -o "$out.5.tsv" "$FA" \
        2> "$out.5.log"
    "$BIN" detect "$alg" "${common[@]}" -q --max-kmer-copies 5 "${regions[@]}" -o "$out.5q.tsv" "$FA"
    awk -F'\t' '!/^#/ && $20 != "." && $20 <= 5 { print $1 "\t" $2 "\t" $3 }' "$out.all.tsv" > "$out.5.bed"
    "$BIN" annotate --islands "$out.5.bed" --genome "$FA" -q -t "$THREADS" "${regions[@]}" \
        -o "$out.recipe.tsv"
    got="$(primary <(grep -v '^#' "$out.all.tsv")) $(primary "$out.3.bed") $(primary <(awk -F'\t' '$5 == "island"' "$out.5.tsv"))"
    if [ "$got" = "$want_all $want3 $want5" ]; then status=ok; else status="FAIL, want $want_all $want3 $want5"; fail=1; fi
    echo "$alg: all, N = 3, N = 5: $got ($status)"
    if cmp -s <(comparable "$out.5.tsv") <(comparable "$out.recipe.tsv"); then
        echo "$alg: $(grep -vc '^#' "$out.5.tsv") features equal to the recipe's"
    else
        echo "$alg: features DIFFER from the recipe's"
        fail=1
    fi
    if cmp -s "$out.5.tsv" "$out.5q.tsv"; then
        echo "$alg: the same file with -q"
    else
        echo "$alg: a DIFFERENT file with -q"
        fail=1
    fi
    sed "s/^ *WARN /$alg: /" "$out.3.log" "$out.5.log"
    rm "$out".all.tsv "$out".recipe.tsv "$out".5.tsv "$out".5q.tsv
done
exit $fail
