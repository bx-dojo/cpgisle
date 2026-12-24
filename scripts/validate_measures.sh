#!/usr/bin/env bash
# M10 acceptance: `--measures kmer,flank` on whole hg38 against the tables of
# our Python prototype (cpgisle-analyses scripts/measures/measures.py), for
# every island on the primary chromosomes; and the default output unchanged
# by the option.
#
# Prerequisites: scripts/fetch_validation_data.sh genome, an index of it
# (validation/formats/hg38.fa + .fai, made by scripts/validate_formats.sh),
# and the prototype's tables kmer_k16.tsv and seq.tsv in MEASURES.
# Usage: [MEASURES=DIR] [THREADS=16] scripts/validate_measures.sh [ALGORITHM...]
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
FASTA="${FASTA:-$ROOT/validation/formats/hg38.fa}"
MEASURES="${MEASURES:-$ROOT/../cpgisle-analyses/work/measures/hg38}"
THREADS="${THREADS:-16}"
WORK="$ROOT/validation/measures"
[ $# -gt 0 ] || set -- ucsc ggf takai-jones cpgcluster hmm
for f in "$FASTA" "$MEASURES/kmer_k16.tsv" "$MEASURES/seq.tsv"; do
    [ -s "$f" ] || { echo "missing $f (see the header of $0)" >&2; exit 2; }
done

cargo build --release --quiet --manifest-path "$ROOT/Cargo.toml"
BIN="$ROOT/target/release/cpgisle"
mkdir -p "$WORK"

for alg in "$@"; do
    /usr/bin/time -f "%e %M" -o "$WORK/$alg.time" "$BIN" detect "$alg" -t "$THREADS" -v \
        --measures kmer,flank --kmer-exclude-regex '_(alt|fix|hap\d*)$' \
        -f ndjson -o "$WORK/$alg.ndjson" "$FASTA" 2> "$WORK/$alg.log"
    "$BIN" detect "$alg" -t "$THREADS" -q -f ndjson -o "$WORK/$alg.plain.ndjson" "$FASTA"
    if ! cmp -s "$WORK/$alg.plain.ndjson" \
        <(sed -E 's/,"kmer_copies":[^,}]*,"flank_contrast":[^,}]*\}$/}/' "$WORK/$alg.ndjson"); then
        echo "$alg: the other columns differ from a run without --measures"; exit 1
    fi
done

python3 -I - "$MEASURES" "$WORK" "$@" <<'PY'
"""Compare each island's measures with the prototype's, printed with %.6g."""
import json, re, sys

measures, work, algorithms = sys.argv[1], sys.argv[2], sys.argv[3:]


def table(path, column):
    """{run: {(chrom, start, end): text}} of one column of a prototype table."""
    out, col = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith("##"):
                continue
            p = line.rstrip("\n").split("\t")
            if col is None:
                col = p.index(column)
                continue
            out.setdefault(p[0].removeprefix("cpgisle.").replace("_", "-"), {})[
                p[1], int(p[2]), int(p[3])] = p[col]
    return out


want = {"kmer_copies": table(f"{measures}/kmer_k16.tsv", "kmer_med"),
        "flank_contrast": table(f"{measures}/seq.tsv", "flank_cpg_lr")}
bad = 0
print("| detector | islands compared | `kmer_copies` equal | `flank_contrast` equal | wall time, peak RSS |")
print("|---|---:|---:|---:|---:|")
for alg in algorithms:
    got = {}
    with open(f"{work}/{alg}.ndjson") as f:
        for line in f:
            d = json.loads(line)
            if re.fullmatch(r"chr([0-9]+|X|Y|M)", d["chrom"]):
                got[d["chrom"], d["start"], d["end"]] = d
    cells = []
    for key, tables in want.items():
        ref = tables[alg]
        common = [k for k in got if k in ref]
        if len(common) != len(ref) or len(common) < len(got) and any(
                k not in ref and k[0] != "chrM" for k in got):
            print(f"{alg}: island sets differ ({len(got)} here, {len(ref)} there)", file=sys.stderr)
            bad += 1
        equal = 0
        for k in common:
            x = got[k][key]
            text = "nan" if x is None else f"{x:.6g}"
            if text == ref[k]:
                equal += 1
            elif bad < 20:
                bad += 1
                print(f"{alg} {k} {key}: {text}, prototype {ref[k]}", file=sys.stderr)
        cells.append((len(common), equal))
    secs, kb = open(f"{work}/{alg}.time").read().split()
    print(f"| `{alg}` | {cells[0][0]} | {cells[0][1]} | {cells[1][1]} | {secs} s, {int(kb) / 1048576:.1f} GiB |")
sys.exit(1 if bad else 0)
PY
for alg in "$@"; do
    echo "$alg: $(sed -n 's/.*\(k-mer copy numbers\)/\1/p' "$WORK/$alg.log")"
    rm "$WORK/$alg.plain.ndjson"
done
