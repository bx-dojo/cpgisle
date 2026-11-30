#!/usr/bin/env python3
"""Compare cpgisle `-f ucsc` output with a UCSC cpgIslandExt-style table.

Reports, per chromosome and in total:
  - exact coordinate matches,
  - reciprocal-overlap matches (overlap / length >= R for both islands),
    in both directions,
  - for exact matches, how many rows agree column by column,
  - a sample of unmatched islands on each side.

Usage: compare_islands.py OURS THEIRS CHROM[,CHROM...]|all [--ro 0.9] [--show 10] [--summary]
`all` compares every chromosome present in either file.
THEIRS may be gzip-compressed. Standard library only.
"""

import argparse
import gzip
from bisect import bisect_left
from collections import defaultdict

COLS = ["bin", "chrom", "start", "end", "name", "length", "cpgNum", "gcNum", "perCpg", "perGc", "obsExp"]


def load(path, chroms):
    opener = gzip.open if path.endswith(".gz") else open
    rows = defaultdict(list)
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or (chroms is not None and f[1] not in chroms):
                continue
            rows[f[1]].append(f)
    for c in rows:
        rows[c].sort(key=lambda r: (int(r[2]), int(r[3])))
    return rows


def ro_matched(a, b, ro):
    """Indices of islands in `a` that have a partner in `b` with reciprocal overlap >= ro."""
    starts = [int(r[2]) for r in b]
    max_len = max((int(r[3]) - int(r[2]) for r in b), default=0)
    hit = set()
    for i, r in enumerate(a):
        s, e = int(r[2]), int(r[3])
        j = bisect_left(starts, s - max_len)
        while j < len(b) and int(b[j][2]) < e:
            bs, be = int(b[j][2]), int(b[j][3])
            ov = min(e, be) - max(s, bs)
            if ov > 0 and ov >= ro * (e - s) and ov >= ro * (be - bs):
                hit.add(i)
                break
            j += 1
    return hit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ours")
    ap.add_argument("theirs")
    ap.add_argument("chroms")
    ap.add_argument("--ro", type=float, default=0.9)
    ap.add_argument("--show", type=int, default=10)
    ap.add_argument("--summary", action="store_true", help="omit per-chromosome rows")
    a = ap.parse_args()
    if a.chroms == "all":
        ours, theirs = load(a.ours, None), load(a.theirs, None)
        chroms = sorted(set(ours) | set(theirs), key=chrom_key)
    else:
        chroms = a.chroms.split(",")
        ours, theirs = load(a.ours, set(chroms)), load(a.theirs, set(chroms))

    tot = defaultdict(int)
    col_diff = defaultdict(int)
    col_examples = defaultdict(list)
    only_ours, only_theirs = [], []
    print(f"| chrom | ours | UCSC | exact | ours→UCSC RO≥{a.ro} | UCSC→ours RO≥{a.ro} |")
    print("|---|---|---|---|---|---|")
    for c in chroms:
        o, t = ours.get(c, []), theirs.get(c, [])
        tkeys = {(r[2], r[3]): r for r in t}
        okeys = {(r[2], r[3]) for r in o}
        exact = [(r, tkeys[(r[2], r[3])]) for r in o if (r[2], r[3]) in tkeys]
        for ro_, rt_ in exact:
            for k, name in enumerate(COLS):
                if ro_[k] != rt_[k]:
                    col_diff[name] += 1
                    if len(col_examples[name]) < 5:
                        col_examples[name].append((c, ro_[2], ro_[3], ro_[k], rt_[k]))
        o_hit, t_hit = ro_matched(o, t, a.ro), ro_matched(t, o, a.ro)
        only_ours += [r for r in o if (r[2], r[3]) not in tkeys]
        only_theirs += [r for r in t if (r[2], r[3]) not in okeys]
        if not a.summary:
            print(f"| {c} | {len(o)} | {len(t)} | {len(exact)} | {len(o_hit)} ({pct(len(o_hit), len(o))}) "
                  f"| {len(t_hit)} ({pct(len(t_hit), len(t))}) |")
        for k, v in [("ours", len(o)), ("theirs", len(t)), ("exact", len(exact)),
                     ("o_hit", len(o_hit)), ("t_hit", len(t_hit))]:
            tot[k] += v
    print(f"| **total** | {tot['ours']} | {tot['theirs']} | {tot['exact']} "
          f"| {tot['o_hit']} ({pct(tot['o_hit'], tot['ours'])}) "
          f"| {tot['t_hit']} ({pct(tot['t_hit'], tot['theirs'])}) |")
    print()
    print(f"Exact coordinate matches: {pct(tot['exact'], tot['theirs'])} of UCSC islands, "
          f"{pct(tot['exact'], tot['ours'])} of ours.")
    print()
    if tot["exact"]:
        print("Column agreement on exact matches:")
        for name in COLS:
            if name in ("chrom", "start", "end"):
                continue
            n = col_diff.get(name, 0)
            line = f"  {name:7s} {tot['exact'] - n}/{tot['exact']} identical"
            if n:
                line += "   e.g. (chrom, start, end, ours, UCSC): " + "; ".join(map(str, col_examples[name][:3]))
            print(line)
        print()
    for label, rows in [("only in cpgisle", only_ours), ("only in UCSC", only_theirs)]:
        print(f"{label} (exact coordinates): {len(rows)}")
        for r in rows[: a.show]:
            print("  " + "\t".join(r))
    print()


def chrom_key(c):
    """chr1..chr22, chrX, chrY, chrM first, then everything else alphabetically."""
    base = c[3:] if c.startswith("chr") else c
    if base.isdigit():
        return (0, int(base), "")
    order = {"X": 23, "Y": 24, "M": 25}
    if base in order:
        return (0, order[base], "")
    return (1, 0, c)


def pct(x, n):
    return f"{100 * x / n:.2f}%" if n else "n/a"


if __name__ == "__main__":
    main()
