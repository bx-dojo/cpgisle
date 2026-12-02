#!/usr/bin/env python3
"""Compare two sets of regions (BED, 0-based half-open; first 3 columns used).

Prints one Markdown table row:
| label | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
"A hit by B" = share of A regions overlapping at least one B region.
Lines starting with '#', 'track' or 'browser' are skipped. Standard library only.

Usage: compare_regions.py LABEL A.bed B.bed [--header]
"""

import sys
from bisect import bisect_left
from collections import defaultdict


def read(path):
    out = defaultdict(list)
    for line in open(path):
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        f = line.split("\t")
        out[f[0]].append((int(f[1]), int(f[2])))
    for v in out.values():
        v.sort()
    return out


def hits(a, b):
    """Number of regions in a that overlap some region in b."""
    n = 0
    for chrom, regs in a.items():
        other = b.get(chrom, [])
        ends = []
        for s, e in other:  # running max end, for overlap queries
            ends.append(max(e, ends[-1]) if ends else e)
        starts = [s for s, _ in other]
        for s, e in regs:
            i = bisect_left(starts, e) - 1  # last region starting before e
            n += i >= 0 and ends[i] > s
    return n


def merged(regs):
    out = []
    for s, e in regs:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def bp_jaccard(a, b):
    inter = union = 0
    for chrom in set(a) | set(b):
        x, y = merged(a.get(chrom, [])), merged(b.get(chrom, []))
        sx = sum(e - s for s, e in x)
        sy = sum(e - s for s, e in y)
        i = j = 0
        both = 0
        while i < len(x) and j < len(y):
            lo, hi = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            both += max(0, hi - lo)
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        inter += both
        union += sx + sy - both
    return inter / union if union else 1.0


def main():
    label, pa, pb = sys.argv[1:4]
    if "--header" in sys.argv:
        print("| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |")
        print("|---|---|---|---|---|---|---|")
    a, b = read(pa), read(pb)
    na = sum(map(len, a.values()))
    nb = sum(map(len, b.values()))
    exact = sum(len(set(a[c]) & set(b.get(c, []))) for c in a)
    pct = lambda k, n: f"{100 * k / n:.1f}%" if n else "-"
    print(f"| {label} | {na} | {nb} | {exact} | {pct(hits(a, b), na)} | "
          f"{pct(hits(b, a), nb)} | {bp_jaccard(a, b):.3f} |")


if __name__ == "__main__":
    main()
