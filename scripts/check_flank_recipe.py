#!/usr/bin/env python3
"""Independent re-implementation of the bedtools flank recipe (M4).

Reads DIR/hg38.sizes, DIR/islands.bed and cpgisle's --prefix output
DIR/cpgisle.{shores,shelves,opensea}.bed, rebuilds
    shores   = slop(W1)      | merge | subtract islands
    shelves  = slop(W1 + W2) | merge | subtract slop(W1)
    open sea = complement(slop(W1 + W2))
and compares them with cpgisle's output as merged intervals.

Usage: check_flank_recipe.py DIR SHORE_WIDTH SHELF_WIDTH
"""
import sys
from collections import defaultdict
d = sys.argv[1]; W1 = int(sys.argv[2]); W2 = int(sys.argv[3])
sizes = dict(l.split()[:2] for l in open(f"{d}/hg38.sizes"))
sizes = {k: int(v) for k, v in sizes.items()}
isl = defaultdict(list)
for l in open(f"{d}/islands.bed"):
    c, s, e = l.split()[:3]; isl[c].append((int(s), int(e)))
def merge(v):
    out = []
    for s, e in sorted(v):
        if s >= e: continue
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]
def subtract(a, b):  # both merged
    out = []; j = 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s: j += 1
        k = j; cur = s
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur: out.append((cur, b[k][0]))
            cur = max(cur, b[k][1]); k += 1
        if cur < e: out.append((cur, e))
    return out
def slop(v, w, n): return merge([(max(0, s - w), min(n, e + w)) for s, e in v])
rec = defaultdict(list)
for c, n in sizes.items():
    v = merge(isl.get(c, [])); s1 = slop(v, W1, n); s2 = slop(v, W1 + W2, n)
    rec["shores"] += [(c,) + x for x in subtract(s1, v)]
    rec["shelves"] += [(c,) + x for x in subtract(s2, s1)]
    rec["opensea"] += [(c,) + x for x in subtract([(0, n)] if n else [], s2)]
ok = True
for kind in ["shores", "shelves", "opensea"]:
    got = defaultdict(list)
    for l in open(f"{d}/cpgisle.{kind}.bed"):
        c, s, e = l.split()[:3]; got[c].append((int(s), int(e)))
    a = sorted((c,) + x for c in got for x in merge(got[c]))
    b = sorted(rec[kind])
    same = a == b; ok &= same
    print(f"{kind}: cpgisle {len(a)} merged intervals, recipe {len(b)}, "
          f"bp {sum(e - s for _, s, e in a)} vs {sum(e - s for _, s, e in b)}: {'identical' if same else 'DIFFERENT'}")
sys.exit(0 if ok else 1)
