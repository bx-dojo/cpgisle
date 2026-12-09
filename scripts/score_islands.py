#!/usr/bin/env python3
"""Compare predicted islands with true (or reference) islands (M7).

Per base: sensitivity TP/(TP+FN), specificity TN/(TN+FP), precision
TP/(TP+FP), F1 and the Matthews correlation coefficient, over every base of
the contigs in SIZES. Per island: recall = true islands overlapped by a
prediction, precision = predictions overlapping a true island.

Usage: score_islands.py SIZES TRUTH.bed PRED.bed [LABEL]
SIZES: `name length` per line (a .fai works). BED: first three columns; `#`,
`track` and `browser` lines are skipped; overlapping intervals are united.
Prints one markdown table row:
| label | sens | spec | prec | F1 | MCC | island recall | island precision | islands |
"""

import math
import sys
from collections import defaultdict


def read_bed(path, keep):
    by = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c, s, e = line.split("\t")[:3]
            if c in keep:
                by[c].append((int(s), int(e)))
    return {c: sorted(v) for c, v in by.items()}


def union(iv):
    out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap(a, b):
    """Bases in both unions (two-pointer sweep)."""
    i = j = total = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo < hi:
            total += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def hits(a, b):
    """Intervals of `a` that overlap some interval of `b` (both sorted)."""
    j = n = 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][1] > s:
                n += 1
                break
            k += 1
    return n


def main():
    sizes_path, truth_path, pred_path = sys.argv[1:4]
    label = sys.argv[4] if len(sys.argv) > 4 else pred_path
    sizes = {}
    with open(sizes_path) as f:
        for line in f:
            name, length = line.split()[:2]
            sizes[name] = int(length)
    truth = read_bed(truth_path, sizes)
    pred = read_bed(pred_path, sizes)
    tp = fp = fn = 0
    t_hit = p_hit = t_n = p_n = 0
    for c in sizes:
        t, p = truth.get(c, []), pred.get(c, [])
        tu, pu = union(t), union(p)
        both = overlap(tu, pu)
        tb, pb = sum(e - s for s, e in tu), sum(e - s for s, e in pu)
        tp += both
        fn += tb - both
        fp += pb - both
        t_hit += hits(t, pu)
        p_hit += hits(p, tu)
        t_n += len(t)
        p_n += len(p)
    tn = sum(sizes.values()) - tp - fp - fn
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    prec = tp / (tp + fp) if tp + fp else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if tp else 0.0
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = (tp * tn - fp * fn) / den if den else 0.0
    rec_i = t_hit / t_n if t_n else float("nan")
    prec_i = p_hit / p_n if p_n else float("nan")
    print(
        f"| {label} | {sens:.4f} | {spec:.6f} | {prec:.4f} | {f1:.4f} | {mcc:.4f} "
        f"| {rec_i:.4f} | {prec_i:.4f} | {p_n} |"
    )


if __name__ == "__main__":
    main()
