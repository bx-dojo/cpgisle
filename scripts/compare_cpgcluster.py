#!/usr/bin/env python3
"""Compare cpgisle `detect cpgcluster -f tsv` output with CpGcluster.pl output.

CpGcluster.pl writes one table per chromosome (`<chrom>_p50_CpGcluster.txt`,
columns CGI From To Length Count OEratio %G+C PatDen PValue logPValue, 1-based
inclusive coordinates). Reports exact coordinate matches, CpG-count agreement
and p-value agreement (the oracle prints 3 significant digits).

Usage: compare_cpgcluster.py OURS.tsv CHROM=ORACLE.txt [CHROM=ORACLE.txt ...]
Standard library only.
"""

import sys


def main():
    ours = {}
    for line in open(sys.argv[1]):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        ours[(f[0], int(f[1]), int(f[2]))] = (int(f[9]), float(f[17]))
    theirs = {}
    for arg in sys.argv[2:]:
        chrom, path = arg.split("=", 1)
        for line in open(path):
            f = line.split("\t")
            if f[0].isdigit():
                theirs[(chrom, int(f[1]) - 1, int(f[2]))] = (int(f[4]), float(f[8]))
    chroms = sorted({k[0] for k in theirs})
    ours = {k: v for k, v in ours.items() if k[0] in chroms}
    print("| chrom | cpgisle | CpGcluster.pl | exact | only cpgisle | only CpGcluster.pl |")
    print("|---|---|---|---|---|---|")
    for c in chroms + ["**total**"]:
        o = {k for k in ours if c in (k[0], "**total**")}
        t = {k for k in theirs if c in (k[0], "**total**")}
        print(f"| {c} | {len(o)} | {len(t)} | {len(o & t)} | {len(o - t)} | {len(t - o)} |")
    both = set(ours) & set(theirs)
    counts = sum(ours[k][0] == theirs[k][0] for k in both)
    rel = sorted(abs(ours[k][1] - theirs[k][1]) / theirs[k][1] for k in both if theirs[k][1] > 0)
    print()
    print(f"CpG count identical: {counts}/{len(both)}")
    if rel:
        print(f"p-value relative difference: median {rel[len(rel) // 2]:.1e}, max {rel[-1]:.1e} "
              "(oracle prints 3 significant digits: rounding error up to 5e-3)")
    for label, keys in [("only cpgisle", sorted(set(ours) - set(theirs))),
                        ("only CpGcluster.pl", sorted(set(theirs) - set(ours)))]:
        for k in keys[:10]:
            print(f"  {label}: {k}")


if __name__ == "__main__":
    main()
