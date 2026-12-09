#!/usr/bin/env python3
"""Independent check of `cpgisle profile` TSV output (M5 validation).

Recomputes every window of one contig from the FASTA with plain Python
(definitions in DESIGN §11 / decisions 2026-12-08: windows [s, s+W) at
s = 0, step, ...; counts over ACGT; CpG = both bases inside; values other than
cpg_count are '.' when fewer than half the bases are ACGT; obs/exp = GGF
cpg * acgt / (c * g), 0 if c * g = 0) and compares the printed values.

Usage: check_profile.py FASTA CONTIG WINDOW STEP PROFILE.tsv
(the FASTA is uncompressed; --mask none, so lowercase counts as its base)
"""

import sys


def read_contig(path: str, name: str) -> bytes:
    chunks, on = [], False
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if on:
                    break
                on = line[1:].split()[0].decode() == name
            elif on:
                chunks.append(line.strip())
    seq = b"".join(chunks).upper()
    return bytes(b if b in b"ACGT" else ord("N") for b in seq)


def main() -> None:
    fasta, contig, window, step, tsv = sys.argv[1:]
    w, st = int(window), int(step)
    seq = read_contig(fasta, contig)
    expected = []
    for s in range(0, len(seq) - w + 1, st):
        win = seq[s : s + w]
        c, g = win.count(b"C"), win.count(b"G")
        acgt = c + g + win.count(b"A") + win.count(b"T")
        cpg = win.count(b"CG")  # non-overlapping by construction
        if 2 * acgt < w:
            gc = oe = dens = "."
        else:
            gc = f"{(c + g) / acgt:.4f}"
            oe = f"{(cpg * acgt / (c * g)) if c * g else 0.0:.4f}"
            dens = f"{cpg / acgt:.4f}"
        expected.append(f"{contig}\t{s}\t{s + w}\t{gc}\t{oe}\t{dens}\t{cpg}")
    got = [l.rstrip("\n") for l in open(tsv) if not l.startswith("#") and l.startswith(contig + "\t")]
    mismatches = [(e, g) for e, g in zip(expected, got) if e != g]
    print(f"{contig}: {len(seq)} bp, {len(expected)} windows expected, {len(got)} written, "
          f"{len(mismatches)} mismatches")
    for e, g in mismatches[:5]:
        print(f"  expected {e}\n  got      {g}")
    sys.exit(0 if len(expected) == len(got) and not mismatches else 1)


if __name__ == "__main__":
    main()
