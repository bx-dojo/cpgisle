#!/usr/bin/env python3
"""Synthetic genomes with planted CpG islands (M7 simulation harness).

Contigs alternate background and island stretches. Island lengths are drawn
from an island BED (e.g. the UCSC hg38 track) and background lengths from the
distances between consecutive islands of that BED (same primary contig), so
the spacing resembles the real genome. The truth (island intervals, 0-based
half-open) is written as BED. Two ways to make the bases:

- `markov PARAMS.toml`: two first-order Markov chains, the [island] and
  [background] tables of a cpgisle HMM parameter file (e.g. fitted by
  `cpgisle hmm-fit` on hg38); the chain continues across state switches.
  The data follow the HMM's own assumptions: an optimistic benchmark.
- `genome GENOME.fa` (with .fai): real sequence. Islands are the sequences of
  randomly chosen BED islands; background stretches are random N-free
  fragments of the primary contigs at least PAD bp away from every BED
  island. Background keeps the genome's heterogeneity (repeats, isochores);
  island boundaries are those of the BED's own method (a bias towards it).
  Lowercase is uppercased.

Usage: simulate_islands.py (markov PARAMS.toml | genome GENOME.fa) ISLANDS.bed
           OUT_PREFIX [--contigs 20] [--length 5000000] [--seed 1] [--pad 2000]
Writes OUT_PREFIX.fa, OUT_PREFIX.fa.fai, OUT_PREFIX.truth.bed.
"""

import argparse
import bisect
import random
import tomllib

BASES = "ACGT"
PRIMARY = [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]


def read_bed(path):
    """Intervals of the primary contigs, sorted per contig."""
    by = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom, s, e = line.split("\t")[:3]
            if chrom in PRIMARY:
                by.setdefault(chrom, []).append((int(s), int(e)))
    return {c: sorted(v) for c, v in by.items()}


def lengths(bed):
    """Island lengths and inter-island distances."""
    islands, gaps = [], []
    for iv in bed.values():
        islands.extend(e - s for s, e in iv)
        gaps.extend(b[0] - a[1] for a, b in zip(iv, iv[1:]) if b[0] > a[1])
    return islands, gaps


class Markov:
    """Bases from two first-order chains."""

    def __init__(self, params, rng):
        with open(params, "rb") as f:
            p = tomllib.load(f)
        self.chains = {True: self.cumulative(p["island"]), False: self.cumulative(p["background"])}
        self.rng = rng
        self.prev = rng.randrange(4)

    @staticmethod
    def cumulative(table):
        out = []
        for b in BASES:
            row = table[b]
            s = sum(row)
            c1 = row[0] / s
            c2 = c1 + row[1] / s
            out.append((c1, c2, c2 + row[2] / s))
        return out

    def stretch(self, island, n):
        chain, rnd, prev, out = self.chains[island], self.rng.random, self.prev, []
        for _ in range(n):
            c1, c2, c3 = chain[prev]
            r = rnd()
            prev = 0 if r < c1 else 1 if r < c2 else 2 if r < c3 else 3
            out.append(prev)
        self.prev = prev
        return "".join(BASES[b] for b in out)


class Genome:
    """Real island sequences and real island-free background."""

    def __init__(self, fasta, bed, pad, rng):
        self.f = open(fasta, "rb")
        self.fai = {}
        with open(fasta + ".fai") as f:
            for line in f:
                name, length, offset, lb, lw = line.split("\t")[:5]
                self.fai[name] = (int(length), int(offset), int(lb), int(lw))
        self.rng = rng
        self.islands = [(c, s, e) for c, iv in bed.items() for s, e in iv]
        # Background candidates: the gaps between padded islands.
        self.free = []
        for c in PRIMARY:
            if c not in self.fai:
                continue
            pos = 0
            for s, e in bed.get(c, []) + [(self.fai[c][0] + pad, 0)]:
                if s - pad > pos:
                    self.free.append((c, pos, s - pad))
                pos = max(pos, e + pad)
        self.cum = []
        total = 0
        for c, s, e in self.free:
            total += e - s
            self.cum.append(total)

    def fetch(self, chrom, start, end):
        length, offset, lb, lw = self.fai[chrom]
        pos = lambda b: offset + b // lb * lw + b % lb
        self.f.seek(pos(start))
        raw = self.f.read(pos(end) - pos(start))
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()

    def stretch(self, island, n):
        if island:
            c, s, e = self.rng.choice(self.islands)
            return self.fetch(c, s, e)
        for _ in range(1000):
            x = self.rng.randrange(self.cum[-1])
            c, s, e = self.free[bisect.bisect_right(self.cum, x)]
            if e - s < n:
                continue
            start = self.rng.randrange(s, e - n + 1)
            seq = self.fetch(c, start, start + n)
            if "N" not in seq:
                return seq
        raise SystemExit(f"no N-free island-free fragment of {n} bp found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["markov", "genome"])
    ap.add_argument("source", help="parameter file (markov) or FASTA with .fai (genome)")
    ap.add_argument("islands")
    ap.add_argument("out")
    ap.add_argument("--contigs", type=int, default=20)
    ap.add_argument("--length", type=int, default=5_000_000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--pad", type=int, default=2000)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    bed = read_bed(a.islands)
    isl_len, gap_len = lengths(bed)
    maker = Markov(a.source, rng) if a.mode == "markov" else Genome(a.source, bed, a.pad, rng)
    fai = []
    offset = 0
    with open(a.out + ".fa", "w") as fa, open(a.out + ".truth.bed", "w") as truth:
        for k in range(1, a.contigs + 1):
            name = f"sim{k}"
            parts = []
            pos = 0
            island = False
            while pos < a.length:
                if island:
                    # (genome mode: the length of the chosen real island)
                    seq = maker.stretch(True, rng.choice(isl_len))[: a.length - pos]
                    truth.write(f"{name}\t{pos}\t{pos + len(seq)}\n")
                else:
                    n = min(rng.choice(gap_len), a.length - pos)
                    seq = maker.stretch(False, n)
                parts.append(seq)
                pos += len(seq)
                island = not island
            text = "".join(parts)
            header = f">{name}\n"
            fa.write(header)
            offset += len(header)
            fai.append(f"{name}\t{len(text)}\t{offset}\t60\t61\n")
            for i in range(0, len(text), 60):
                line = text[i : i + 60] + "\n"
                fa.write(line)
                offset += len(line)
    with open(a.out + ".fa.fai", "w") as f:
        f.writelines(fai)


if __name__ == "__main__":
    main()
