#!/usr/bin/env python3
"""Generate the small synthetic FASTA fixtures in tests/data/.

Deterministic (fixed seeds). The generated files are committed; re-run this
script only when changing the fixtures, and update tests/data/README.md (also
written by this script) accordingly.

Background sequence: 40% GC with every CpG removed (C followed by G has the G
replaced by A), mimicking CpG depletion in vertebrate genomes.
Planted islands: A/C/G/T sampled with probabilities 0.15/0.35/0.35/0.15
(GC ~0.70, obs/exp ~1).

The `genome.*` files hold one sequence set in every input format (FASTA with
`.fai`, bgzip with `.fai`/`.gzi`, 2bit, bzip2, xz, zstd); their BGZF, `.gzi`,
`.fai` and 2bit encoders below are independent of the Rust readers.
Needs Python >= 3.14 (`compression.zstd`).

Usage: scripts/make_fixtures.py [OUTDIR]   (default: tests/data)
"""

import bz2
import gzip
import lzma
import random
import struct
import sys
import zlib
from compression import zstd
from pathlib import Path

LINE = 60


def background(rng: random.Random, n: int) -> str:
    seq = rng.choices("ACGT", weights=[0.3, 0.2, 0.2, 0.3], k=n)
    for i in range(1, n):
        if seq[i - 1] == "C" and seq[i] == "G":
            seq[i] = "A"
    return "".join(seq)


def island(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", weights=[0.15, 0.35, 0.35, 0.15], k=n))


def build(rng: random.Random, length: int, islands: list[tuple[int, int]]) -> str:
    """Background of `length` bp with islands planted at [start, end)."""
    parts, pos = [], 0
    for start, end in islands:
        parts.append(background(rng, start - pos))
        parts.append(island(rng, end - start))
        pos = end
    parts.append(background(rng, length - pos))
    seq = "".join(parts)
    assert len(seq) == length
    return seq


def record(name: str, seq: str, eol: str = "\n") -> str:
    lines = [f">{name}"] + [seq[i : i + LINE] for i in range(0, len(seq), LINE)]
    return eol.join(lines) + eol


def fai(records: list[tuple[str, str]], eol: str = "\n") -> str:
    """samtools-style .fai of `record(...)` texts concatenated in order."""
    lines, pos = [], 0
    for name, seq in records:
        text = record(name, seq, eol)
        header = len(f">{name}{eol}")
        width = LINE + len(eol)
        lines.append(f"{name.split()[0]}\t{len(seq)}\t{pos + header}\t{LINE}\t{width}\n")
        pos += len(text)
    return "".join(lines)


BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf(data: bytes, block: int) -> tuple[bytes, bytes]:
    """BGZF-compress `data` in blocks of `block` bytes; returns the file and
    its .gzi index (entry count, then (compressed, uncompressed) offsets of
    every block but the first, all little-endian u64)."""
    out, index = bytearray(), []
    for i in range(0, len(data), block):
        chunk = data[i : i + block]
        if i > 0:
            index.append((len(out), i))
        c = zlib.compressobj(9, zlib.DEFLATED, -15)
        payload = c.compress(chunk) + c.flush()
        size = 18 + len(payload) + 8
        out += b"\x1f\x8b\x08\x04" + b"\0\0\0\0" + b"\0\xff" + struct.pack("<H", 6)
        out += b"BC" + struct.pack("<HH", 2, size - 1) + payload
        out += struct.pack("<II", zlib.crc32(chunk), len(chunk))
    out += BGZF_EOF
    gzi = struct.pack("<Q", len(index)) + b"".join(struct.pack("<QQ", c, u) for c, u in index)
    return bytes(out), gzi


def twobit(records: list[tuple[str, str]]) -> bytes:
    """2bit version 0, little-endian (UCSC FAQ layout): N runs and
    lowercase runs become N and mask blocks."""

    def runs(seq: str, pred) -> list[tuple[int, int]]:
        out, i = [], 0
        while i < len(seq):
            if pred(seq[i]):
                j = i
                while j < len(seq) and pred(seq[j]):
                    j += 1
                out.append((i, j - i))
                i = j
            else:
                i += 1
        return out

    code = {"T": 0, "C": 1, "A": 2, "G": 3, "N": 0}
    recs = []
    for _, seq in records:
        r = bytearray(struct.pack("<I", len(seq)))
        for blocks in (runs(seq, lambda b: b in "Nn"), runs(seq, str.islower)):
            r += struct.pack("<I", len(blocks))
            r += b"".join(struct.pack("<I", s) for s, _ in blocks)
            r += b"".join(struct.pack("<I", n) for _, n in blocks)
        r += struct.pack("<I", 0)
        up = seq.upper()
        for i in range(0, len(up), 4):
            byte = 0
            for k, b in enumerate(up[i : i + 4].ljust(4, "T")):
                byte |= code[b] << (6 - 2 * k)
            r.append(byte)
        recs.append(bytes(r))
    names = [name.split()[0].encode() for name, _ in records]
    out = bytearray(struct.pack("<IIII", 0x1A412743, 0, len(records), 0))
    offset = 16 + sum(1 + len(n) + 4 for n in names)
    for n, r in zip(names, recs):
        out += bytes([len(n)]) + n + struct.pack("<I", offset)
        offset += len(r)
    for r in recs:
        out += r
    return bytes(out)


def main() -> None:
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "tests/data")
    out.mkdir(parents=True, exist_ok=True)
    notes = []

    # planted.fa — one contig, one planted island.
    rng = random.Random(1)
    seq = build(rng, 3000, [(1200, 1800)])
    (out / "planted.fa").write_text(record("planted", seq))
    (out / "planted.fa.gz").write_bytes(gzip.compress(record("planted", seq).encode(), mtime=0))
    notes.append("| `planted.fa` | `planted` 3000 bp; island planted at `[1200, 1800)` |")
    notes.append("| `planted.fa.gz` | gzip of `planted.fa` |")

    # all_n.fa — one contig of N only.
    (out / "all_n.fa").write_text(record("all_n", "N" * 500))
    notes.append("| `all_n.fa` | `all_n` 500 bp, all `N` |")

    # lowercase.fa — island soft-masked (lowercase), IUPAC codes in background.
    rng = random.Random(2)
    seq = list(build(rng, 3000, [(1200, 1800)]))
    for i in range(1200, 1800):
        seq[i] = seq[i].lower()
    for i, code in [(100, "R"), (101, "Y"), (500, "n"), (2500, "W"), (2501, "-")]:
        seq[i] = code
    (out / "lowercase.fa").write_text(record("lowercase", "".join(seq)))
    notes.append(
        "| `lowercase.fa` | `lowercase` 3000 bp; island at `[1200, 1800)` in lowercase "
        "(disappears with `--mask soft`); non-ACGT bytes `R` @100, `Y` @101, `n` @500, "
        "`W` @2500, `-` @2501 (all become `N`) |"
    )

    # crlf.fa — CRLF line endings, two records.
    rng = random.Random(3)
    text = record("crlf1", build(rng, 1000, [(300, 700)]), "\r\n")
    text += record("crlf2", build(rng, 400, []), "\r\n")
    (out / "crlf.fa").write_bytes(text.encode())
    notes.append(
        "| `crlf.fa` | CRLF line endings; `crlf1` 1000 bp with island at `[300, 700)`; "
        "`crlf2` 400 bp background |"
    )

    # multi.fa — several records, header descriptions, a short contig.
    rng = random.Random(4)
    text = record("chrA first contig with a description", build(rng, 2000, [(800, 1300)]))
    text += record("chrB", build(rng, 800, []))
    text += record("chrC", build(rng, 50, []))
    text += record("chrD", build(rng, 2500, [(300, 700), (1500, 1900)]))
    (out / "multi.fa").write_text(text)
    notes.append(
        "| `multi.fa` | `chrA` 2000 bp (header has a description), island `[800, 1300)`; "
        "`chrB` 800 bp background; `chrC` 50 bp background; "
        "`chrD` 2500 bp, islands `[300, 700)` and `[1500, 1900)` |"
    )

    # genome.* — one sequence set in every input format.
    rng = random.Random(5)
    masked = list(build(rng, 3000, [(1200, 1800), (2300, 2700)]))
    for i in range(1200, 1800):
        masked[i] = masked[i].lower()
    for i in range(400, 500):
        masked[i] = "N"
    genome = [
        ("g1 first contig", build(rng, 2600, [(500, 1100), (1600, 2100)])),
        ("g2", build(rng, 700, [])),
        ("empty", ""),
        ("masked", "".join(masked)),
        ("g3", build(rng, 1250, [(100, 600)])),
    ]
    text = "".join(record(n, s) for n, s in genome).encode()
    index = fai(genome)
    (out / "genome.fa").write_bytes(text)
    (out / "genome.fa.fai").write_text(index)
    gz, gzi = bgzf(text, 1000)
    (out / "genome.fa.gz").write_bytes(gz)
    (out / "genome.fa.gz.fai").write_text(index)
    (out / "genome.fa.gz.gzi").write_bytes(gzi)
    (out / "genome.2bit").write_bytes(twobit(genome))
    (out / "genome.fa.bz2").write_bytes(bz2.compress(text, 9))
    (out / "genome.fa.xz").write_bytes(lzma.compress(text, lzma.FORMAT_XZ))
    (out / "genome.fa.zst").write_bytes(zstd.compress(text))
    notes.append(
        "| `genome.fa` (+ `.fai`) | `g1` 2600 bp (header has a description), islands "
        "`[500, 1100)`, `[1600, 2100)`; `g2` 700 bp background; `empty` 0 bp; "
        "`masked` 3000 bp, N at `[400, 500)`, islands `[1200, 1800)` (lowercase) and "
        "`[2300, 2700)`; `g3` 1250 bp, island `[100, 600)` |"
    )
    notes.append(
        "| `genome.fa.gz` (+ `.fai`, `.gzi`) | bgzip of `genome.fa` (1000-byte blocks) |"
    )
    notes.append("| `genome.2bit` | `genome.fa` as 2bit (version 0, little-endian) |")
    notes.append("| `genome.fa.bz2`, `.xz`, `.zst` | `genome.fa` compressed with bzip2, xz, zstd |")

    readme = [
        "# Test fixtures",
        "",
        "Generated by `scripts/make_fixtures.py` (deterministic). Do not edit by hand.",
        "Coordinates are 0-based half-open. \"Island planted at\" is the region whose",
        "composition was drawn from the island distribution; detected island",
        "boundaries will differ slightly (e.g. `ucsc` islands start at a C and end at a G).",
        "",
        "Background: 40% GC, CpG-free. Islands: GC ~0.70, obs/exp ~1.",
        "",
        "| file | contents |",
        "|---|---|",
        *notes,
        "",
    ]
    (out / "README.md").write_text("\n".join(readme))


if __name__ == "__main__":
    main()
