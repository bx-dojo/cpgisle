#!/usr/bin/env bash
# Download external validation data into validation/ (gitignored).
#
#   hg38 chr21, chr22 (UCSC soft-masked FASTA: lowercase = RepeatMasker + TRF)
#   cpgIslandExt          (UCSC CpG islands on hard-masked sequence)
#   cpgIslandExtUnmasked  (UCSC CpG islands on unmasked sequence)
#
# Usage: scripts/fetch_validation_data.sh [CHROM...|genome]   (default: chr21 chr22)
#        `genome` downloads the whole soft-masked assembly hg38.fa.gz (~1 GB).
set -euo pipefail

BASE=https://hgdownload.soe.ucsc.edu/goldenPath/hg38
OUT="$(cd "$(dirname "$0")/.." && pwd)/validation/hg38"
mkdir -p "$OUT"
chroms=("$@")
[ ${#chroms[@]} -eq 0 ] && chroms=(chr21 chr22)

fetch() { # url dest
    if [ -s "$2" ]; then echo "have $(basename "$2")"; return; fi
    echo "fetch $1"
    curl -fsSL --retry 3 -o "$2.part" "$1"
    mv "$2.part" "$2"
}

for c in "${chroms[@]}"; do
    if [ "$c" = genome ]; then
        fetch "$BASE/bigZips/hg38.fa.gz" "$OUT/hg38.fa.gz"
    else
        fetch "$BASE/chromosomes/$c.fa.gz" "$OUT/$c.fa.gz"
    fi
done
for t in cpgIslandExt cpgIslandExtUnmasked; do
    fetch "$BASE/database/$t.txt.gz" "$OUT/$t.txt.gz"
    fetch "$BASE/database/$t.sql" "$OUT/$t.sql"
done
echo "done: $OUT"
