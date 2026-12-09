//! Random access to FASTA through a `.fai` index (DESIGN §9, §8.2): plain
//! FASTA, or bgzip-compressed FASTA with a `.gzi` index as well.
//!
//! A `.fai` line is `name length offset line_bases line_width`: the sequence
//! starts at byte `offset` (of the uncompressed data) and every line but the
//! last holds `line_bases` bases plus a `\n` or `\r\n` terminator. Reading a
//! contig checks that layout byte by byte (the line before ends at `offset`,
//! every full line ends in its terminator, no `>` inside, and the record
//! ends where the index says), so an index that no longer matches its FASTA
//! file is an error instead of a silently wrong sequence.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use noodles_bgzf::{self as bgzf, gzi};

use cpgisle_core::seq::{MaskPolicy, NormalizeReport, normalize};

use super::{Contig, ContigInfo, RandomAccess, RawContig, load_pieces};
use crate::error::IoError;

/// One `.fai` record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Entry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

/// A FASTA file with a `.fai` index (and a `.gzi` index if bgzip-compressed).
#[derive(Debug)]
pub struct IndexedFasta {
    input: String,
    path: PathBuf,
    fai: String,
    contigs: Vec<ContigInfo>,
    entries: Vec<Entry>,
    gzi: Option<gzi::Index>,
}

impl IndexedFasta {
    /// Open plain FASTA `path` with its index `fai`.
    ///
    /// # Errors
    /// If the index cannot be read or is malformed.
    pub fn open(path: &Path, fai: &Path) -> Result<Self, IoError> {
        Self::open_with(path, fai, None)
    }

    /// Open bgzip-compressed FASTA `path` with its indexes `fai` and `gzi`.
    ///
    /// # Errors
    /// If an index cannot be read or is malformed.
    pub fn open_bgzf(path: &Path, fai: &Path, gzi: &Path) -> Result<Self, IoError> {
        let index = gzi::fs::read(gzi).map_err(|e| IoError::Parse {
            input: gzi.display().to_string(),
            msg: format!("cannot read .gzi index: {e}"),
        })?;
        Self::open_with(path, fai, Some(index))
    }

    fn open_with(path: &Path, fai: &Path, gzi: Option<gzi::Index>) -> Result<Self, IoError> {
        let fai_name = fai.display().to_string();
        let file = File::open(fai).map_err(|source| IoError::Open {
            path: fai_name.clone(),
            source,
        })?;
        let (contigs, entries) = parse_fai(BufReader::new(file)).map_err(|msg| IoError::Parse {
            input: fai_name.clone(),
            msg,
        })?;
        Ok(Self {
            input: path.display().to_string(),
            path: path.to_owned(),
            fai: fai_name,
            contigs,
            entries,
            gzi,
        })
    }

    /// A reader of the (uncompressed) file positioned at byte `start`.
    fn reader_at(&self, start: u64) -> io::Result<Box<dyn Read>> {
        let file = File::open(&self.path)?;
        Ok(match &self.gzi {
            None => {
                let mut f = file;
                f.seek(SeekFrom::Start(start))?;
                Box::new(f)
            }
            Some(index) => {
                let mut r = bgzf::io::IndexedReader::new(file, index.clone());
                r.seek(SeekFrom::Start(start))?;
                Box::new(r)
            }
        })
    }

    /// Fill `out` with bases `[start, start + out.len())` of contig `i`,
    /// checking the line layout of the bytes they come from: the byte before
    /// the first base (for the first piece), every line terminator, and the
    /// end of the record (for the last piece). The bytes are read in blocks
    /// of whole lines, so no second copy of the piece is held, and each block
    /// is normalized (with `mask`) while it is in cache.
    fn fill(
        &self,
        i: usize,
        start: u64,
        out: &mut [u8],
        mask: Option<MaskPolicy>,
    ) -> Result<NormalizeReport, IoError> {
        const BLOCK_BYTES: u64 = 1 << 20;
        let (info, e) = (&self.contigs[i], &self.entries[i]);
        let mismatch = |why: &str| IoError::Parse {
            input: self.input.clone(),
            msg: format!(
                "sequence {} does not match the index {} ({why}); rebuild the index (samtools faidx)",
                info.name, self.fai
            ),
        };
        let read_error = |err: io::Error| {
            if err.kind() == io::ErrorKind::UnexpectedEof {
                mismatch("the file ends early")
            } else {
                IoError::Parse {
                    input: self.input.clone(),
                    msg: format!("reading sequence {}: {err}", info.name),
                }
            }
        };
        let end = start + out.len() as u64;
        let (lb, lw) = (e.line_bases, e.line_width);
        // Byte of base b (for b = len: the end of the record's last line).
        let pos = |b: u64| e.offset + b / lb * lw + b % lb;
        let first = start == 0;
        let mut reader = self
            .reader_at(pos(start) - u64::from(first))
            .map_err(read_error)?;
        if first {
            let mut before = [0u8; 1];
            reader.read_exact(&mut before).map_err(read_error)?;
            if before[0] != b'\n' {
                return Err(mismatch(
                    "the sequence does not start at the indexed offset",
                ));
            }
        }
        let lines_per_block = (BLOCK_BYTES / lw).max(1);
        let mut report = NormalizeReport::default();
        let mut buf = Vec::new();
        let (mut b, mut written) = (start, 0usize);
        while b < end {
            // Up to the end of a block of whole lines (or of the piece).
            let next = end.min((b / lb + lines_per_block) * lb);
            let n = usize::try_from(next - b).unwrap_or(usize::MAX);
            buf.resize(usize::try_from(pos(next) - pos(b)).unwrap_or(usize::MAX), 0);
            reader.read_exact(&mut buf).map_err(read_error)?;
            let block = &mut out[written..written + n];
            unwrap_lines(e, &buf, b % lb, block).map_err(mismatch)?;
            if let Some(m) = mask {
                report.merge(&normalize(block, m));
            }
            (b, written) = (next, written + n);
        }
        if end == e.len {
            // The record must end here: a line break after a partial last
            // line, and the next record (or a blank line, or the end of the
            // file) after a full one.
            let mut byte = [0u8; 1];
            let next = loop {
                match reader.read(&mut byte) {
                    Ok(0) => break None,
                    Ok(_) => break Some(byte[0]),
                    Err(err) if err.kind() == io::ErrorKind::Interrupted => {}
                    Err(err) => return Err(read_error(err)),
                }
            };
            let ok = match next {
                None | Some(b'\n' | b'\r') => true,
                Some(b'>') => e.len % lb == 0,
                Some(_) => false,
            };
            if !ok {
                return Err(mismatch("the sequence continues past its indexed length"));
            }
        }
        Ok(report)
    }

    /// Contig `i`, read in pieces of `chunk_size` bases in parallel and
    /// normalized if `mask` is given.
    fn load(&self, i: usize, chunk_size: u64, mask: Option<MaskPolicy>) -> Result<Contig, IoError> {
        let info = &self.contigs[i];
        let len = usize::try_from(info.len).map_err(|_| IoError::Parse {
            input: self.input.clone(),
            msg: format!("sequence {} is too long for this platform", info.name),
        })?;
        let (seq, report) =
            load_pieces(len, chunk_size, |start, out| self.fill(i, start, out, mask))?;
        Ok(Contig {
            name: info.name.clone(),
            seq,
            report,
        })
    }
}

/// Parse a `.fai` index.
fn parse_fai(input: impl BufRead) -> Result<(Vec<ContigInfo>, Vec<Entry>), String> {
    let mut contigs = Vec::new();
    let mut entries = Vec::new();
    for (i, line) in input.lines().enumerate() {
        let line = line.map_err(|e| e.to_string())?;
        let line_no = i + 1;
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        match fields.len() {
            5 => {}
            6 => {
                return Err(format!(
                    "line {line_no}: a FASTQ index (6 columns), expected FASTA"
                ));
            }
            n => {
                return Err(format!(
                    "line {line_no}: expected 5 tab-separated columns, found {n}"
                ));
            }
        }
        let num = |k: usize, what: &str| {
            fields[k]
                .parse::<u64>()
                .map_err(|_| format!("line {line_no}: {what} '{}' is not a number", fields[k]))
        };
        let e = Entry {
            len: num(1, "length")?,
            offset: num(2, "offset")?,
            line_bases: num(3, "line bases")?,
            line_width: num(4, "line width")?,
        };
        let terminator = e.line_width.checked_sub(e.line_bases);
        if e.len > 0 && (e.line_bases == 0 || !matches!(terminator, Some(1 | 2)) || e.offset == 0) {
            return Err(format!(
                "line {line_no}: inconsistent line layout (bases {}, width {}, offset {})",
                e.line_bases, e.line_width, e.offset
            ));
        }
        if fields[0].is_empty() {
            return Err(format!("line {line_no}: empty sequence name"));
        }
        contigs.push(ContigInfo {
            name: fields[0].to_owned(),
            len: e.len,
        });
        entries.push(e);
    }
    Ok((contigs, entries))
}

/// Copy the bases of `raw` into `out`, removing line terminators and
/// checking the layout of `e`: `raw` starts at column `col` of a line, every
/// line holds `line_bases` bases (no terminator or `>` among them), and every
/// full line ends in `\n` or `\r\n`.
fn unwrap_lines(e: &Entry, raw: &[u8], col: u64, out: &mut [u8]) -> Result<(), &'static str> {
    let lb = usize::try_from(e.line_bases).unwrap_or(usize::MAX);
    let term = usize::try_from(e.line_width - e.line_bases).unwrap_or(usize::MAX);
    let is_base = |b: &u8| !matches!(b, b'\n' | b'\r' | b'>');
    let mut col = usize::try_from(col).unwrap_or(usize::MAX);
    let (mut read, mut write) = (0, 0);
    while write < out.len() {
        let n = (lb - col).min(out.len() - write);
        let bases = &raw[read..read + n];
        if !bases.iter().all(is_base) {
            return Err("a line is shorter than the index says");
        }
        out[write..write + n].copy_from_slice(bases);
        (read, write, col) = (read + n, write + n, col + n);
        if col == lb {
            let t = &raw[read..read + term];
            if t != b"\n" && t != b"\r\n" {
                return Err("a line is longer than the index says");
            }
            read += term;
            col = 0;
        }
    }
    debug_assert_eq!(read, raw.len());
    Ok(())
}

impl RandomAccess for IndexedFasta {
    fn input(&self) -> &str {
        &self.input
    }

    fn kind(&self) -> &'static str {
        if self.gzi.is_some() {
            "bgzip FASTA with .fai/.gzi index"
        } else {
            "FASTA with .fai index"
        }
    }

    fn contigs(&self) -> &[ContigInfo] {
        &self.contigs
    }

    fn read(&self, i: usize) -> Result<RawContig, IoError> {
        let Contig { name, seq, .. } = self.load(i, 0, None)?;
        Ok(RawContig { name, seq })
    }

    fn read_normalized(
        &self,
        i: usize,
        mask: MaskPolicy,
        chunk_size: u64,
    ) -> Result<Contig, IoError> {
        self.load(i, chunk_size, Some(mask))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::fmt::Write as _;
    use std::io::Write;

    /// FASTA text and its `.fai` index for `records`, wrapped at `width`.
    pub(crate) fn fasta_and_fai(
        records: &[(&str, &[u8])],
        width: usize,
        crlf: bool,
    ) -> (Vec<u8>, String) {
        let eol: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let mut fa = Vec::new();
        let mut fai = String::new();
        for (name, seq) in records {
            fa.extend_from_slice(format!(">{name} description").as_bytes());
            fa.extend_from_slice(eol);
            let offset = fa.len();
            for line in seq.chunks(width) {
                fa.extend_from_slice(line);
                fa.extend_from_slice(eol);
            }
            writeln!(
                fai,
                "{name}\t{}\t{offset}\t{width}\t{}",
                seq.len(),
                width + eol.len()
            )
            .unwrap();
        }
        (fa, fai)
    }

    fn temp(bytes: &[u8]) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(bytes).unwrap();
        f
    }

    fn read_all(fa: &[u8], fai: &str) -> Result<Vec<RawContig>, IoError> {
        let (fa, fai) = (temp(fa), temp(fai.as_bytes()));
        let f = IndexedFasta::open(fa.path(), fai.path())?;
        let whole: Result<Vec<RawContig>, IoError> =
            (0..f.contigs().len()).map(|i| f.read(i)).collect();
        // Reading in pieces gives the same sequences, or the same error.
        for chunk in [1, 4, 5, 8] {
            for i in 0..f.contigs().len() {
                let pieces = f.read_normalized(i, MaskPolicy::Ignore, chunk);
                match (&whole, pieces) {
                    (Ok(w), Ok(c)) => assert_eq!(c, w[i].clone().normalize(MaskPolicy::Ignore)),
                    (Err(_), _) | (_, Err(_)) => {}
                }
            }
        }
        let errors: Vec<String> = (0..f.contigs().len())
            .filter_map(|i| f.read_normalized(i, MaskPolicy::Ignore, 4).err())
            .map(|e| e.to_string())
            .collect();
        if let Err(e) = &whole {
            assert!(
                errors
                    .iter()
                    .any(|c| c.split(" (").nth(1) == e.to_string().split(" (").nth(1)),
                "chunked reading reports {errors:?}, whole reading {e}"
            );
        } else {
            assert_eq!(errors, Vec::<String>::new());
        }
        whole
    }

    const RECORDS: [(&str, &[u8]); 4] = [
        ("chr1", b"ACGTACGTACGTAC"),
        ("full", b"ACGTACGTACGT"),
        ("empty", b""),
        ("short", b"acgNN"),
    ];

    #[test]
    fn reads_every_layout() {
        for width in [1, 4, 5, 60] {
            for crlf in [false, true] {
                let (fa, fai) = fasta_and_fai(&RECORDS, width, crlf);
                let got = read_all(&fa, &fai).unwrap();
                for ((name, seq), raw) in RECORDS.iter().zip(&got) {
                    assert_eq!((raw.name.as_str(), &raw.seq[..]), (*name, *seq), "w{width}");
                }
            }
        }
    }

    #[test]
    fn reads_records_longer_than_a_block() {
        // ~2.4 MB of file per record: several 1 MiB read blocks per piece.
        let seq: Vec<u8> = b"ACGTNacgtn"
            .iter()
            .cycle()
            .take(1_200_001)
            .copied()
            .collect();
        let records = [("long", &seq[..]), ("tail", &b"ACG"[..])];
        for (width, crlf) in [(1, false), (7, true)] {
            let (fa, fai) = fasta_and_fai(&records, width, crlf);
            let (fa, fai) = (temp(&fa), temp(fai.as_bytes()));
            let f = IndexedFasta::open(fa.path(), fai.path()).unwrap();
            assert_eq!(f.read(0).unwrap().seq, seq);
            assert_eq!(f.read(1).unwrap().seq, b"ACG");
            let want = f.read(0).unwrap().normalize(MaskPolicy::SoftToN);
            for chunk in [300_001, 1_000_000] {
                assert_eq!(
                    f.read_normalized(0, MaskPolicy::SoftToN, chunk).unwrap(),
                    want
                );
            }
        }
    }

    #[test]
    fn stale_index_is_an_error() {
        let (fa, fai) = fasta_and_fai(&RECORDS, 4, false);
        // Sequence edited after indexing: one base longer, one shorter.
        let longer = String::from_utf8(fa.clone())
            .unwrap()
            .replacen("AC\n>full", "ACG\n>full", 1);
        let shorter = String::from_utf8(fa.clone())
            .unwrap()
            .replacen("ACGT\nAC\n", "ACGT\nA\n", 1);
        let rewrapped = String::from_utf8(fa.clone()).unwrap().replacen(
            "ACGT\nACGT\nACGT\nAC",
            "ACGTAC\nGTACGT\nAC",
            1,
        );
        for (text, why) in [
            (longer.as_bytes(), "continues past"),
            (shorter.as_bytes(), "line is shorter"),
            (rewrapped.as_bytes(), "line is longer"),
            (&fa[..fa.len() - 4], "ends early"),
        ] {
            let e = read_all(text, &fai).unwrap_err().to_string();
            assert!(
                e.contains(why) && e.contains("rebuild the index"),
                "{why}: {e}"
            );
        }
    }

    #[test]
    fn bad_fai_is_an_error() {
        for (fai, msg) in [
            ("a\t1\t3\t60\n", "expected 5 tab-separated columns"),
            ("a\t1\t3\t60\t61\t62\n", "FASTQ index"),
            ("a\tx\t3\t60\t61\n", "length 'x'"),
            ("a\t10\t3\t60\t64\n", "inconsistent line layout"),
        ] {
            let e = read_all(b">a\nA\n", fai).unwrap_err().to_string();
            assert!(e.contains(msg), "{msg}: {e}");
        }
    }

    #[test]
    fn bgzf_with_gzi() {
        let (fa, fai) = fasta_and_fai(&RECORDS, 5, false);
        // Small blocks so that sequences span block boundaries.
        let mut gz = Vec::new();
        let mut gzi = Vec::new();
        let mut uncompressed = 0u64;
        for (k, block) in fa.chunks(7).enumerate() {
            if k > 0 {
                gzi.push((gz.len() as u64, uncompressed));
            }
            let mut w = bgzf::io::Writer::new(Vec::new());
            w.write_all(block).unwrap();
            let bytes = w.finish().unwrap();
            // Drop the EOF block each writer appends, except at the very end.
            gz.extend_from_slice(&bytes[..bytes.len() - 28]);
            uncompressed += block.len() as u64;
        }
        gz.extend_from_slice(&bgzf::io::Writer::new(Vec::new()).finish().unwrap());
        let (gz_file, fai_file) = (temp(&gz), temp(fai.as_bytes()));
        let index_file = tempfile::NamedTempFile::new().unwrap();
        gzi::fs::write(index_file.path(), &gzi::Index::from(gzi)).unwrap();
        let f =
            IndexedFasta::open_bgzf(gz_file.path(), fai_file.path(), index_file.path()).unwrap();
        for (i, (name, seq)) in RECORDS.iter().enumerate() {
            let raw = f.read(i).unwrap();
            assert_eq!((raw.name.as_str(), &raw.seq[..]), (*name, *seq));
            for chunk in [0, 1, 4, 8] {
                let c = f.read_normalized(i, MaskPolicy::SoftToN, chunk).unwrap();
                assert_eq!(c, raw.clone().normalize(MaskPolicy::SoftToN));
            }
        }
    }
}
