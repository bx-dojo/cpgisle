//! Random access to FASTA through a `.fai` index (DESIGN §9, §8.2): plain
//! FASTA, or bgzip-compressed FASTA with a `.gzi` index as well.
//!
//! A `.fai` line is `name length offset line_bases line_width`: the sequence
//! starts at byte `offset` (of the uncompressed data) and every line but the
//! last holds `line_bases` bases plus a `\n` or `\r\n` terminator. Reading a
//! contig checks its header line (the name) and that layout byte by byte
//! (every full line ends in its terminator, no `>` inside, and the record ends
//! where the index says). Opening the file checks that nothing follows the
//! last indexed record. An index that no longer matches its FASTA file is
//! therefore an error instead of a wrong name, or a wrong or missing sequence.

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

impl Entry {
    /// Byte of base `b`.
    fn pos(&self, b: u64) -> u64 {
        match b.checked_div(self.line_bases) {
            // A damaged index may hold any numbers.
            Some(line) => self
                .offset
                .saturating_add(line.saturating_mul(self.line_width))
                .saturating_add(b % self.line_bases),
            None => self.offset,
        }
    }

    /// Byte after the last base.
    fn end(&self) -> u64 {
        match self.len.checked_sub(1) {
            Some(last) => self.pos(last).saturating_add(1),
            None => self.offset,
        }
    }
}

/// Bytes read before a sequence to find its header line.
const HEADER_WINDOW: u64 = 512;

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
        let out = Self {
            input: path.display().to_string(),
            path: path.to_owned(),
            fai: fai_name,
            contigs,
            entries,
            gzi,
        };
        out.check_end()?;
        Ok(out)
    }

    /// Only line breaks may follow the last indexed record: sequences added
    /// to the file after it was indexed would be left out without notice.
    fn check_end(&self) -> Result<(), IoError> {
        let end = self.entries.iter().map(Entry::end).max().unwrap_or(0);
        let read_error = |err: io::Error| IoError::Parse {
            input: self.input.clone(),
            msg: format!("reading the end of the file: {err}"),
        };
        let mut reader = BufReader::new(self.reader_at(end).map_err(read_error)?);
        loop {
            let buf = reader.fill_buf().map_err(read_error)?;
            if buf.is_empty() {
                return Ok(());
            }
            if let Some(b) = buf.iter().find(|b| !matches!(b, b'\n' | b'\r')) {
                let why = if *b == b'>' {
                    "it has sequences that are not in the index"
                } else {
                    "its last sequence continues past the indexed length"
                };
                return Err(IoError::Parse {
                    input: self.input.clone(),
                    msg: format!(
                        "the file does not match the index {} ({why}); rebuild the index \
                         (samtools faidx)",
                        self.fai
                    ),
                });
            }
            let n = buf.len();
            reader.consume(n);
        }
    }

    /// The error for a contig that is not where or what the index says.
    fn mismatch(&self, i: usize, why: &str) -> IoError {
        IoError::Parse {
            input: self.input.clone(),
            msg: format!(
                "sequence {} does not match the index {} ({why}); rebuild the index (samtools faidx)",
                self.contigs[i].name, self.fai
            ),
        }
    }

    /// The error for a failed read of contig `i`.
    fn read_error(&self, i: usize, err: &io::Error) -> IoError {
        if err.kind() == io::ErrorKind::UnexpectedEof {
            self.mismatch(i, "the file ends early")
        } else {
            IoError::Parse {
                input: self.input.clone(),
                msg: format!("reading sequence {}: {err}", self.contigs[i].name),
            }
        }
    }

    /// Check the header line before contig `i` and return a reader positioned
    /// at its first base.
    fn reader_after_header(&self, i: usize) -> Result<Box<dyn Read>, IoError> {
        let (info, e) = (&self.contigs[i], &self.entries[i]);
        // Headers are short; read further back only if this one is not.
        let mut window = HEADER_WINDOW;
        loop {
            let start = e.offset.saturating_sub(window);
            let mut reader = self.reader_at(start).map_err(|e| self.read_error(i, &e))?;
            let mut before = Vec::new();
            (&mut reader)
                .take(e.offset - start)
                .read_to_end(&mut before)
                .map_err(|e| self.read_error(i, &e))?;
            // The header of an empty last record may have no line break.
            if e.len > 0 {
                if (before.len() as u64) < e.offset - start {
                    return Err(self.mismatch(i, "the file ends early"));
                }
                if before.last() != Some(&b'\n') {
                    return Err(
                        self.mismatch(i, "the sequence does not start at the indexed offset")
                    );
                }
            }
            let text = before.trim_ascii_end();
            let line = match text.iter().rposition(|&b| b == b'\n') {
                Some(k) => &text[k + 1..],
                None if start == 0 => text,
                None => {
                    window = window.saturating_mul(16);
                    continue;
                }
            };
            // samtools skips blanks before the name.
            let name = line
                .strip_prefix(b">")
                .and_then(|l| l.trim_ascii_start().split(u8::is_ascii_whitespace).next());
            return match name {
                Some(n) if n == info.name.as_bytes() => Ok(reader),
                Some(n) => Err(self.mismatch(
                    i,
                    &format!("its name in the file is '{}'", String::from_utf8_lossy(n)),
                )),
                None => Err(self.mismatch(i, "the sequence does not start at the indexed offset")),
            };
        }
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
    /// checking the layout of the bytes they come from: the header line (for
    /// the first piece), every line terminator, and the end of the record (for
    /// the last piece). The bytes are read in blocks of whole lines, so no
    /// second copy of the piece is held, and each block is normalized (with
    /// `mask`) while it is in cache.
    fn fill(
        &self,
        i: usize,
        start: u64,
        out: &mut [u8],
        mask: Option<MaskPolicy>,
    ) -> Result<NormalizeReport, IoError> {
        const BLOCK_BYTES: u64 = 1 << 20;
        let e = &self.entries[i];
        let mismatch = |why: &str| self.mismatch(i, why);
        let read_error = |err: io::Error| self.read_error(i, &err);
        let end = start + out.len() as u64;
        let (lb, lw) = (e.line_bases, e.line_width);
        let mut reader = if start == 0 {
            self.reader_after_header(i)?
        } else {
            self.reader_at(e.pos(start)).map_err(read_error)?
        };
        let lines_per_block = (BLOCK_BYTES / lw).max(1);
        let mut report = NormalizeReport::default();
        let mut buf = Vec::new();
        let (mut b, mut written) = (start, 0usize);
        while b < end {
            // Up to the end of a block of whole lines (or of the piece).
            let next = end.min((b / lb + lines_per_block) * lb);
            let n = usize::try_from(next - b).unwrap_or(usize::MAX);
            // Not the terminator after the last base: the file may end there.
            let to = if next == e.len { e.end() } else { e.pos(next) };
            buf.resize(usize::try_from(to - e.pos(b)).unwrap_or(usize::MAX), 0);
            reader.read_exact(&mut buf).map_err(read_error)?;
            let block = &mut out[written..written + n];
            unwrap_lines(e, &buf, b % lb, block).map_err(mismatch)?;
            if let Some(m) = mask {
                report.merge(&normalize(block, m));
            }
            (b, written) = (next, written + n);
        }
        if end == e.len {
            // The record must end here: with the end of the file, or a line
            // break and then the next record, a blank line or the end.
            let mut after = Vec::new();
            reader.take(3).read_to_end(&mut after).map_err(read_error)?;
            let next = match &after[..] {
                [] | [b'\r'] => None,
                [b'\n', rest @ ..] | [b'\r', b'\n', rest @ ..] => rest.first(),
                _ if e.len % lb == 0 => {
                    return Err(mismatch("a line is longer than the index says"));
                }
                _ => return Err(mismatch("the sequence continues past its indexed length")),
            };
            if !matches!(next, None | Some(b'\n' | b'\r' | b'>')) {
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
        if len == 0 && self.entries[i].offset > 0 {
            self.reader_after_header(i)?;
        }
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
/// full line ends in `\n` or `\r\n`. The terminator after the last base may be
/// left out of `raw`.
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
        if col == lb && read < raw.len() {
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

    /// Whatever is added to the file or renamed in it after indexing.
    #[test]
    fn added_or_renamed_sequences_are_an_error() {
        let (fa, fai) = fasta_and_fai(&RECORDS, 4, false);
        let text = String::from_utf8(fa).unwrap();
        let empty_last = fasta_and_fai(&RECORDS[..3], 4, false);
        let empty_last_text = String::from_utf8(empty_last.0).unwrap();
        for (text, fai, why) in [
            (format!("{text}>new\nACGT\n"), &fai, "not in the index"),
            (format!("{text}\n\r\n>new\n"), &fai, "not in the index"),
            (format!("{text}ACGT\n"), &fai, "continues past"),
            (text.clone(), &String::new(), "not in the index"),
            (
                format!("{empty_last_text}ACGT\n"),
                &empty_last.1,
                "continues past",
            ),
            // Same length, so every offset still fits.
            (
                text.replace(">full ", ">FULL "),
                &fai,
                "in the file is 'FULL'",
            ),
            (
                text.replace(">empty ", ">EMPTY "),
                &fai,
                "in the file is 'EMPTY'",
            ),
            (
                text.replace(">chr1 ", ">chr1x"),
                &fai,
                "in the file is 'chr1xdescription'",
            ),
        ] {
            let e = read_all(text.as_bytes(), fai).unwrap_err().to_string();
            assert!(
                e.contains(why) && e.contains("rebuild the index"),
                "{why}: {e}"
            );
        }
        // Blank lines at the end are harmless.
        assert_eq!(
            read_all(format!("{text}\n\r\n").as_bytes(), &fai)
                .unwrap()
                .len(),
            4
        );
    }

    #[test]
    fn last_line_may_lack_its_line_break() {
        for width in [1, 4, 5, 60] {
            for crlf in [false, true] {
                for n in 1..=RECORDS.len() {
                    let (mut fa, fai) = fasta_and_fai(&RECORDS[..n], width, crlf);
                    fa.truncate(fa.len() - if crlf { 2 } else { 1 });
                    let got = read_all(&fa, &fai).unwrap();
                    for ((name, seq), raw) in RECORDS.iter().zip(&got) {
                        assert_eq!((raw.name.as_str(), &raw.seq[..]), (*name, *seq), "w{width}");
                    }
                }
            }
        }
    }

    #[test]
    fn blanks_before_the_name_are_skipped() {
        let got = read_all(b"> a b\nACGT\n", "a\t4\t6\t4\t5\n").unwrap();
        assert_eq!(got[0].name, "a");
    }

    #[test]
    fn long_header_lines_are_read_whole() {
        for n in [500, 511, 512, 513, 9_000] {
            let head = format!(">a\nAC\n>b {}\n", "x".repeat(n));
            let fa = format!("{head}ACGT\n");
            let fai = format!("a\t2\t3\t2\t3\nb\t4\t{}\t4\t5\n", head.len());
            assert_eq!(read_all(fa.as_bytes(), &fai).unwrap()[1].seq, b"ACGT");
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
