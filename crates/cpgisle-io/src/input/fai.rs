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

use super::{ContigInfo, RandomAccess, RawContig};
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
    /// Bytes from the first base to the last one (terminators included).
    fn span(&self) -> u64 {
        if self.len == 0 {
            return 0;
        }
        let full = self.len / self.line_bases;
        let rem = self.len % self.line_bases;
        full * self.line_width + rem
    }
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

    /// Read the bytes `[start, start + len)` of the (uncompressed) file,
    /// plus the byte after them if there is one.
    fn read_bytes(&self, start: u64, len: u64) -> io::Result<(Vec<u8>, Option<u8>)> {
        let file = File::open(&self.path)?;
        let mut reader: Box<dyn Read> = match &self.gzi {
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
        };
        let mut buf = vec![0; usize::try_from(len).map_err(io::Error::other)?];
        reader.read_exact(&mut buf)?;
        let mut next = [0u8; 1];
        let next = loop {
            match reader.read(&mut next) {
                Ok(0) => break None,
                Ok(_) => break Some(next[0]),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        };
        Ok((buf, next))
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

/// Check the line layout of `raw` (the byte before the first base, then the
/// sequence span) against `e`, and remove the line terminators in place.
/// `next` is the byte after the span, if any.
fn unwrap_lines(e: &Entry, mut raw: Vec<u8>, next: Option<u8>) -> Result<Vec<u8>, &'static str> {
    if raw.first() != Some(&b'\n') {
        return Err("the sequence does not start at the indexed offset");
    }
    let lb = usize::try_from(e.line_bases).unwrap_or(usize::MAX);
    let lw = usize::try_from(e.line_width).unwrap_or(usize::MAX);
    let is_base = |b: &u8| !matches!(b, b'\n' | b'\r' | b'>');
    let mut write = 0;
    let mut read = 1;
    while read < raw.len() {
        let bases_end = (read + lb).min(raw.len());
        if !raw[read..bases_end].iter().all(is_base) {
            return Err("a line is shorter than the index says");
        }
        raw.copy_within(read..bases_end, write);
        write += bases_end - read;
        if bases_end == raw.len() {
            break;
        }
        let term = &raw[bases_end..read + lw];
        if term != b"\n" && term != b"\r\n" {
            return Err("a line is longer than the index says");
        }
        read += lw;
    }
    // The record must end here: a line break after a partial last line, and
    // the next record (or a blank line, or the end of the file) after a full
    // one.
    let partial = e.len % e.line_bases.max(1) != 0;
    let ok = match next {
        None | Some(b'\n' | b'\r') => true,
        Some(b'>') => !partial || e.len == 0,
        Some(_) => false,
    };
    if !ok {
        return Err("the sequence continues past its indexed length");
    }
    raw.truncate(write);
    Ok(raw)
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
        let (info, e) = (&self.contigs[i], &self.entries[i]);
        let mismatch = |why: &str| IoError::Parse {
            input: self.input.clone(),
            msg: format!(
                "sequence {} does not match the index {} ({why}); rebuild the index (samtools faidx)",
                info.name, self.fai
            ),
        };
        if e.len == 0 {
            return Ok(RawContig {
                name: info.name.clone(),
                seq: Vec::new(),
            });
        }
        let (raw, next) = self.read_bytes(e.offset - 1, e.span() + 1).map_err(|err| {
            if err.kind() == io::ErrorKind::UnexpectedEof {
                mismatch("the file ends early")
            } else {
                IoError::Parse {
                    input: self.input.clone(),
                    msg: format!("reading sequence {}: {err}", info.name),
                }
            }
        })?;
        let seq = unwrap_lines(e, raw, next).map_err(mismatch)?;
        debug_assert_eq!(seq.len() as u64, e.len);
        Ok(RawContig {
            name: info.name.clone(),
            seq,
        })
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
        (0..f.contigs().len()).map(|i| f.read(i)).collect()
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
        }
    }
}
