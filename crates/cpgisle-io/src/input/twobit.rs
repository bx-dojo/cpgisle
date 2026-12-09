//! UCSC 2bit reader (DESIGN §9), written from the public format description
//! (UCSC "Genome Browser FAQ: .2bit format").
//!
//! Layout (all integers 32-bit in the byte order of the signature):
//!
//! ```text
//! header   signature 0x1A412743, version, sequenceCount, reserved
//! index    per sequence: nameSize (u8), name, offset (u32; u64 in version 1)
//! record   dnaSize, nBlockCount, nBlockStarts[], nBlockSizes[],
//!          maskBlockCount, maskBlockStarts[], maskBlockSizes[], reserved,
//!          packedDna (T=00 C=01 A=10 G=11, first base in the high bits)
//! ```
//!
//! Version 1 (64-bit index offsets, written by `faToTwoBit -long`) is not in
//! the published description; its layout is an assumption verified
//! black-box against `faToTwoBit` (ALGORITHMS §7).
//!
//! Contigs are read on demand ([`RandomAccess::read`]), each with its own
//! stream from the [`ByteSource`] (a file, or e.g. a browser `File` in
//! `cpgisle-web`), so workers can read in parallel. N blocks become `N`; soft-masked
//! blocks become lowercase, so `--mask soft` applies exactly as for FASTA.

use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use cpgisle_core::seq::{MaskPolicy, NormalizeReport, normalize};

use super::{
    ByteSource, Contig, ContigInfo, PathSource, RandomAccess, RawContig, ReadSeek, load_pieces,
};
use crate::error::IoError;

/// 2bit signature.
pub const MAGIC: u32 = 0x1A41_2743;

/// Bases of a packed byte, first base in the high bits.
const DECODE: [[u8; 4]; 256] = {
    let bases = *b"TCAG";
    let mut t = [[0u8; 4]; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 4 {
            t[b][k] = bases[(b >> (6 - 2 * k)) & 3];
            k += 1;
        }
        b += 1;
    }
    t
};

/// An open 2bit file: its contig list and record offsets.
#[derive(Debug)]
pub struct TwoBitFile {
    input: String,
    source: Box<dyn ByteSource>,
    big_endian: bool,
    contigs: Vec<ContigInfo>,
    offsets: Vec<u64>,
}

/// Reads integers in the file's byte order.
struct Ints<R> {
    r: R,
    big_endian: bool,
}

impl<R: Read> Ints<R> {
    fn u32(&mut self) -> std::io::Result<u32> {
        let mut b = [0; 4];
        self.r.read_exact(&mut b)?;
        Ok(if self.big_endian {
            u32::from_be_bytes(b)
        } else {
            u32::from_le_bytes(b)
        })
    }

    fn u64(&mut self) -> std::io::Result<u64> {
        let mut b = [0; 8];
        self.r.read_exact(&mut b)?;
        Ok(if self.big_endian {
            u64::from_be_bytes(b)
        } else {
            u64::from_le_bytes(b)
        })
    }

    fn u32s(&mut self, n: usize) -> std::io::Result<Vec<u32>> {
        (0..n).map(|_| self.u32()).collect()
    }
}

impl TwoBitFile {
    /// Open a 2bit file and read its index and sequence lengths.
    ///
    /// # Errors
    /// If the file cannot be read, is not 2bit, has an unknown version, or is
    /// truncated or inconsistent.
    pub fn open(path: &Path) -> Result<Self, IoError> {
        Self::from_source(Box::new(PathSource::new(path)))
    }

    /// Read the index and sequence lengths of a 2bit file from any
    /// re-openable byte source.
    ///
    /// # Errors
    /// As [`Self::open`].
    pub fn from_source(source: Box<dyn ByteSource>) -> Result<Self, IoError> {
        let input = source.name().to_owned();
        let parse = |msg: String| IoError::Parse {
            input: input.clone(),
            msg,
        };
        let file = source.open().map_err(|e| IoError::Open {
            path: input.clone(),
            source: e,
        })?;
        let file_len = source.size()?;
        let mut r = BufReader::new(file);
        let mut sig = [0; 4];
        r.read_exact(&mut sig)
            .map_err(|_| parse("truncated 2bit header".into()))?;
        let big_endian = if u32::from_le_bytes(sig) == MAGIC {
            false
        } else if u32::from_be_bytes(sig) == MAGIC {
            true
        } else {
            return Err(parse("not a 2bit file (bad signature)".into()));
        };
        let mut ints = Ints { r, big_endian };
        let truncated = |_| parse("truncated 2bit header or index".into());
        let version = ints.u32().map_err(truncated)?;
        if version > 1 {
            return Err(IoError::Unsupported {
                input: input.clone(),
                msg: format!("2bit version {version} is not supported (only 0 and 1)"),
            });
        }
        let count = ints.u32().map_err(truncated)? as usize;
        let _reserved = ints.u32().map_err(truncated)?;
        // Each index entry takes at least 5 bytes.
        if count as u64 > file_len / 5 {
            return Err(parse(format!(
                "sequence count {count} does not fit the file size"
            )));
        }
        let mut names = Vec::with_capacity(count);
        let mut offsets = Vec::with_capacity(count);
        for i in 0..count {
            let mut len = [0u8; 1];
            ints.r.read_exact(&mut len).map_err(truncated)?;
            let mut name = vec![0; usize::from(len[0])];
            ints.r.read_exact(&mut name).map_err(truncated)?;
            let name = String::from_utf8(name)
                .map_err(|_| parse(format!("sequence {}: name is not valid UTF-8", i + 1)))?;
            if name.is_empty() {
                return Err(parse(format!("sequence {}: empty name", i + 1)));
            }
            let offset = if version == 0 {
                u64::from(ints.u32().map_err(truncated)?)
            } else {
                ints.u64().map_err(truncated)?
            };
            names.push(name);
            offsets.push(offset);
        }
        let mut contigs = Vec::with_capacity(count);
        for (name, &offset) in names.into_iter().zip(&offsets) {
            if offset.saturating_add(16) > file_len {
                return Err(parse(format!(
                    "sequence {name}: record offset {offset} is past the end of the file"
                )));
            }
            ints.r.seek(SeekFrom::Start(offset))?;
            let len = u64::from(
                ints.u32()
                    .map_err(|_| parse(format!("sequence {name}: truncated record")))?,
            );
            contigs.push(ContigInfo { name, len });
        }
        Ok(Self {
            input,
            source,
            big_endian,
            contigs,
            offsets,
        })
    }
}

impl RandomAccess for TwoBitFile {
    fn input(&self) -> &str {
        &self.input
    }

    fn kind(&self) -> &'static str {
        "2bit"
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

/// The header of a sequence record.
struct Record {
    len: usize,
    n_blocks: Vec<(usize, usize)>,
    mask_blocks: Vec<(usize, usize)>,
    /// File offset of the packed bases.
    packed: u64,
}

impl TwoBitFile {
    fn parse_error(&self, i: usize, msg: &str) -> IoError {
        IoError::Parse {
            input: self.input.clone(),
            msg: format!("sequence {}: {msg}", self.contigs[i].name),
        }
    }

    fn open_file(&self) -> Result<Box<dyn ReadSeek>, IoError> {
        self.source.open().map_err(|source| IoError::Open {
            path: self.input.clone(),
            source,
        })
    }

    /// Read the record header of sequence `i` (length and blocks).
    fn record(&self, i: usize) -> Result<Record, IoError> {
        let parse = |msg: &str| self.parse_error(i, msg);
        let mut file = self.open_file()?;
        file.seek(SeekFrom::Start(self.offsets[i]))?;
        let mut ints = Ints {
            r: BufReader::new(file),
            big_endian: self.big_endian,
        };
        let truncated = |_| parse("truncated record");
        let len = ints.u32().map_err(truncated)? as usize;
        let mut blocks = |what: &str| -> Result<Vec<(usize, usize)>, IoError> {
            let n = ints.u32().map_err(truncated)? as usize;
            if n > len {
                return Err(parse(&format!("{n} {what} blocks for {len} bases")));
            }
            let starts = ints.u32s(n).map_err(truncated)?;
            let sizes = ints.u32s(n).map_err(truncated)?;
            starts
                .into_iter()
                .zip(sizes)
                .map(|(s, l)| {
                    let (s, l) = (s as usize, l as usize);
                    if s.checked_add(l).is_none_or(|e| e > len) {
                        Err(parse(&format!(
                            "{what} block {s}+{l} extends past the sequence end ({len})"
                        )))
                    } else {
                        Ok((s, s + l))
                    }
                })
                .collect()
        };
        let n_blocks = blocks("N")?;
        let mask_blocks = blocks("mask")?;
        // dnaSize, two block counts, the blocks, reserved.
        let header = 4 * (4 + 2 * (n_blocks.len() + mask_blocks.len())) as u64;
        Ok(Record {
            len,
            n_blocks,
            mask_blocks,
            packed: self.offsets[i] + header,
        })
    }

    /// Decode bases `[start, start + out.len())` (`start` a multiple of 4)
    /// of sequence `i` into `out`, applying its blocks, then normalize them
    /// with `mask`.
    fn fill(
        &self,
        i: usize,
        rec: &Record,
        start: usize,
        out: &mut [u8],
        mask: Option<MaskPolicy>,
    ) -> Result<NormalizeReport, IoError> {
        debug_assert_eq!(start % 4, 0);
        let end = start + out.len();
        let mut file = self.open_file()?;
        file.seek(SeekFrom::Start(rec.packed + (start / 4) as u64))?;
        let mut packed = vec![0u8; out.len().div_ceil(4)];
        file.read_exact(&mut packed)
            .map_err(|_| self.parse_error(i, "truncated record"))?;
        let whole = out.len() / 4 * 4;
        let (body, tail) = out.split_at_mut(whole);
        for (chunk, &byte) in body.chunks_exact_mut(4).zip(&packed) {
            chunk.copy_from_slice(&DECODE[usize::from(byte)]);
        }
        if let Some(&last) = packed.get(whole / 4) {
            tail.copy_from_slice(&DECODE[usize::from(last)][..tail.len()]);
        }
        let clip = |&(s, e): &(usize, usize)| (s.max(start), e.min(end));
        for (s, e) in rec.mask_blocks.iter().map(clip).filter(|(s, e)| s < e) {
            out[s - start..e - start].make_ascii_lowercase();
        }
        for (s, e) in rec.n_blocks.iter().map(clip).filter(|(s, e)| s < e) {
            out[s - start..e - start].fill(b'N');
        }
        Ok(mask.map(|m| normalize(out, m)).unwrap_or_default())
    }

    /// Sequence `i`, decoded in pieces of `chunk_size` bases in parallel and
    /// normalized if `mask` is given.
    fn load(&self, i: usize, chunk_size: u64, mask: Option<MaskPolicy>) -> Result<Contig, IoError> {
        let rec = self.record(i)?;
        let (seq, report) = load_pieces(rec.len, chunk_size, |start, out| {
            self.fill(
                i,
                &rec,
                usize::try_from(start).unwrap_or(usize::MAX),
                out,
                mask,
            )
        })?;
        Ok(Contig {
            name: self.contigs[i].name.clone(),
            seq,
            report,
        })
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Encode sequences as 2bit (test-only writer): uppercase/lowercase
    /// ACGT and N; anything else is an error.
    pub(crate) fn encode(seqs: &[(&str, &[u8])], version: u32, big_endian: bool) -> Vec<u8> {
        let put32 = |out: &mut Vec<u8>, v: u32| {
            out.extend_from_slice(&if big_endian {
                v.to_be_bytes()
            } else {
                v.to_le_bytes()
            });
        };
        let runs = |seq: &[u8], pred: &dyn Fn(u8) -> bool| {
            let mut v = Vec::new();
            let mut i = 0;
            while i < seq.len() {
                if pred(seq[i]) {
                    let s = i;
                    while i < seq.len() && pred(seq[i]) {
                        i += 1;
                    }
                    v.push((s, i - s));
                } else {
                    i += 1;
                }
            }
            v
        };
        let records: Vec<Vec<u8>> = seqs
            .iter()
            .map(|(_, seq)| {
                let mut r = Vec::new();
                let n = runs(seq, &|b| b.eq_ignore_ascii_case(&b'N'));
                let m = runs(seq, &|b| b.is_ascii_lowercase());
                put32(&mut r, u32::try_from(seq.len()).unwrap());
                for blocks in [&n, &m] {
                    put32(&mut r, u32::try_from(blocks.len()).unwrap());
                    for &(s, _) in blocks {
                        put32(&mut r, u32::try_from(s).unwrap());
                    }
                    for &(_, l) in blocks {
                        put32(&mut r, u32::try_from(l).unwrap());
                    }
                }
                put32(&mut r, 0);
                for chunk in seq.chunks(4) {
                    let mut byte = 0u8;
                    for k in 0..4 {
                        let code = match chunk.get(k).map(u8::to_ascii_uppercase) {
                            Some(b'T' | b'N') | None => 0,
                            Some(b'C') => 1,
                            Some(b'A') => 2,
                            Some(b'G') => 3,
                            Some(c) => panic!("cannot encode {c}"),
                        };
                        byte |= code << (6 - 2 * k);
                    }
                    r.push(byte);
                }
                r
            })
            .collect();
        let mut out = Vec::new();
        put32(&mut out, MAGIC);
        put32(&mut out, version);
        put32(&mut out, u32::try_from(seqs.len()).unwrap());
        put32(&mut out, 0);
        let off_len = if version == 0 { 4 } else { 8 };
        let index_len: usize = seqs.iter().map(|(n, _)| 1 + n.len() + off_len).sum();
        let mut offset = (16 + index_len) as u64;
        for ((name, _), rec) in seqs.iter().zip(&records) {
            out.push(u8::try_from(name.len()).unwrap());
            out.extend_from_slice(name.as_bytes());
            if version == 0 {
                put32(&mut out, u32::try_from(offset).unwrap());
            } else {
                out.extend_from_slice(&if big_endian {
                    offset.to_be_bytes()
                } else {
                    offset.to_le_bytes()
                });
            }
            offset += rec.len() as u64;
        }
        for rec in records {
            out.extend_from_slice(&rec);
        }
        out
    }

    fn write_temp(bytes: &[u8]) -> tempfile::NamedTempFile {
        use std::io::Write;
        let mut f = tempfile::NamedTempFile::new().unwrap();
        f.write_all(bytes).unwrap();
        f
    }

    fn read_all(path: &Path) -> Result<Vec<RawContig>, IoError> {
        let f = TwoBitFile::open(path)?;
        (0..f.contigs().len()).map(|i| f.read(i)).collect()
    }

    #[test]
    fn decode_table() {
        assert_eq!(&DECODE[0b0001_1011], b"TCAG"); // the spec's example
        assert_eq!(&DECODE[0xff], b"GGGG");
    }

    #[test]
    fn round_trip_all_layouts() {
        let seqs: [(&str, &[u8]); 4] = [
            ("chr1", b"ACGTNNNNacgtnACGTACG"),
            ("empty", b""),
            ("c", b"G"),
            ("chrM", b"nnnnTTTTccccAAAAGGGGNNNNNNNNNacg"),
        ];
        for version in [0, 1] {
            for big_endian in [false, true] {
                let file = write_temp(&encode(&seqs, version, big_endian));
                let got = read_all(file.path()).unwrap();
                let tb = TwoBitFile::open(file.path()).unwrap();
                for (((name, seq), raw), info) in seqs.iter().zip(&got).zip(tb.contigs()) {
                    assert_eq!(raw.name, *name);
                    assert_eq!(info.len, seq.len() as u64);
                    // N blocks are written as uppercase N, even when masked.
                    let want: Vec<u8> = seq
                        .iter()
                        .map(|&b| if b == b'n' { b'N' } else { b })
                        .collect();
                    assert_eq!(raw.seq, want, "{name} v{version} be={big_endian}");
                }
                // Decoding in pieces gives the same normalized sequences.
                for (i, raw) in got.iter().enumerate() {
                    for mask in [MaskPolicy::Ignore, MaskPolicy::SoftToN] {
                        let want = raw.clone().normalize(mask);
                        for chunk in [0, 1, 4, 5, 8, 100] {
                            assert_eq!(tb.read_normalized(i, mask, chunk).unwrap(), want);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn rejects_bad_files() {
        let good = encode(&[("a", b"ACGTACGT")], 0, false);
        let mut bad_version = good.clone();
        bad_version[4] = 2;
        let mut bad_offset = good.clone();
        let off = 16 + 1 + 1;
        bad_offset[off..off + 4].copy_from_slice(&1000u32.to_le_bytes());
        let cases: [(&[u8], &str); 4] = [
            (b"ACGT", "bad signature"),
            (&bad_version, "version 2 is not supported"),
            (&good[..20], "truncated"),
            (&bad_offset, "past the end of the file"),
        ];
        for (bytes, msg) in cases {
            let file = write_temp(bytes);
            let e = read_all(file.path()).unwrap_err().to_string();
            assert!(e.contains(msg), "{msg}: {e}");
        }
        // A truncated sequence record is found when reading the contig.
        let file = write_temp(&good[..good.len() - 1]);
        let e = read_all(file.path()).unwrap_err().to_string();
        assert!(e.contains("sequence a: truncated record"), "{e}");
    }
}
