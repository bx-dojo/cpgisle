//! Sequential FASTA reader (plain, gzip/bgzip, bzip2, xz, zstd, stdin):
//! decompression by [`super::decompress`], parsing by `needletail`. xz and
//! zstd need the crate features of the same names (default on).
//!
//! Records are handed out as read ([`RawContig`]); normalization
//! ([`RawContig::normalize`]) is left to the caller so that it can run on
//! worker threads. The contig name is the header up to the first whitespace.

use std::fs::File;
use std::io::{self, Cursor, Read};
use std::path::Path;

use cpgisle_core::seq::{MaskPolicy, NormalizeReport, normalize};
use needletail::FastxReader;
use needletail::parser::FastaReader as Parser;

use super::InputFormat;
use super::decompress::decompress;
use super::sniff::{SNIFF_LEN, Sniffed, sniff};
use crate::error::IoError;

/// One FASTA record as read: name and raw sequence (line breaks removed, not
/// yet normalized).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawContig {
    /// Name (header up to the first whitespace).
    pub name: String,
    /// Sequence bytes as in the file.
    pub seq: Vec<u8>,
}

impl RawContig {
    /// Normalize the sequence to `A C G T N` (DESIGN §4).
    pub fn normalize(self, mask: MaskPolicy) -> Contig {
        let Self { name, mut seq } = self;
        let report = normalize(&mut seq, mask);
        Contig { name, seq, report }
    }
}

/// One normalized contig.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    /// Name (header up to the first whitespace).
    pub name: String,
    /// Normalized sequence (`A C G T N`).
    pub seq: Vec<u8>,
    /// What normalization changed.
    pub report: NormalizeReport,
}

/// Adds two line breaks to the end of a FASTA stream. `needletail` reports a
/// last record that is only a header line as a truncated file; with a blank
/// line after it, it is an empty record like any other. Line breaks at the end
/// do not change any other record.
struct EndWithBlankLine<R> {
    inner: R,
    /// Line breaks still to add; `None` until `inner` ends.
    left: Option<usize>,
}

impl<R: Read> Read for EndWithBlankLine<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.left.is_none() {
            let n = self.inner.read(buf)?;
            if n > 0 {
                return Ok(n);
            }
        }
        let left = self.left.unwrap_or(2);
        let n = left.min(buf.len());
        buf[..n].fill(b'\n');
        self.left = Some(left - n);
        Ok(n)
    }
}

/// The next byte of a stream, `None` at its end.
fn next_byte(reader: &mut dyn Read) -> io::Result<Option<u8>> {
    let mut byte = [0u8; 1];
    loop {
        match reader.read(&mut byte) {
            Ok(0) => return Ok(None),
            Ok(_) => return Ok(Some(byte[0])),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
}

/// Streaming FASTA reader yielding [`RawContig`]s.
pub struct FastaReader {
    inner: Option<Parser<EndWithBlankLine<Box<dyn Read + Send>>>>,
    input: String,
    record: u64,
}

impl std::fmt::Debug for FastaReader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FastaReader")
            .field("input", &self.input)
            .finish_non_exhaustive()
    }
}

impl FastaReader {
    /// Open a path (`-` = standard input).
    ///
    /// # Errors
    /// If the file cannot be opened, or its content is not (compressed) FASTA.
    pub fn open(path: &Path, format: InputFormat) -> Result<Self, IoError> {
        let name = path.display().to_string();
        let reader: Box<dyn Read + Send> = if path.as_os_str() == "-" {
            Box::new(io::stdin())
        } else {
            Box::new(File::open(path).map_err(|source| IoError::Open {
                path: name.clone(),
                source,
            })?)
        };
        Self::from_reader(reader, &name, format)
    }

    /// Wrap any byte stream; `input` names it in error messages.
    ///
    /// # Errors
    /// If the content is not (compressed) FASTA.
    pub fn from_reader(
        mut reader: Box<dyn Read + Send>,
        input: &str,
        format: InputFormat,
    ) -> Result<Self, IoError> {
        let unsupported = |msg: &str| IoError::Unsupported {
            input: input.to_owned(),
            msg: msg.to_owned(),
        };
        if format == InputFormat::TwoBit {
            return Err(unsupported(
                "2bit input needs random access; open it with input::open_source",
            ));
        }
        let mut head = Vec::with_capacity(SNIFF_LEN);
        (&mut reader)
            .take(SNIFF_LEN as u64)
            .read_to_end(&mut head)?;
        let not_fasta = || IoError::Parse {
            input: input.to_owned(),
            msg: "not a FASTA file (expected '>' or compressed FASTA)".to_owned(),
        };
        let codec = sniff(&head);
        match codec {
            Sniffed::TwoBit if format == InputFormat::Auto => {
                return Err(unsupported(
                    "2bit input needs random access; standard input is not supported",
                ));
            }
            Sniffed::Xz if !cfg!(feature = "xz") => {
                return Err(unsupported(
                    "xz-compressed input is not supported by this build (cpgisle-io feature `xz`)",
                ));
            }
            Sniffed::Zstd if !cfg!(feature = "zstd") => {
                return Err(unsupported(
                    "zstd-compressed input is not supported by this build (cpgisle-io feature `zstd`)",
                ));
            }
            _ => {}
        }
        let decode_error = |e: io::Error| IoError::Parse {
            input: input.to_owned(),
            msg: format!("I/O error: {e}"),
        };
        let mut text =
            decompress(codec, Box::new(Cursor::new(head).chain(reader))).map_err(decode_error)?;
        let inner = match next_byte(&mut text).map_err(decode_error)? {
            None => None,
            Some(b'>') => {
                let text: Box<dyn Read + Send> = Box::new(Cursor::new(b">").chain(text));
                Some(Parser::new(EndWithBlankLine {
                    inner: text,
                    left: None,
                }))
            }
            Some(b'@') => {
                return Err(unsupported("FASTQ input is not supported; expected FASTA"));
            }
            Some(_) => return Err(not_fasta()),
        };
        Ok(Self {
            inner,
            input: input.to_owned(),
            record: 0,
        })
    }

    /// Name of the input (path or `-`).
    pub fn input(&self) -> &str {
        &self.input
    }

    fn parse_err(&self, msg: impl Into<String>) -> IoError {
        IoError::Parse {
            input: self.input.clone(),
            msg: msg.into(),
        }
    }
}

impl Iterator for FastaReader {
    type Item = Result<RawContig, IoError>;

    fn next(&mut self) -> Option<Self::Item> {
        let inner = self.inner.as_mut()?;
        let rec = match inner.next()? {
            Ok(rec) => rec,
            Err(e) => {
                let msg = e.to_string();
                self.inner = None;
                return Some(Err(self.parse_err(msg)));
            }
        };
        self.record += 1;
        let name_bytes = rec
            .id()
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        let Ok(name) = std::str::from_utf8(name_bytes).map(str::to_owned) else {
            let msg = format!("record {}: name is not valid UTF-8", self.record);
            return Some(Err(self.parse_err(msg)));
        };
        if name.is_empty() {
            let msg = format!("record {}: empty sequence name", self.record);
            return Some(Err(self.parse_err(msg)));
        }
        Some(Ok(RawContig {
            name,
            seq: rec.seq().into_owned(),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::path::PathBuf;

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data")
            .join(name)
    }

    fn read_path(name: &str, mask: MaskPolicy) -> Vec<Contig> {
        FastaReader::open(&fixture(name), InputFormat::Auto)
            .unwrap()
            .map(|c| c.map(|c| c.normalize(mask)))
            .collect::<Result<_, _>>()
            .unwrap()
    }

    fn read_bytes(bytes: &[u8]) -> Result<Vec<Contig>, IoError> {
        FastaReader::from_reader(
            Box::new(Cursor::new(bytes.to_vec())),
            "mem",
            InputFormat::Auto,
        )?
        .map(|c| c.map(|c| c.normalize(MaskPolicy::Ignore)))
        .collect()
    }

    #[cfg(not(all(feature = "xz", feature = "zstd")))]
    #[test]
    fn codec_without_feature_is_a_clear_error() {
        for (magic, feature, on) in [
            (
                &[0xfd, b'7', b'z', b'X', b'Z', 0, 0][..],
                "xz",
                cfg!(feature = "xz"),
            ),
            (
                &[0x28, 0xb5, 0x2f, 0xfd, 0, 0][..],
                "zstd",
                cfg!(feature = "zstd"),
            ),
        ] {
            if !on {
                let e = read_bytes(magic).unwrap_err().to_string();
                assert!(e.contains(&format!("feature `{feature}`")), "{e}");
            }
        }
    }

    #[test]
    fn multi_record_names_and_lengths() {
        let c = read_path("multi.fa", MaskPolicy::Ignore);
        let got: Vec<(&str, usize)> = c.iter().map(|c| (c.name.as_str(), c.seq.len())).collect();
        assert_eq!(
            got,
            vec![("chrA", 2000), ("chrB", 800), ("chrC", 50), ("chrD", 2500)]
        );
    }

    #[test]
    fn crlf_is_stripped() {
        let c = read_path("crlf.fa", MaskPolicy::Ignore);
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].seq.len(), 1000);
        assert!(c.iter().all(|c| c.seq.iter().all(|b| b"ACGTN".contains(b))));
    }

    #[test]
    fn gzip_equals_plain() {
        assert_eq!(
            read_path("planted.fa.gz", MaskPolicy::Ignore),
            read_path("planted.fa", MaskPolicy::Ignore)
        );
    }

    #[test]
    fn soft_mask_policy() {
        let plain = read_path("lowercase.fa", MaskPolicy::Ignore);
        let soft = read_path("lowercase.fa", MaskPolicy::SoftToN);
        assert_eq!(plain[0].report.other, 4); // R Y W - (n is a plain N)
        assert_eq!(soft[0].report.soft_masked, 600);
        assert!(soft[0].seq[1200..1800].iter().all(|&b| b == b'N'));
        assert!(plain[0].seq[1200..1800].iter().all(|&b| b != b'N'));
    }

    #[test]
    fn empty_input_yields_nothing() {
        assert_eq!(read_bytes(b"").unwrap(), []);
    }

    #[test]
    fn empty_record_is_kept() {
        let c = read_bytes(b">a\n>b desc\nACGT\n").unwrap();
        let got: Vec<(&str, &[u8])> = c.iter().map(|c| (c.name.as_str(), &c.seq[..])).collect();
        assert_eq!(got, vec![("a", &b""[..]), ("b", &b"ACGT"[..])]);
    }

    #[test]
    fn empty_last_record_is_kept() {
        for end in ["", "\n", "\r\n", "\n\n"] {
            let text = format!(">a\nACGT\n>b desc{end}");
            for bytes in compressed(text.as_bytes()) {
                let c = read_bytes(&bytes).unwrap();
                let got: Vec<(&str, &[u8])> =
                    c.iter().map(|c| (c.name.as_str(), &c.seq[..])).collect();
                assert_eq!(got, vec![("a", &b"ACGT"[..]), ("b", &b""[..])], "{end:?}");
            }
        }
        // Header lines around the parser's buffer size (64 KiB).
        for n in 65_520..65_545 {
            let text = format!(">a\n{}\n>b\n", "C".repeat(n));
            let c = read_bytes(text.as_bytes()).unwrap();
            assert_eq!((c.len(), c[0].seq.len(), c[1].seq.len()), (2, n, 0));
        }
    }

    /// `text` as it is, and compressed with every codec of this build.
    fn compressed(text: &[u8]) -> Vec<Vec<u8>> {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(text).unwrap();
        let mut bz = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::default());
        bz.write_all(text).unwrap();
        vec![
            text.to_vec(),
            gz.finish().unwrap(),
            bz.finish().unwrap(),
            #[cfg(feature = "xz")]
            {
                let mut xz = liblzma::write::XzEncoder::new(Vec::new(), 6);
                xz.write_all(text).unwrap();
                xz.finish().unwrap()
            },
            #[cfg(feature = "zstd")]
            zstd::encode_all(text, 0).unwrap(),
        ]
    }

    /// Files made of several compressed streams (`pbzip2`, `bgzip`, or `cat`
    /// of compressed files) are read to the end.
    #[test]
    fn every_compressed_stream_is_read() {
        let seq = "ACGTTGCAAC".repeat(30_000);
        let text = format!(">a\n{seq}\n>b\n{seq}\n>c\nGG\n");
        let want = read_bytes(text.as_bytes()).unwrap();
        assert_eq!(want.len(), 3);
        // Cut inside a record, at a record, and with empty streams.
        let cuts = [0, 0, 7, 200_000, seq.len() + 4, text.len() - 1, text.len()];
        let mut streams = vec![Vec::new(); compressed(b"").len()];
        for w in cuts.windows(2) {
            for (all, one) in streams
                .iter_mut()
                .zip(compressed(&text.as_bytes()[w[0]..w[1]]))
            {
                all.extend(one);
            }
        }
        for (i, bytes) in streams.iter().enumerate() {
            assert_eq!(read_bytes(bytes).unwrap(), want, "codec {i}");
        }
        // A file cut short is an error, in the first stream and in a later one.
        for (i, bytes) in streams.iter().enumerate().skip(1) {
            assert!(read_bytes(&bytes[..bytes.len() - 3]).is_err(), "codec {i}");
            assert!(read_bytes(&bytes[..bytes.len() / 2]).is_err(), "codec {i}");
        }
    }

    #[test]
    fn rejects_non_fasta() {
        assert!(matches!(read_bytes(b"ACGT\n"), Err(IoError::Parse { .. })));
        assert!(matches!(
            read_bytes(b"@r\nACGT\n+\nIIII\n"),
            Err(IoError::Unsupported { .. })
        ));
        assert!(matches!(
            read_bytes(&0x1A41_2743_u32.to_le_bytes()),
            Err(IoError::Unsupported { .. })
        ));
        assert!(matches!(
            read_bytes(b">\nACGT\n"),
            Err(IoError::Parse { .. })
        ));
    }
}
