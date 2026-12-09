//! Sequential FASTA reader (plain, gzip/bgzip, bzip2, xz, zstd, stdin) built
//! on `needletail`. xz and zstd need the crate features of the same names
//! (default on).
//!
//! Records are handed out as read ([`RawContig`]); normalization
//! ([`RawContig::normalize`]) is left to the caller so that it can run on
//! worker threads. The contig name is the header up to the first whitespace.

use std::fs::File;
use std::io::{self, Cursor, Read};
use std::path::Path;

use cpgisle_core::seq::{MaskPolicy, NormalizeReport, normalize};
use needletail::FastxReader;
use needletail::errors::ParseErrorKind;
use needletail::parser::Format;

use super::InputFormat;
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

/// Streaming FASTA reader yielding [`RawContig`]s.
pub struct FastaReader {
    inner: Option<Box<dyn FastxReader>>,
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
        match sniff(&head) {
            Sniffed::Empty => {
                return Ok(Self {
                    inner: None,
                    input: input.to_owned(),
                    record: 0,
                });
            }
            Sniffed::TwoBit if format == InputFormat::Auto => {
                return Err(unsupported(
                    "2bit input needs random access; standard input is not supported",
                ));
            }
            Sniffed::Fastq => {
                return Err(unsupported("FASTQ input is not supported; expected FASTA"));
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
            Sniffed::Unknown if format == InputFormat::Auto => {
                return Err(IoError::Parse {
                    input: input.to_owned(),
                    msg: "not a FASTA file (expected '>' or compressed FASTA)".to_owned(),
                });
            }
            _ => {}
        }
        let stream: Box<dyn Read + Send> = Box::new(Cursor::new(head).chain(reader));
        match needletail::parse_fastx_reader(stream) {
            Ok(inner) => Ok(Self {
                inner: Some(inner),
                input: input.to_owned(),
                record: 0,
            }),
            Err(e) if e.kind == ParseErrorKind::EmptyFile => Ok(Self {
                inner: None,
                input: input.to_owned(),
                record: 0,
            }),
            Err(e) => Err(IoError::Parse {
                input: input.to_owned(),
                msg: e.to_string(),
            }),
        }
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
        if rec.format() != Format::Fasta {
            self.inner = None;
            return Some(Err(
                self.parse_err("FASTQ input is not supported; expected FASTA")
            ));
        }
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
