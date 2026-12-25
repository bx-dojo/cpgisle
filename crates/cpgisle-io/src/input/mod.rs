//! Sequence input (DESIGN §9).
//!
//! [`open_source`] sniffs a file's content and picks the reader:
//!
//! | content | index files | reader |
//! |---|---|---|
//! | 2bit | none | [`twobit::TwoBitFile`] (random access) |
//! | plain FASTA | `<path>.fai` | [`fai::IndexedFasta`] (random access) |
//! | bgzip FASTA | `<path>.fai` and `<path>.gzi` | [`fai::IndexedFasta`] (random access) |
//! | FASTA, gzip/bzip2/xz/zstd, stdin | none | [`FastaReader`] (sequential) |

pub mod bed;
mod decompress;
pub mod fai;
pub mod fasta;
pub mod sniff;
pub mod twobit;

use std::fmt::Debug;
use std::fs::File;
use std::io::{self, Read, Seek};
use std::path::{Path, PathBuf};

pub use fasta::{Contig, FastaReader, RawContig};

use cpgisle_core::seq::{MaskPolicy, NormalizeReport};
use rayon::prelude::*;

use crate::error::IoError;
use sniff::{Sniffed, sniff};

/// Input format selection (`--input-format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InputFormat {
    /// Detect from content.
    #[default]
    Auto,
    /// FASTA (plain or compressed, optionally indexed).
    Fasta,
    /// UCSC 2bit.
    TwoBit,
}

/// A readable, seekable byte stream.
pub trait ReadSeek: Read + Seek + Send {}

impl<T: Read + Seek + Send> ReadSeek for T {}

/// The bytes of a file that can be opened any number of times, e.g. once per
/// worker thread. Random-access readers ([`twobit::TwoBitFile`]) read through
/// it, so they work on files on disk ([`PathSource`]) and on other storage
/// (`cpgisle-web` reads browser `File`s).
pub trait ByteSource: Send + Sync + Debug {
    /// Name of the source, for messages.
    fn name(&self) -> &str;

    /// Size in bytes.
    ///
    /// # Errors
    /// If the size cannot be determined.
    fn size(&self) -> io::Result<u64>;

    /// A new stream positioned at the start.
    ///
    /// # Errors
    /// If the source cannot be opened.
    fn open(&self) -> io::Result<Box<dyn ReadSeek>>;
}

/// A file on disk.
#[derive(Debug, Clone)]
pub struct PathSource {
    path: PathBuf,
    name: String,
}

impl PathSource {
    /// The file at `path`.
    pub fn new(path: &Path) -> Self {
        Self {
            path: path.to_owned(),
            name: path.display().to_string(),
        }
    }
}

impl ByteSource for PathSource {
    fn name(&self) -> &str {
        &self.name
    }

    fn size(&self) -> io::Result<u64> {
        Ok(std::fs::metadata(&self.path)?.len())
    }

    fn open(&self) -> io::Result<Box<dyn ReadSeek>> {
        Ok(Box::new(File::open(&self.path)?))
    }
}

/// Name and length of a contig of a random-access input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigInfo {
    /// Contig name.
    pub name: String,
    /// Length in bases.
    pub len: u64,
}

/// An input whose contig list is known up front and whose contigs can be
/// read in any order, from any thread (DESIGN §8.2).
pub trait RandomAccess: Send + Sync + Debug {
    /// Name of the input (its path).
    fn input(&self) -> &str;

    /// Short description of the format, for logs.
    fn kind(&self) -> &'static str;

    /// The contigs, in file order.
    fn contigs(&self) -> &[ContigInfo];

    /// Read contig `i` (an index into [`Self::contigs`]).
    ///
    /// # Errors
    /// If the file cannot be read or does not match its index.
    fn read(&self, i: usize) -> Result<RawContig, IoError>;

    /// Read contig `i` and normalize it, with reading and normalization
    /// split into pieces of about `chunk_size` bases that run in parallel on
    /// the current `rayon` pool (`0` = one piece; DESIGN §8.4). Same result
    /// as [`Self::read`] followed by [`RawContig::normalize`]. The default
    /// does not split.
    ///
    /// # Errors
    /// As [`Self::read`].
    fn read_normalized(
        &self,
        i: usize,
        mask: MaskPolicy,
        chunk_size: u64,
    ) -> Result<Contig, IoError> {
        let _ = chunk_size;
        Ok(self.read(i)?.normalize(mask))
    }
}

/// Allocate `len` bases and fill them in pieces of `chunk_size` bases
/// (rounded up to a multiple of 4, so pieces start on 2bit byte boundaries;
/// `0` = one piece), in parallel on the current `rayon` pool: `fill(start,
/// out)` writes bases `[start, start + out.len())` (normalizing them if the
/// caller asked for it) and reports what normalization changed. On failure,
/// the error of the first failing piece is returned.
pub(crate) fn load_pieces<F>(
    len: usize,
    chunk_size: u64,
    fill: F,
) -> Result<(Vec<u8>, NormalizeReport), IoError>
where
    F: Fn(u64, &mut [u8]) -> Result<NormalizeReport, IoError> + Sync,
{
    let mut seq = vec![0u8; len];
    let size = match usize::try_from(chunk_size) {
        Ok(0) | Err(_) => len,
        Ok(c) => c.next_multiple_of(4).min(len),
    }
    .max(1);
    let run = |(k, piece): (usize, &mut [u8])| fill((k * size) as u64, piece);
    let reports: Vec<_> = if size >= len {
        seq.chunks_mut(size).enumerate().map(run).collect()
    } else {
        seq.par_chunks_mut(size).enumerate().map(run).collect()
    };
    let mut report = NormalizeReport::default();
    for r in reports {
        report.merge(&r?);
    }
    Ok((seq, report))
}

/// An opened input.
#[derive(Debug)]
pub enum Source {
    /// Read front to back.
    Stream(FastaReader),
    /// Random access.
    Indexed(Box<dyn RandomAccess>),
}

impl Source {
    /// Name of the input (path or `-`).
    pub fn input(&self) -> &str {
        match self {
            Self::Stream(r) => r.input(),
            Self::Indexed(r) => r.input(),
        }
    }

    /// The contigs in file order, whichever way the input is read.
    pub fn into_records(self) -> Box<dyn Iterator<Item = Result<RawContig, IoError>> + Send> {
        match self {
            Self::Stream(r) => Box::new(r),
            Self::Indexed(r) => Box::new((0..r.contigs().len()).map(move |i| r.read(i))),
        }
    }
}

/// Path with `ext` appended (`hg38.fa` → `hg38.fa.fai`).
fn with_suffix(path: &Path, ext: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

/// True if a gzip stream starts with a BGZF header (an extra field with the
/// `BC` subfield).
pub fn is_bgzf(head: &[u8]) -> bool {
    head.len() >= 16
        && head[..4] == [0x1f, 0x8b, 0x08, 0x04]
        && head[12..14] == *b"BC"
        && head[14..16] == [2, 0]
}

/// True if `path` can be read only once, front to back: standard input (`-`),
/// or a pipe such as `<(zcat x.fa.gz)`.
pub fn reads_once(path: &Path) -> bool {
    path.as_os_str() == "-"
        || path == Path::new("/dev/stdin")
        || path.starts_with("/dev/fd")
        || std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

/// Open an input (`-` = standard input) with the best available reader (see
/// the module docs). The file is opened once unless it has an index or is
/// 2bit, so pipes work too.
///
/// # Errors
/// If the file cannot be opened, its content does not match `format`, or an
/// index file next to it is malformed.
pub fn open_source(path: &Path, format: InputFormat) -> Result<Source, IoError> {
    let name = path.display().to_string();
    if path.as_os_str() == "-" {
        if format == InputFormat::TwoBit {
            return Err(IoError::Unsupported {
                input: name,
                msg: "2bit input needs random access; standard input is not supported".into(),
            });
        }
        return FastaReader::open(path, format).map(Source::Stream);
    }
    let mut file = File::open(path).map_err(|source| IoError::Open {
        path: name.clone(),
        source,
    })?;
    let mut head = Vec::with_capacity(16);
    (&mut file).take(16).read_to_end(&mut head)?;
    let sniffed = sniff(&head);
    let once = reads_once(path);
    match (format, sniffed) {
        (InputFormat::Auto | InputFormat::TwoBit, Sniffed::TwoBit) if once => {
            return Err(IoError::Unsupported {
                input: name,
                msg: "2bit input needs random access; a pipe is not supported".into(),
            });
        }
        (InputFormat::Auto | InputFormat::TwoBit, Sniffed::TwoBit) => {
            return Ok(Source::Indexed(Box::new(twobit::TwoBitFile::open(path)?)));
        }
        (InputFormat::TwoBit, _) => {
            return Err(IoError::Parse {
                input: name,
                msg: "not a 2bit file (bad signature)".into(),
            });
        }
        _ => {}
    }
    let fai = with_suffix(path, ".fai");
    if !once && fai.is_file() {
        if sniffed == Sniffed::Fasta {
            return Ok(Source::Indexed(Box::new(fai::IndexedFasta::open(
                path, &fai,
            )?)));
        }
        let gzi = with_suffix(path, ".gzi");
        if is_bgzf(&head) && gzi.is_file() {
            return Ok(Source::Indexed(Box::new(fai::IndexedFasta::open_bgzf(
                path, &fai, &gzi,
            )?)));
        }
    }
    let stream = Box::new(io::Cursor::new(head).chain(file));
    FastaReader::from_reader(stream, &name, format).map(Source::Stream)
}

/// Open an input that is not a file on disk (e.g. a browser `File` in
/// `cpgisle-web`): 2bit is read by random access through `source`, anything
/// else is streamed as FASTA (index files are not looked for).
///
/// # Errors
/// If the source cannot be opened or its content does not match `format`.
pub fn open_byte_source(
    source: Box<dyn ByteSource>,
    format: InputFormat,
) -> Result<Source, IoError> {
    let name = source.name().to_owned();
    let open = |s: &dyn ByteSource| {
        s.open().map_err(|e| IoError::Open {
            path: name.clone(),
            source: e,
        })
    };
    let mut head = Vec::with_capacity(16);
    open(source.as_ref())?.take(16).read_to_end(&mut head)?;
    match (format, sniff(&head)) {
        (InputFormat::Auto | InputFormat::TwoBit, Sniffed::TwoBit) => {
            return Ok(Source::Indexed(Box::new(twobit::TwoBitFile::from_source(
                source,
            )?)));
        }
        (InputFormat::TwoBit, _) => {
            return Err(IoError::Parse {
                input: name,
                msg: "not a 2bit file (bad signature)".into(),
            });
        }
        _ => {}
    }
    let stream = std::io::BufReader::new(open(source.as_ref())?);
    FastaReader::from_reader(Box::new(stream), &name, format).map(Source::Stream)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn bgzf_header() {
        let mut w = noodles_bgzf::io::Writer::new(Vec::new());
        w.write_all(b">a\nACGT\n").unwrap();
        let bgzf = w.finish().unwrap();
        assert!(is_bgzf(&bgzf));
        let mut gz = flate2_like_gzip();
        assert!(!is_bgzf(&gz));
        gz.truncate(3);
        assert!(!is_bgzf(&gz));
    }

    /// A plain gzip header (no extra field).
    fn flate2_like_gzip() -> Vec<u8> {
        vec![
            0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0xff, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        ]
    }

    fn dir_with(files: &[(&str, &[u8])]) -> tempfile::TempDir {
        let dir = tempfile::tempdir().unwrap();
        for (name, bytes) in files {
            File::create(dir.path().join(name))
                .unwrap()
                .write_all(bytes)
                .unwrap();
        }
        dir
    }

    fn records(path: &Path, format: InputFormat) -> (bool, Vec<(String, Vec<u8>)>) {
        let src = open_source(path, format).unwrap();
        let indexed = matches!(src, Source::Indexed(_));
        let recs = src
            .into_records()
            .map(|r| r.map(|r| (r.name, r.seq)))
            .collect::<Result<_, _>>()
            .unwrap();
        (indexed, recs)
    }

    #[test]
    fn genome_fixture_is_identical_in_every_format() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data");
        let plain = FastaReader::open(&data.join("genome.fa"), InputFormat::Auto)
            .unwrap()
            .map(|r| r.map(|r| (r.name, r.seq)))
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(plain.len(), 5);
        for (file, indexed) in [
            ("genome.fa", true),
            ("genome.fa.gz", true),
            ("genome.2bit", true),
            ("genome.fa.bz2", false),
            #[cfg(feature = "xz")]
            ("genome.fa.xz", false),
            #[cfg(feature = "zstd")]
            ("genome.fa.zst", false),
        ] {
            let got = records(&data.join(file), InputFormat::Auto);
            // 2bit keeps N blocks uppercase and the FASTA has no lowercase n.
            assert_eq!(got, (indexed, plain.clone()), "{file}");
        }
    }

    #[test]
    fn byte_source_reads_like_a_path() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data");
        for (file, indexed) in [
            ("genome.fa", false),
            ("genome.fa.gz", false),
            ("genome.fa.bz2", false),
            ("genome.2bit", true),
        ] {
            let path = data.join(file);
            let src =
                open_byte_source(Box::new(PathSource::new(&path)), InputFormat::Auto).unwrap();
            assert_eq!(matches!(src, Source::Indexed(_)), indexed, "{file}");
            let got: Vec<_> = src
                .into_records()
                .map(|r| r.map(|r| (r.name, r.seq)))
                .collect::<Result<_, _>>()
                .unwrap();
            let (_, want) = records(&path, InputFormat::Auto);
            assert_eq!(got, want, "{file}");
        }
        let fa = Box::new(PathSource::new(&data.join("genome.fa")));
        let e = open_byte_source(fa, InputFormat::TwoBit).unwrap_err();
        assert!(e.to_string().contains("not a 2bit file"), "{e}");
    }

    /// A path that can be read only once, such as `<(cat x.fa)`.
    #[cfg(unix)]
    #[test]
    fn reads_a_named_pipe() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data");
        let dir = tempfile::tempdir().unwrap();
        let pipe = dir.path().join("pipe");
        let made = std::process::Command::new("mkfifo").arg(&pipe).status();
        assert!(made.unwrap().success());
        assert!(reads_once(&pipe) && reads_once(Path::new("-")));
        // Files in shared memory are ordinary files.
        assert!(reads_once(Path::new("/dev/stdin")) && !reads_once(Path::new("/dev/shm/x.fa")));
        assert!(!reads_once(&data.join("genome.fa")) && !reads_once(Path::new("missing.fa")));
        let feed = |file: &str| {
            let (bytes, pipe) = (std::fs::read(data.join(file)).unwrap(), pipe.clone());
            std::thread::spawn(move || {
                // The reader may close the pipe early (2bit).
                let _ = std::fs::write(pipe, bytes);
            })
        };
        let (_, want) = records(&data.join("genome.fa"), InputFormat::Auto);
        for file in ["genome.fa", "genome.fa.gz", "genome.fa.bz2"] {
            let writer = feed(file);
            let got = records(&pipe, InputFormat::Auto);
            assert_eq!(got, (false, want.clone()), "{file}");
            writer.join().unwrap();
        }
        let writer = feed("genome.2bit");
        let e = open_source(&pipe, InputFormat::Auto).unwrap_err();
        assert!(e.to_string().contains("a pipe is not supported"), "{e}");
        writer.join().unwrap();
    }

    #[test]
    fn picks_the_reader_by_content_and_index() {
        let seqs: [(&str, &[u8]); 2] = [("a", b"ACGTNacgt"), ("b", b"GGCC")];
        let (fa, fai) = fai::tests::fasta_and_fai(&seqs, 4, false);
        let tb = twobit::tests::encode(&seqs, 0, false);
        let dir = dir_with(&[
            ("x.fa", &fa),
            ("y.fa", &fa),
            ("y.fa.fai", fai.as_bytes()),
            ("z.2bit", &tb),
        ]);
        let want: Vec<(String, Vec<u8>)> = seqs
            .iter()
            .map(|(n, s)| ((*n).to_owned(), s.to_vec()))
            .collect();
        for (file, format, indexed) in [
            ("x.fa", InputFormat::Auto, false),
            ("y.fa", InputFormat::Auto, true),
            ("y.fa", InputFormat::Fasta, true),
            ("z.2bit", InputFormat::Auto, true),
            ("z.2bit", InputFormat::TwoBit, true),
        ] {
            let got = records(&dir.path().join(file), format);
            assert_eq!(got, (indexed, want.clone()), "{file}");
        }
        let e = open_source(&dir.path().join("x.fa"), InputFormat::TwoBit).unwrap_err();
        assert!(e.to_string().contains("not a 2bit file"), "{e}");
        let e = open_source(Path::new("-"), InputFormat::TwoBit).unwrap_err();
        assert!(e.to_string().contains("standard input"), "{e}");
    }
}
