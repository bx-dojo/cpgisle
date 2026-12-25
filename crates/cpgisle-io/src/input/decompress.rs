//! Decompression of sequence files. Every codec reads all compressed streams
//! of a file, not only the first: `bgzip` and `pbzip2` write many, and
//! compressed files can be joined with `cat`.

use std::io::{self, Read};

use super::sniff::Sniffed;

/// The uncompressed content of `stream`, whose first bytes were recognised as
/// `codec`. Streams that are not compressed, or whose codec is not part of
/// this build, are passed on as they are.
// Only the zstd decoder can fail to start.
#[cfg_attr(not(feature = "zstd"), allow(clippy::unnecessary_wraps))]
pub(crate) fn decompress(
    codec: Sniffed,
    stream: Box<dyn Read + Send>,
) -> io::Result<Box<dyn Read + Send>> {
    Ok(match codec {
        Sniffed::Gzip => Box::new(flate2::read::MultiGzDecoder::new(stream)),
        Sniffed::Bzip2 => Box::new(bzip2::read::MultiBzDecoder::new(stream)),
        #[cfg(feature = "xz")]
        Sniffed::Xz => Box::new(liblzma::read::XzDecoder::new_multi_decoder(stream)),
        #[cfg(feature = "zstd")]
        Sniffed::Zstd => Box::new(zstd::stream::read::Decoder::new(stream)?),
        _ => stream,
    })
}
