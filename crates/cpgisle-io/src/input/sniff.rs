//! Content sniffing: recognise compression and sequence formats from the
//! first bytes of a stream (DESIGN §9), never from file extensions.

/// What the leading bytes of a stream look like.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sniffed {
    /// gzip (including bgzip).
    Gzip,
    /// bzip2.
    Bzip2,
    /// xz.
    Xz,
    /// Zstandard.
    Zstd,
    /// UCSC 2bit (either byte order).
    TwoBit,
    /// Uncompressed FASTA (`>`).
    Fasta,
    /// Uncompressed FASTQ (`@`).
    Fastq,
    /// No bytes at all.
    Empty,
    /// Anything else.
    Unknown,
}

/// Number of leading bytes [`sniff`] needs at most.
pub const SNIFF_LEN: usize = 6;

/// Classify a stream from its first bytes (`head` may be shorter than
/// [`SNIFF_LEN`] if the stream is short).
pub fn sniff(head: &[u8]) -> Sniffed {
    match head {
        [] => Sniffed::Empty,
        [0x1f, 0x8b, ..] => Sniffed::Gzip,
        [b'B', b'Z', b'h', ..] => Sniffed::Bzip2,
        [0xfd, b'7', b'z', b'X', b'Z', 0x00, ..] => Sniffed::Xz,
        [0x28, 0xb5, 0x2f, 0xfd, ..] => Sniffed::Zstd,
        [0x43, 0x27, 0x41, 0x1a, ..] | [0x1a, 0x41, 0x27, 0x43, ..] => Sniffed::TwoBit,
        [b'>', ..] => Sniffed::Fasta,
        [b'@', ..] => Sniffed::Fastq,
        _ => Sniffed::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn magic_bytes() {
        assert_eq!(sniff(b""), Sniffed::Empty);
        assert_eq!(sniff(&[0x1f, 0x8b, 8, 4]), Sniffed::Gzip);
        assert_eq!(sniff(b"BZh91AY"), Sniffed::Bzip2);
        assert_eq!(sniff(&[0xfd, b'7', b'z', b'X', b'Z', 0]), Sniffed::Xz);
        assert_eq!(sniff(&[0x28, 0xb5, 0x2f, 0xfd]), Sniffed::Zstd);
        assert_eq!(sniff(&0x1A41_2743_u32.to_le_bytes()), Sniffed::TwoBit);
        assert_eq!(sniff(&0x1A41_2743_u32.to_be_bytes()), Sniffed::TwoBit);
        assert_eq!(sniff(b">chr1"), Sniffed::Fasta);
        assert_eq!(sniff(b"@read"), Sniffed::Fastq);
        assert_eq!(sniff(b"ACGT"), Sniffed::Unknown);
        assert_eq!(sniff(&[0x1f]), Sniffed::Unknown);
    }
}
