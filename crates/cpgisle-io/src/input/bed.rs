//! Island BED and chrom-sizes readers for `cpgisle annotate` (DESIGN §11).
//!
//! BED: the first three whitespace-separated columns (`chrom start end`,
//! 0-based half-open); other columns are ignored, as are blank lines and
//! `#`, `track` and `browser` lines. Chrom sizes: `name size` per line (a
//! `.fai` index works too).

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::error::IoError;

/// Islands of a BED file, grouped by contig.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct IslandBed {
    /// Islands per contig, sorted by start, then end.
    pub by_contig: HashMap<String, Vec<(u64, u64)>>,
    /// Contig names in order of first appearance.
    pub order: Vec<String>,
    /// Number of islands.
    pub count: usize,
}

/// Read an island BED file (`-` = standard input).
///
/// # Errors
/// If the file cannot be read, is compressed, or a line is malformed
/// (fewer than three columns, non-numeric or empty interval).
pub fn read_islands(path: &Path) -> Result<IslandBed, IoError> {
    parse_islands(open(path)?, &path.display().to_string())
}

/// Parse an island BED stream; `name` labels errors.
///
/// # Errors
/// As [`read_islands`].
pub fn parse_islands(input: impl BufRead, name: &str) -> Result<IslandBed, IoError> {
    let mut bed = IslandBed::default();
    for_each_line(input, |line_no, fields| {
        let [chrom, start, end] = fields[..] else {
            return Err(format!(
                "line {line_no}: expected at least 3 columns (chrom start end)"
            ));
        };
        let num = |s: &str, what: &str| {
            s.parse::<u64>()
                .map_err(|_| format!("line {line_no}: {what} '{s}' is not a non-negative integer"))
        };
        let (s, e) = (num(start, "start")?, num(end, "end")?);
        if s >= e {
            return Err(format!(
                "line {line_no}: empty interval {chrom}:{s}-{e} (start must be < end)"
            ));
        }
        if !bed.by_contig.contains_key(chrom) {
            bed.order.push(chrom.to_owned());
        }
        bed.by_contig
            .entry(chrom.to_owned())
            .or_default()
            .push((s, e));
        bed.count += 1;
        Ok(())
    })
    .map_err(|e| e.into_io(name))?;
    for v in bed.by_contig.values_mut() {
        v.sort_unstable();
    }
    Ok(bed)
}

/// Read a chrom-sizes file (`name size` per line; `.fai` works too), in
/// file order.
///
/// # Errors
/// If the file cannot be read, a line is malformed, or a name repeats.
pub fn read_chrom_sizes(path: &Path) -> Result<Vec<(String, u64)>, IoError> {
    parse_chrom_sizes(open(path)?, &path.display().to_string())
}

/// Parse a chrom-sizes stream; `name` labels errors.
///
/// # Errors
/// As [`read_chrom_sizes`].
pub fn parse_chrom_sizes(input: impl BufRead, name: &str) -> Result<Vec<(String, u64)>, IoError> {
    let mut out = Vec::new();
    let mut seen = HashMap::new();
    for_each_line(input, |line_no, fields| {
        let [chrom, size, ..] = fields[..] else {
            return Err(format!("line {line_no}: expected 'name size'"));
        };
        let size = size
            .parse::<u64>()
            .map_err(|_| format!("line {line_no}: size '{size}' is not a non-negative integer"))?;
        if let Some(prev) = seen.insert(chrom.to_owned(), line_no) {
            return Err(format!(
                "line {line_no}: contig '{chrom}' already listed on line {prev}"
            ));
        }
        out.push((chrom.to_owned(), size));
        Ok(())
    })
    .map_err(|e| e.into_io(name))?;
    Ok(out)
}

/// Open a file (`-` = standard input).
fn open(path: &Path) -> Result<Box<dyn BufRead>, IoError> {
    if path.as_os_str() == "-" {
        return Ok(Box::new(BufReader::new(io::stdin().lock())));
    }
    let f = File::open(path).map_err(|source| IoError::Open {
        path: path.display().to_string(),
        source,
    })?;
    Ok(Box::new(BufReader::new(f)))
}

enum LineError {
    Io(io::Error),
    Parse(String),
    Compressed,
}

impl LineError {
    fn into_io(self, input: &str) -> IoError {
        match self {
            Self::Io(source) => IoError::Parse {
                input: input.to_owned(),
                msg: source.to_string(),
            },
            Self::Parse(msg) => IoError::Parse {
                input: input.to_owned(),
                msg,
            },
            Self::Compressed => IoError::Unsupported {
                input: input.to_owned(),
                msg: "compressed BED/sizes files are not supported yet; decompress first"
                    .to_owned(),
            },
        }
    }
}

/// Call `f(line_no, fields)` for every data line, skipping blank, `#`,
/// `track` and `browser` lines. Only the first three fields are passed.
fn for_each_line(
    mut reader: impl BufRead,
    mut f: impl FnMut(usize, Vec<&str>) -> Result<(), String>,
) -> Result<(), LineError> {
    if reader
        .fill_buf()
        .map_err(LineError::Io)?
        .starts_with(&[0x1f, 0x8b])
    {
        return Err(LineError::Compressed);
    }
    let mut line = String::new();
    let mut line_no = 0;
    loop {
        line.clear();
        if reader.read_line(&mut line).map_err(LineError::Io)? == 0 {
            return Ok(());
        }
        line_no += 1;
        let fields: Vec<&str> = line.split_whitespace().take(3).collect();
        match fields.first() {
            None | Some(&("track" | "browser")) => continue,
            Some(f) if f.starts_with('#') => continue,
            Some(_) => {}
        }
        f(line_no, fields).map_err(LineError::Parse)?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn islands(text: &str) -> Result<IslandBed, IoError> {
        parse_islands(text.as_bytes(), "t.bed")
    }

    #[test]
    fn islands_are_grouped_and_sorted() {
        let bed =
            islands("track name=x\n# c\nchr2\t50\t60\tcgi\nchr1 5 9\n\nchr2\t10\t20\n").unwrap();
        assert_eq!(bed.order, vec!["chr2", "chr1"]);
        assert_eq!(bed.by_contig["chr2"], vec![(10, 20), (50, 60)]);
        assert_eq!(bed.count, 3);
    }

    #[test]
    fn bad_islands_are_errors() {
        for (text, msg) in [
            ("chr1\t5\n", "t.bed: line 1: expected at least 3 columns"),
            ("x 1 2\nchr1\t5\t5\n", "line 2: empty interval chr1:5-5"),
            ("chr1\t-1\t5\n", "start '-1'"),
        ] {
            let e = islands(text).unwrap_err().to_string();
            assert!(e.contains(msg), "{text:?}: {e}");
        }
        let e = parse_islands(&b"\x1f\x8bxx"[..], "t.bed.gz").unwrap_err();
        assert!(e.to_string().contains("compressed"), "{e}");
    }

    #[test]
    fn chrom_sizes_and_fai() {
        let sizes = |t: &str| parse_chrom_sizes(t.as_bytes(), "s");
        assert_eq!(
            sizes("chr1\t100\nchr2\t50\t6\t60\t61\n").unwrap(),
            vec![("chr1".to_owned(), 100), ("chr2".to_owned(), 50)]
        );
        let e = sizes("a 1\na 2\n").unwrap_err().to_string();
        assert!(e.contains("already listed on line 1"), "{e}");
    }
}
