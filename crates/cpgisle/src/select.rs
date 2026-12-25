//! Contig selection (DESIGN §11, Sequence options) and admission: which
//! contigs of the inputs are processed, in which order, under which index.
//! Shared by the threaded runner of the binary and by `cpgisle-web`, so both
//! admit exactly the same contigs.

use std::collections::HashSet;

use anyhow::anyhow;
use regex::Regex;
use tracing::debug;

use crate::config::ContigSelection;

/// Resolved contig selection.
#[derive(Debug, Clone)]
pub struct Selection {
    /// Requested names, in the order given, and as a set.
    pub names: Option<(Vec<String>, HashSet<String>)>,
    exclude: Option<Regex>,
    /// `--min-contig-length`.
    pub min_length: u64,
    /// With `--measures kmer`: the sequences whose k-mers will be counted.
    /// Their total length is needed, so every input is read to its end.
    counted: Option<CountedNames>,
}

/// Which sequences the k-mer counts cover (DESIGN §8.6): all but those whose
/// name matches `--kmer-exclude-regex`.
#[derive(Debug, Clone, Default)]
struct CountedNames {
    exclude: Option<Regex>,
}

impl Selection {
    /// The sequences whose k-mers are counted: everything in the input except
    /// names matching `exclude`, whatever the contig selection.
    pub fn counted(exclude: Option<&Regex>) -> Self {
        Self {
            names: None,
            exclude: exclude.cloned(),
            min_length: 0,
            counted: None,
        }
    }

    /// Also add up the length of the sequences of
    /// [`Selection::counted`]`(exclude)` ([`AdmissionReport::counted_len`]).
    #[must_use]
    pub fn measuring_counted(mut self, exclude: Option<&Regex>) -> Self {
        self.counted = Some(CountedNames {
            exclude: exclude.cloned(),
        });
        self
    }

    /// The same contigs without measuring what is counted, so that reading
    /// can stop when every requested name was found.
    #[must_use]
    pub fn without_counted(&self) -> Self {
        Self {
            counted: None,
            ..self.clone()
        }
    }

    /// Resolve `sel`; `names_file` is the text of `--contigs-file`, which
    /// the caller reads (one name per line, see [`parse_names`]).
    pub fn resolve(sel: &ContigSelection, names_file: Option<&str>) -> Self {
        let mut names: Option<Vec<String>> = sel.names.clone();
        if let Some(text) = names_file {
            names.get_or_insert_with(Vec::new).extend(parse_names(text));
        }
        let names = names.map(|list| {
            let mut seen = HashSet::new();
            let ordered: Vec<String> = list
                .into_iter()
                .filter(|n| seen.insert(n.clone()))
                .collect();
            (ordered, seen)
        });
        Self {
            names,
            exclude: sel.exclude.clone(),
            min_length: sel.min_length,
            counted: None,
        }
    }

    /// The name-based part of the selection (list and exclusion pattern).
    pub fn accepts_name(&self, name: &str) -> bool {
        self.names
            .as_ref()
            .is_none_or(|(_, set)| set.contains(name))
            && self.exclude.as_ref().is_none_or(|re| !re.is_match(name))
    }
}

/// Names of a `--contigs-file`: one per line; blank lines and `#` comments
/// are ignored; anything after the first whitespace is ignored (so a `.fai`
/// or chrom.sizes file works).
pub fn parse_names(text: &str) -> Vec<String> {
    text.lines()
        .filter_map(|l| l.split_whitespace().next())
        .filter(|n| !n.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

/// Decides, contig by contig in input order, which contigs are processed.
#[derive(Debug)]
pub struct Admission<'a> {
    sel: &'a Selection,
    seen: HashSet<String>,
    /// Requested names not seen yet.
    remaining: Option<HashSet<String>>,
    skipped: u64,
    contig_idx: u32,
    counted_len: u64,
}

/// What [`Admission`] saw once the inputs are read.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AdmissionReport {
    /// Contigs skipped by the selection.
    pub skipped: u64,
    /// Requested names (`--contigs`) never seen, in the order requested.
    pub missing: Vec<String>,
    /// Required contigs (those of an island BED) that the selection accepts
    /// but that are not in the inputs.
    pub absent: Vec<String>,
    /// Total length of the sequences whose k-mers will be counted
    /// ([`Selection::measuring_counted`]; otherwise 0).
    pub counted_len: u64,
}

impl<'a> Admission<'a> {
    /// Start admitting under `sel`.
    pub fn new(sel: &'a Selection) -> Self {
        Self {
            sel,
            seen: HashSet::new(),
            remaining: sel.names.as_ref().map(|(_, set)| set.clone()),
            skipped: 0,
            contig_idx: 0,
            counted_len: 0,
        }
    }

    /// `Some(contig_idx)` if the contig is processed, `None` if the selection
    /// skips it.
    ///
    /// # Errors
    /// If the name was seen before.
    pub fn admit(&mut self, name: &str, len: u64, input: &str) -> anyhow::Result<Option<u32>> {
        if !self.seen.insert(name.to_owned()) {
            return Err(anyhow!(
                "duplicate contig name '{name}' (in {input}); contig names must be unique across inputs"
            ));
        }
        let counted = self.sel.counted.as_ref();
        if counted.is_some_and(|c| c.exclude.as_ref().is_none_or(|re| !re.is_match(name))) {
            self.counted_len += len;
        }
        if !self.sel.accepts_name(name) || len < self.sel.min_length {
            debug!("skipping contig {name} ({len} bp)");
            self.skipped += 1;
            return Ok(None);
        }
        if let Some(rem) = &mut self.remaining {
            rem.remove(name);
        }
        self.contig_idx += 1;
        Ok(Some(self.contig_idx - 1))
    }

    /// Every requested contig was found; nothing else is needed.
    pub fn all_found(&self) -> bool {
        self.sel.counted.is_none() && self.remaining.as_ref().is_some_and(HashSet::is_empty)
    }

    /// Finish; `required` are the contigs of an island BED (`annotate`).
    pub fn done(self, required: &[String]) -> AdmissionReport {
        let missing = match (&self.sel.names, &self.remaining) {
            (Some((ordered, _)), Some(rem)) => ordered
                .iter()
                .filter(|n| rem.contains(*n))
                .cloned()
                .collect(),
            _ => Vec::new(),
        };
        let absent = required
            .iter()
            .filter(|n| self.sel.accepts_name(n) && !self.seen.contains(*n))
            .cloned()
            .collect();
        AdmissionReport {
            skipped: self.skipped,
            missing,
            absent,
            counted_len: self.counted_len,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_file_and_admission() {
        let sel = ContigSelection {
            names: Some(vec!["b".into(), "z".into()]),
            names_file: None,
            exclude: Some(Regex::new("^x").unwrap()),
            min_length: 10,
        };
        let s = Selection::resolve(&sel, Some("# comment\n\nc\t100\nb other\n"));
        let (ordered, _) = s.names.as_ref().unwrap();
        assert_eq!(ordered, &["b", "z", "c"]);
        let mut adm = Admission::new(&s);
        assert_eq!(adm.admit("a", 100, "in").unwrap(), None);
        assert_eq!(adm.admit("b", 100, "in").unwrap(), Some(0));
        assert_eq!(adm.admit("c", 5, "in").unwrap(), None);
        assert!(adm.admit("b", 100, "in2").is_err());
        assert!(!adm.all_found());
        // Required: c was seen; q is not selected; z is selected but absent.
        let report = adm.done(&["c".into(), "q".into(), "z".into()]);
        assert_eq!(report.skipped, 2);
        assert_eq!(report.missing, ["z", "c"]);
        assert_eq!(report.absent, ["z"]);
        assert_eq!(report.counted_len, 0);
    }

    #[test]
    fn counted_length_covers_unselected_contigs() {
        let sel = ContigSelection {
            names: Some(vec!["a".into()]),
            names_file: None,
            exclude: None,
            min_length: 50,
        };
        let alt = Regex::new("_alt$").unwrap();
        let s = Selection::resolve(&sel, None).measuring_counted(Some(&alt));
        let mut adm = Admission::new(&s);
        assert_eq!(adm.admit("a", 100, "in").unwrap(), Some(0));
        // `a` was all that was asked for, but the lengths are still needed.
        assert!(!adm.all_found());
        assert_eq!(adm.admit("b", 10, "in").unwrap(), None);
        assert_eq!(adm.admit("b_alt", 1000, "in").unwrap(), None);
        assert_eq!(adm.done(&[]).counted_len, 110);
        let counted = Selection::counted(Some(&alt));
        assert!(counted.accepts_name("b") && !counted.accepts_name("b_alt"));
    }
}
