//! Features held back until the k-mers of the whole input are counted
//! (`--measures kmer`, `--max-kmer-copies`; DESIGN §8.6). Shared by the
//! binary's runner and `cpgisle-web`:
//!
//! 1. the first pass [`Held::push`]es each contig's features and its islands'
//!    bases instead of writing them,
//! 2. [`Held::table`] collects the islands' k-mers; the caller counts them in
//!    a second pass over the input,
//! 3. [`Held::fill`] sets the copy numbers,
//! 4. with `--max-kmer-copies`, [`Held::filter`] drops islands; flanks, open
//!    sea and clusters are then added in a third pass ([`Held::annotated`],
//!    [`Held::replace`]),
//! 5. [`Held::label`] assigns the IDs and [`Held::write`] writes everything.

use anyhow::{Context, bail};
use cpgisle_core::CoreError;
use cpgisle_core::measures::{IslandBases, KmerTable, kmer_size};
use cpgisle_core::pipeline::{PipelineOptions, Target, annotate_islands};
use cpgisle_core::region::{Feature, FeatureLabels, IdAssigner};
use cpgisle_io::output::FeatureWriter;
use rayon::prelude::*;

/// One contig's features, ready but for the copy numbers and IDs.
#[derive(Debug)]
pub struct HeldContig {
    /// Contig name.
    pub name: String,
    /// Contig length (bp).
    pub len: u64,
    /// Features in output order.
    pub features: Vec<Feature>,
    /// Bases of the islands among `features`.
    pub bases: IslandBases,
    /// Labels of `features`, set by [`Held::label`].
    pub labels: Vec<FeatureLabels>,
}

/// The features of a run, in output order.
#[derive(Debug, Default)]
pub struct Held {
    contigs: Vec<HeldContig>,
    /// Total length of the sequences whose k-mers are counted
    /// (`AdmissionReport::counted_len`); sets the k-mer length.
    pub counted_len: u64,
}

/// What [`Held::filter`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Filtered {
    /// Islands before the filter.
    pub islands: usize,
    /// Islands dropped.
    pub dropped: usize,
    /// Of these, islands without a copy number.
    pub without_value: usize,
}

impl Filtered {
    /// The message for the user; `max` is the cut-off.
    pub fn message(&self, max: f64) -> String {
        format!(
            "--max-kmer-copies {max}: {} of {} islands dropped, {} of them without a k-mer copy \
             number",
            self.dropped, self.islands, self.without_value
        )
    }
}

impl Held {
    /// Hold the next contig.
    pub fn push(&mut self, contig: HeldContig) {
        self.contigs.push(contig);
    }

    /// The contigs held, in output order.
    pub fn contigs(&self) -> &[HeldContig] {
        &self.contigs
    }

    /// The table of the islands' k-mers, to be counted over the input.
    ///
    /// # Errors
    /// If there are too many distinct k-mers.
    pub fn table(&self) -> Result<KmerTable, CoreError> {
        let bases: Vec<&IslandBases> = self.contigs.iter().map(|c| &c.bases).collect();
        KmerTable::new(kmer_size(self.counted_len), &bases)
    }

    /// Set the copy numbers from the counted `table`, in parallel on the
    /// current `rayon` pool.
    pub fn fill(&mut self, table: &KmerTable) {
        self.contigs
            .par_iter_mut()
            .for_each(|c| table.fill(&mut c.features, &c.bases));
    }

    /// Keep the islands with a copy number of at most `max`; those without
    /// one are dropped. The features must be islands only
    /// ([`PipelineOptions::islands_only`]).
    pub fn filter(&mut self, max: f64) -> Filtered {
        let mut f = Filtered {
            islands: 0,
            dropped: 0,
            without_value: 0,
        };
        for c in &mut self.contigs {
            let before = c.features.len();
            c.features.retain(|x| {
                f.without_value += usize::from(x.measures.kmer_copies.is_none());
                x.measures.kmer_copies.is_some_and(|copies| copies <= max)
            });
            f.islands += before;
            f.dropped += before - c.features.len();
        }
        f
    }

    /// The features of a contig, read again, with the flanks, open sea and
    /// clusters of its islands.
    ///
    /// # Errors
    /// If the contig is not the one read in the first pass.
    pub fn annotated(
        &self,
        name: &str,
        target: &Target,
        opts: &PipelineOptions,
    ) -> anyhow::Result<Vec<Feature>> {
        match self.contigs.get(target.contig_idx as usize) {
            Some(c) if c.name == name && c.len == target.len => {
                Ok(annotate_islands(target, c.features.clone(), opts))
            }
            _ => bail!("contig {name}: the input changed while it was being read"),
        }
    }

    /// Replace the features of every contig.
    ///
    /// # Errors
    /// If the number of contigs is not that of the first pass.
    pub fn replace(&mut self, features: Vec<Vec<Feature>>) -> anyhow::Result<()> {
        if features.len() != self.contigs.len() {
            bail!("the input changed while it was being read");
        }
        for (c, f) in self.contigs.iter_mut().zip(features) {
            c.features = f;
        }
        Ok(())
    }

    /// Assign the IDs, in output order.
    pub fn label(&mut self) {
        let mut ids = IdAssigner::new();
        for c in &mut self.contigs {
            c.labels = ids.assign(&c.features);
        }
    }

    /// Write every contig; the IDs must have been assigned.
    ///
    /// # Errors
    /// On write failure.
    pub fn write(&self, writer: &mut dyn FeatureWriter) -> anyhow::Result<()> {
        for c in &self.contigs {
            writer
                .write_contig(&c.name, &c.features, &c.labels)
                .context("writing output")?;
        }
        Ok(())
    }
}

/// The log message after the second pass.
pub fn kmer_message(table: &KmerTable, counted: u64) -> String {
    format!(
        "k-mer copy numbers: k = {}, {} distinct island k-mers, {counted} k-mers counted",
        table.k(),
        table.len()
    )
}
