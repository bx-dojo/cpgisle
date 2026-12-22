//! Features held back until the k-mers of the whole input are counted
//! (`--measures kmer`, DESIGN §8.6). Shared by the binary's runner and
//! `cpgisle-web`:
//!
//! 1. the first pass [`Held::push`]es each contig's labelled features and its
//!    islands' bases instead of writing them,
//! 2. [`Held::table`] collects the islands' k-mers; the caller counts them in
//!    a second pass over the input,
//! 3. [`Held::fill`] sets the copy numbers and [`Held::write`] writes
//!    everything.

use anyhow::Context;
use cpgisle_core::CoreError;
use cpgisle_core::measures::{IslandBases, KmerTable, kmer_size};
use cpgisle_core::region::{Feature, FeatureLabels};
use cpgisle_io::output::FeatureWriter;
use rayon::prelude::*;

/// One contig's features, ready but for the copy numbers.
#[derive(Debug)]
pub struct HeldContig {
    /// Contig name.
    pub name: String,
    /// Features in output order.
    pub features: Vec<Feature>,
    /// Their labels.
    pub labels: Vec<FeatureLabels>,
    /// Bases of the islands among `features`.
    pub bases: IslandBases,
}

/// The features of a run, in output order.
#[derive(Debug, Default)]
pub struct Held {
    contigs: Vec<HeldContig>,
    /// Total length of the sequences whose k-mers are counted
    /// (`AdmissionReport::counted_len`); sets the k-mer length.
    pub counted_len: u64,
}

impl Held {
    /// Hold the next contig.
    pub fn push(&mut self, contig: HeldContig) {
        self.contigs.push(contig);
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

    /// Write every contig.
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
