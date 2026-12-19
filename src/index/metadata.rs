/// Index metadata: header, genome names, statistics.

use anyhow::Result;
use serde::{Deserialize, Serialize};
use std::path::Path;

use crate::index::dbg::DbgResult;
use crate::index::unitig::UnitigSet;

/// What kind of sequence the index was built from.
///
/// This is not cosmetic: it decides whether the ABSENCE of a marker carries
/// information. With a whole-genome assembly, a catalogued gene that fails to
/// align is evidence the gene is deleted — which is itself a resistance
/// mechanism (whole-*katG* deletion confers isoniazid resistance). With a
/// targeted amplicon panel, the same silence only means the gene was never
/// amplified; with a low-biomass clinical specimen, it may only mean coverage
/// was too thin. Inferring "deleted" in those two cases would manufacture a
/// resistance call out of missing data, so the mode is recorded at build time
/// and honoured automatically by `dragon type`.
#[derive(Serialize, Deserialize, Debug, Clone, Copy, PartialEq, Eq, Default)]
#[serde(rename_all = "kebab-case")]
pub enum InputMode {
    /// Whole-genome assemblies. Marker absence is interpretable as deletion.
    #[default]
    Assembly,
    /// Targeted amplicon sequencing. Only the amplified regions are present, so
    /// absence is uninformative.
    Amplicon,
    /// Reads straight from a clinical/metagenomic specimen, where the target
    /// organism may be a small fraction of the sample. Absence is uninformative.
    Clinical,
}

impl InputMode {
    /// Whether a marker that fails to align may be reported as deleted.
    ///
    /// Only whole-genome input licenses that inference; for the other modes the
    /// honest answer is "not assessed".
    pub fn absence_is_evidence(self) -> bool {
        matches!(self, InputMode::Assembly)
    }

    /// Whether this index's stored genome paths reconstruct an actual genome.
    ///
    /// Dragon stores ONE PATH PER INPUT FILE, walked in input order. For an
    /// assembly that walk reconstructs the genome, because the contigs are the
    /// genome in order. For reads it is a concatenation of thousands of
    /// independent read-paths in read order, so extracting a window from it
    /// yields a chimera — measured at coverage 1.000 and 58% identity on real
    /// CRyPTIC reads. The aligner uses this to decide whether it may build a
    /// reference from the path or must assemble one from the unitigs the seeds
    /// hit (`query::direct_align::unitig_local_reference`).
    ///
    /// Kept separate from [`Self::absence_is_evidence`] even though the two
    /// currently agree: they answer different questions, and coupling them
    /// would silently break if a mode were added where only one holds.
    pub fn path_reconstructs_a_genome(self) -> bool {
        matches!(self, InputMode::Assembly)
    }

    /// Default minimum k-mer multiplicity (GGCAT `-s`) for this input kind.
    ///
    /// Assemblies carry no read errors, so every k-mer is real (1). Amplicons
    /// are sequenced to great depth over a narrow target, so error k-mers can be
    /// filtered aggressively (3). Clinical specimens are the hard case: the
    /// organism may sit at very low abundance, so filtering hard would delete
    /// the signal along with the errors — 2 removes singleton errors while
    /// keeping genuinely low-coverage targets.
    pub fn default_min_abundance(self) -> usize {
        match self {
            InputMode::Assembly => 1,
            InputMode::Amplicon => 3,
            InputMode::Clinical => 2,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            InputMode::Assembly => "assembly",
            InputMode::Amplicon => "amplicon",
            InputMode::Clinical => "clinical",
        }
    }
}

#[derive(Serialize, Deserialize, Debug)]
pub struct IndexMetadata {
    pub version: String,
    pub kmer_size: usize,
    pub num_genomes: usize,
    pub num_unitigs: usize,
    pub total_unitig_bases: u64,
    pub genome_names: Vec<String>,
    /// How the input was produced. Defaults to `Assembly` so indices built
    /// before this field existed keep their previous behaviour.
    #[serde(default)]
    pub input_mode: InputMode,
}

/// Write index metadata to disk.
pub fn write_metadata(
    output_dir: &Path,
    dbg_result: &DbgResult,
    unitigs: &UnitigSet,
) -> Result<()> {
    write_metadata_with_mode(output_dir, dbg_result, unitigs, InputMode::default())
}

/// As [`write_metadata`], recording the input kind the index was built from.
pub fn write_metadata_with_mode(
    output_dir: &Path,
    dbg_result: &DbgResult,
    unitigs: &UnitigSet,
    input_mode: InputMode,
) -> Result<()> {
    let metadata = IndexMetadata {
        version: env!("CARGO_PKG_VERSION").to_string(),
        kmer_size: dbg_result.kmer_size,
        num_genomes: dbg_result.num_genomes,
        num_unitigs: dbg_result.num_unitigs,
        total_unitig_bases: unitigs.total_bases(),
        genome_names: Vec::new(), // Populated during path building
        input_mode,
    };

    let meta_path = output_dir.join("metadata.json");
    let json = serde_json::to_string_pretty(&metadata)?;
    std::fs::write(&meta_path, json)?;

    log::info!("Metadata written to {:?}", meta_path);
    Ok(())
}

/// Load index metadata.
pub fn load_metadata(index_dir: &Path) -> Result<IndexMetadata> {
    let meta_path = index_dir.join("metadata.json");
    let json = std::fs::read_to_string(&meta_path)?;
    let metadata: IndexMetadata = serde_json::from_str(&json)?;
    Ok(metadata)
}
