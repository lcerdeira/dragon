//! Resistance / genotype catalogue: the reference database that turns Dragon's
//! aligner into a typing engine. One TOML file per organism, versioned.
//!
//! The catalogue is the only organism-specific object in the module — adding a
//! new pathogen means writing a catalogue, not code. See
//! `catalogues/salmonella_typhi.toml` for a worked example and
//! `docs/design/typing-and-genotyping.md` for the schema rationale.

use serde::{Deserialize, Serialize};
use std::path::Path;

/// WHO-style 5-tier confidence grading (also used for non-TB rules; map local
/// schemes onto the nearest tier). `Uncatalogued` is assigned by the caller to
/// changes seen in a catalogued region but absent from the rule set — it never
/// appears in a catalogue file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Grade {
    /// Associated with resistance.
    AssocR,
    /// Associated with resistance — interim.
    AssocRInterim,
    /// Uncertain significance.
    Uncertain,
    /// Not associated with resistance — interim.
    NotAssocRInterim,
    /// Not associated with resistance.
    NotAssocR,
    /// Assigned at runtime for an observed change with no matching rule.
    #[serde(skip)]
    Uncatalogued,
}

impl Grade {
    /// Human-facing label.
    pub fn label(&self) -> &'static str {
        match self {
            Grade::AssocR => "Assoc w/ R",
            Grade::AssocRInterim => "Assoc w/ R - interim",
            Grade::Uncertain => "Uncertain significance",
            Grade::NotAssocRInterim => "Not assoc w/ R - interim",
            Grade::NotAssocR => "Not assoc w/ R",
            Grade::Uncatalogued => "Uncatalogued",
        }
    }

    /// Whether a clinician-facing report should treat this as a resistance call.
    pub fn is_resistant(&self) -> bool {
        matches!(self, Grade::AssocR | Grade::AssocRInterim)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MarkerKind {
    /// Coding sequence — variants are called at the amino-acid level.
    Cds,
    /// Non-coding (e.g. a promoter) — variants are called at nucleotide level.
    Noncoding,
}

/// A structural event class for a rule that fires on a large indel rather than
/// a point change.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StructuralEvent {
    /// The gene/region is absent (coverage below threshold) — e.g. a whole
    /// `katG` deletion → isoniazid resistance.
    GeneDeletion,
    /// The gene is PRESENT (adequately covered at adequate identity) — the
    /// mechanism of acquired resistance genes such as `blaCTX-M`, `mecA` or
    /// `vanA`, where carriage alone confers resistance.
    ///
    /// This is the logical inverse of [`StructuralEvent::GeneDeletion`] and is
    /// what makes an AMRFinderPlus- or ResFinder-style acquired-gene catalogue
    /// expressible: those catalogues are overwhelmingly presence/absence over
    /// thousands of gene families, with point mutations layered on top for a
    /// minority of chromosomal targets.
    ///
    /// Note the asymmetry with gene deletion: absence is only interpretable on
    /// whole-genome input (see [`crate::index::metadata::InputMode`]), whereas
    /// presence is evidence in every input mode — a gene that aligned is there
    /// regardless of whether the sequencing was targeted.
    GenePresence,
    /// A large intragenic deletion (a `Del` run ≥ `min_del_len`).
    LargeDeletion,
    /// Any insertion or deletion within the marker. Corresponds to the WHO
    /// catalogue's `gene@*_indel` loss-of-function rules — the dominant
    /// mechanism for pyrazinamide resistance via `pncA`.
    AnyIndel,
    /// A frameshift anywhere in the marker (`gene@*_fs`).
    Frameshift,
    /// A premature stop codon introduced anywhere in the marker (`gene@*!`).
    Nonsense,
}

/// A single resistance rule, keyed by HGVS or by a structural event.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Rule {
    /// Short protein form for a CDS marker, e.g. `S83F`. Mutually exclusive
    /// with `hgvs_c` / `event`.
    #[serde(default)]
    pub hgvs_p: Option<String>,
    /// Nucleotide form for a non-coding marker, e.g. `c.-15C>T`.
    #[serde(default)]
    pub hgvs_c: Option<String>,
    /// Structural event that triggers this rule (mutually exclusive with the
    /// HGVS keys).
    #[serde(default)]
    pub event: Option<StructuralEvent>,
    /// Minimum deletion length (bases) for a `large_deletion` event.
    #[serde(default)]
    pub min_del_len: Option<usize>,
    /// Drugs / drug classes this variant confers resistance to.
    #[serde(default)]
    pub drugs: Vec<String>,
    pub grade: Grade,
    /// Provenance (PMID, catalogue id, DOI). Required for auditability.
    #[serde(default)]
    pub source: Option<String>,
    /// Primary citation for this specific rule's grading, as a PMID. Kept
    /// separate from `source` (which carries the catalogue or dataset the rule
    /// came from) so a reviewer can check the grade against the paper that
    /// justifies it, one rule at a time.
    #[serde(default)]
    pub pmid: Option<String>,
}

/// A marker: a reference gene / region Dragon aligns with as a query.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Marker {
    pub name: String,
    pub kind: MarkerKind,
    /// Coding strand of the reference gene (`+` or `-`). Informational: the
    /// caller supplies `ref_cds` already on the coding strand.
    #[serde(default = "default_strand")]
    pub strand: char,
    /// Frame offset (0/1/2) of the first base of `ref_cds` relative to codon 1.
    /// Normally 0 because `ref_cds` starts at the CDS.
    #[serde(default)]
    pub frame: usize,
    /// For a non-coding marker, the `c.` coordinate of reference position 0
    /// (e.g. `-30` for a promoter region numbered from -30). Ignored for CDS
    /// markers. Defaults to 1.
    #[serde(default = "default_coord_start")]
    pub coord_start: i64,
    /// The reference coding (or non-coding) sequence — Dragon's query.
    pub ref_cds: String,
    /// Translation table for this marker, stamped from the catalogue's
    /// `translation_table` when the file is parsed. Not written per marker.
    #[serde(default, skip)]
    pub translation_table: crate::typing::genetic_code::TransTable,
    /// Resistance rules for this marker.
    #[serde(default, rename = "rule")]
    pub rules: Vec<Rule>,
}

fn default_strand() -> char {
    '+'
}

fn default_coord_start() -> i64 {
    1
}

/// A lineage/genotype-defining SNP (barcode entry).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Barcode {
    /// Genotype label this SNP defines, e.g. GenoTyphi `4.3.1`.
    pub genotype: String,
    /// Name of the marker (query) this SNP is anchored to.
    pub marker: String,
    /// 0-based position within that marker's reference sequence.
    pub ref_pos: usize,
    /// Derived (genotype-defining) allele.
    pub alt: char,
    /// Parent genotype in a hierarchical scheme (`None` for a top-level clade).
    #[serde(default)]
    pub parent: Option<String>,
}

/// A presence/absence lineage or speciation call anchored to a marker (e.g. a
/// Region of Difference). MTBC speciation uses these: RD9 absent → *M. bovis*
/// / *M. africanum* branch; RD9 present → *M. tuberculosis sensu stricto*.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Presence {
    /// Marker (query) whose presence/absence is tested.
    pub marker: String,
    /// Label assigned when the marker is absent (coverage below threshold).
    #[serde(default)]
    pub absent_genotype: Option<String>,
    /// Label assigned when the marker is present.
    #[serde(default)]
    pub present_genotype: Option<String>,
}

/// A full organism catalogue.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Catalogue {
    pub schema_version: u32,
    pub organism: String,
    #[serde(default)]
    pub taxid: Option<u64>,
    #[serde(default)]
    pub catalogue_version: Option<String>,
    #[serde(default)]
    pub reference: Option<String>,
    /// NCBI translation table for this organism's coding markers.
    ///
    /// Defaults to 11 (bacterial). Mollicutes — *Mycoplasma*, *Mycoplasmoides*,
    /// *Ureaplasma* — MUST declare `translation_table = "4"`, where `TGA` is
    /// tryptophan rather than a stop. Getting this wrong is not cosmetic: it
    /// mistranslates every internal `TGA` as a premature stop, which both
    /// corrupts nearby codon calls and can fire `nonsense` loss-of-function
    /// rules on a perfectly intact gene.
    #[serde(default)]
    pub translation_table: crate::typing::genetic_code::TransTable,
    #[serde(default, rename = "marker")]
    pub markers: Vec<Marker>,
    #[serde(default, rename = "barcode")]
    pub barcodes: Vec<Barcode>,
    #[serde(default, rename = "presence")]
    pub presence: Vec<Presence>,
}

impl Catalogue {
    /// Parse a catalogue from a TOML string.
    pub fn from_toml_str(s: &str) -> Result<Self, toml::de::Error> {
        let mut cat: Self = toml::from_str(s)?;
        for m in &mut cat.markers {
            // Push the organism-wide translation table down onto every marker,
            // so the codon caller can read it without threading the catalogue
            // through.
            m.translation_table = cat.translation_table;
            // Strip whitespace from the reference sequence. A long CDS is
            // naturally written as a wrapped TOML multi-line string, which
            // preserves its newlines — leaving them in would shift every rule
            // position downstream of the first line break and silently produce
            // wrong calls (observed as `D83I` where `S83I` was expected).
            if m.ref_cds.bytes().any(|b| b.is_ascii_whitespace()) {
                m.ref_cds.retain(|c| !c.is_whitespace());
            }
        }
        Ok(cat)
    }

    /// Load a catalogue from a `.toml` file.
    pub fn from_path<P: AsRef<Path>>(path: P) -> anyhow::Result<Self> {
        let s = std::fs::read_to_string(path.as_ref())?;
        let cat = Self::from_toml_str(&s)
            .map_err(|e| anyhow::anyhow!("parsing catalogue {}: {e}", path.as_ref().display()))?;
        Ok(cat)
    }

    /// Find a marker by name.
    pub fn marker(&self, name: &str) -> Option<&Marker> {
        self.markers.iter().find(|m| m.name == name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = r#"
schema_version = 0
organism = "Test organism"
taxid = 1234
catalogue_version = "v0-test"
reference = "REF1"

[[marker]]
name = "gyrA"
kind = "cds"
strand = "+"
frame = 0
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["ciprofloxacin", "nalidixic acid"]
grade = "assoc_r"
source = "PMID:00000000"

[[marker.rule]]
hgvs_p = "S3Y"
drugs = ["ciprofloxacin"]
grade = "assoc_r_interim"

[[barcode]]
genotype = "1.1"
marker = "gyrA"
ref_pos = 4
alt = "T"
parent = "1"
"#;

    #[test]
    fn parses_full_catalogue() {
        let cat = Catalogue::from_toml_str(SAMPLE).expect("parse");
        assert_eq!(cat.schema_version, 0);
        assert_eq!(cat.organism, "Test organism");
        assert_eq!(cat.taxid, Some(1234));
        assert_eq!(cat.markers.len(), 1);
        let m = cat.marker("gyrA").expect("gyrA");
        assert_eq!(m.kind, MarkerKind::Cds);
        assert_eq!(m.rules.len(), 2);
        assert_eq!(m.rules[0].hgvs_p.as_deref(), Some("S3F"));
        assert_eq!(m.rules[0].grade, Grade::AssocR);
        assert!(m.rules[0].grade.is_resistant());
        assert_eq!(m.rules[1].grade, Grade::AssocRInterim);
        assert_eq!(cat.barcodes.len(), 1);
        assert_eq!(cat.barcodes[0].genotype, "1.1");
        assert_eq!(cat.barcodes[0].parent.as_deref(), Some("1"));
    }

    #[test]
    fn grade_labels() {
        assert_eq!(Grade::AssocR.label(), "Assoc w/ R");
        assert!(!Grade::Uncertain.is_resistant());
        assert!(!Grade::Uncatalogued.is_resistant());
    }
}
