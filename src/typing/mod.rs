//! Resistance typing & phylogenetic genotyping.
//!
//! Turns Dragon's aligner into a catalogue-aware typing engine by making the
//! **catalogue reference allele the query**. Because align-once runs one WFA
//! per distinct reference window, each resistance/lineage determinant is
//! resolved once and reported across every genome carrying that allele —
//! "align-once, report-everywhere typing".
//!
//! See `docs/design/typing-and-genotyping.md` for the full design, the novelty
//! argument vs. Mykrobe / TB-Profiler / Viridian, and the integration hooks.
//!
//! ## Module layout
//! * [`genetic_code`] — NCBI table-11 translation.
//! * [`variant`] — codon-aware variant calling from a WFA aligned pair.
//! * [`catalogue`] — the TOML catalogue schema + loader.
//! * [`interpret`] — resistance grading + hierarchical lineage resolution.
//!
//! ## Integration seam
//! [`type_marker`] is the pure function `direct_align_once` calls **once per
//! align-once group**, passing the group's `alignment.query_aligned` (the
//! reference CDS) and `alignment.text_aligned` (the sample). Its output is
//! attached to every genome in the group.

pub mod catalogue;
pub mod genetic_code;
pub mod interpret;
pub mod report;
pub mod variant;

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use catalogue::{Catalogue, Marker, MarkerKind};
use interpret::{BarcodeObs, ResistanceCall};
use variant::{AaChange, IndelEffect, IndelEvent, NucDiff, NucDiffKind};

/// Minimum `Del` run length (bp) treated as a structural deletion event.
pub const DEFAULT_MIN_INDEL_EVENT: usize = 12;

/// A loaded catalogue plus a marker-name index, threaded through the search so
/// `direct_align_once` can type each align-once group in place. Cheap to share
/// read-only across query threads.
#[derive(Debug, Clone)]
pub struct TypingContext {
    pub catalogue: Catalogue,
    marker_idx: HashMap<String, usize>,
    /// marker name → reference positions carrying lineage-barcode SNPs.
    barcode_pos: HashMap<String, Vec<usize>>,
}

impl TypingContext {
    pub fn new(catalogue: Catalogue) -> Self {
        let marker_idx = catalogue
            .markers
            .iter()
            .enumerate()
            .map(|(i, m)| (m.name.clone(), i))
            .collect();
        let mut barcode_pos: HashMap<String, Vec<usize>> = HashMap::new();
        for b in &catalogue.barcodes {
            barcode_pos.entry(b.marker.clone()).or_default().push(b.ref_pos);
        }
        for v in barcode_pos.values_mut() {
            v.sort_unstable();
            v.dedup();
        }
        Self { catalogue, marker_idx, barcode_pos }
    }

    /// Reference positions in `marker` that carry lineage-barcode SNPs.
    pub fn barcode_positions(&self, marker: &str) -> &[usize] {
        self.barcode_pos.get(marker).map(|v| v.as_slice()).unwrap_or(&[])
    }

    pub fn from_path<P: AsRef<std::path::Path>>(path: P) -> anyhow::Result<Self> {
        Ok(Self::new(Catalogue::from_path(path)?))
    }

    /// The marker whose reference CDS was used as this query (query name ==
    /// marker name), if any.
    pub fn marker_for(&self, query_name: &str) -> Option<&Marker> {
        self.marker_idx
            .get(query_name)
            .map(|&i| &self.catalogue.markers[i])
    }

    /// FASTA text (marker name → ref_cds) to use as the query set for typing.
    pub fn query_fasta(&self) -> String {
        let mut s = String::new();
        for m in &self.catalogue.markers {
            s.push('>');
            s.push_str(&m.name);
            s.push('\n');
            s.push_str(&m.ref_cds);
            s.push('\n');
        }
        s
    }
}

/// Compact, serialisable per-(marker, genome) typing result carried out of the
/// aligner as a `tp:Z:` PAF tag (identical for every genome in an align-once
/// group). JSON so the `dragon type` report stage can reconstruct it without
/// re-running alignment.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TypingWire {
    pub marker: String,
    /// Amino-acid changes, short form (e.g. `S450L`).
    #[serde(default)]
    pub aa: Vec<String>,
    #[serde(default)]
    pub res: Vec<ResWire>,
    /// Substitution observations `(ref_pos, alt)` for lineage barcode matching.
    #[serde(default)]
    pub bc: Vec<(usize, char)>,
    /// HGVS `c.` of large structural deletions.
    #[serde(default)]
    pub sv: Vec<String>,
    #[serde(default)]
    pub frameshift: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResWire {
    /// Marker (gene) this call belongs to. Carried per-call so a report row is
    /// self-contained and can be written as `marker_change`.
    #[serde(default)]
    pub marker: String,
    pub change: String,
    #[serde(default)]
    pub drugs: Vec<String>,
    pub grade: String,
    pub resistant: bool,
    #[serde(default)]
    pub source: Option<String>,
}

impl TypingWire {
    pub fn from_typing(t: &MarkerTyping) -> Self {
        TypingWire {
            marker: t.marker.clone(),
            aa: t.aa_changes.iter().map(|c| c.short()).collect(),
            res: t
                .resistance
                .iter()
                .map(|r| ResWire {
                    marker: r.marker.clone(),
                    change: r.change.clone(),
                    drugs: r.drugs.clone(),
                    grade: r.grade.label().to_string(),
                    resistant: r.grade.is_resistant(),
                    source: r.source.clone(),
                })
                .collect(),
            bc: t.barcode_obs.iter().map(|o| (o.ref_pos, o.alt)).collect(),
            sv: t
                .indel_events
                .iter()
                .filter(|e| e.kind == NucDiffKind::Del)
                .map(|e| e.hgvs_c(1))
                .collect(),
            frameshift: t.indel_effect == IndelEffect::Frameshift,
        }
    }

    /// Encode as a single PAF tag value (no tabs/newlines).
    pub fn to_tag(&self) -> String {
        format!("tp:Z:{}", serde_json::to_string(self).unwrap_or_default())
    }

    /// Parse from a `tp:Z:` PAF tag, if present.
    pub fn from_tag(tag: &str) -> Option<Self> {
        let json = tag.strip_prefix("tp:Z:")?;
        serde_json::from_str(json).ok()
    }
}

/// Reverse-complement a gapped aligned string (WFA output). Columns are
/// reversed and bases complemented; gaps (`-`) are preserved. Used to bring a
/// reverse-strand alignment back to the marker's coding orientation before
/// typing, so codon numbering matches the catalogue.
pub fn rc_gapped(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'-' => b'-',
            _ => b'N',
        })
        .collect()
}

/// The typing result for one marker against one sampled allele (i.e. one
/// align-once group).
#[derive(Debug, Clone, Default)]
pub struct MarkerTyping {
    pub marker: String,
    /// Amino-acid changes (empty for non-coding markers).
    pub aa_changes: Vec<AaChange>,
    /// Nucleotide differences (all kinds), for non-coding markers and for
    /// auditing / indel reporting.
    pub nuc_diffs: Vec<NucDiff>,
    /// Net indel frame effect over the marker.
    pub indel_effect: IndelEffect,
    /// Structural indel events (large deletions/insertions) — Dragon's
    /// assembly-based SV signal.
    pub indel_events: Vec<IndelEvent>,
    /// Resistance interpretation (catalogued + uncatalogued changes).
    pub resistance: Vec<ResistanceCall>,
    /// Barcode SNP observations contributed by this marker (fed to
    /// [`interpret::assign_lineage`] once observations from all markers are
    /// collected).
    pub barcode_obs: Vec<BarcodeObs>,
}

/// Type one marker from a WFA aligned pair.
///
/// * `ref_aln`    — reference allele, gapped (Dragon's `query_aligned`).
/// * `sample_aln` — sampled genome, gapped (Dragon's `text_aligned`).
///
/// Pure and genome-independent: the result is a property of the align-once
/// group and is projected onto every member.
pub fn type_marker(marker: &Marker, ref_aln: &[u8], sample_aln: &[u8]) -> MarkerTyping {
    type_marker_with(marker, &[], ref_aln, sample_aln)
}

/// As [`type_marker`], but also reads the sample's base at each supplied
/// barcode position (see [`variant::sample_bases_at`] for why barcodes cannot
/// be derived from the substitution list alone).
pub fn type_marker_with(
    marker: &Marker,
    barcode_positions: &[usize],
    ref_aln: &[u8],
    sample_aln: &[u8],
) -> MarkerTyping {
    let ref_cds = marker.ref_cds.as_bytes();
    let nuc_diffs = variant::diff_aligned(ref_aln, sample_aln);
    // From the aligned strings, NOT the raw diff list: the latter counts the
    // global alignment's extraction padding as indels and reports a frameshift
    // for almost every genome.
    let indel_effect = variant::indel_effect_aligned(ref_aln, sample_aln);
    let indel_events = variant::indel_events(&nuc_diffs, DEFAULT_MIN_INDEL_EVENT);

    let (aa_changes, mut resistance) = match marker.kind {
        MarkerKind::Cds => {
            // Apply the marker's frame offset by trimming the CDS front.
            let framed = if marker.frame < ref_cds.len() {
                &ref_cds[marker.frame..]
            } else {
                ref_cds
            };
            // Shift substitution positions into the framed CDS coordinate.
            let shifted: Vec<NucDiff> = nuc_diffs
                .iter()
                .filter(|d| d.ref_pos >= marker.frame)
                .map(|d| NucDiff {
                    ref_pos: d.ref_pos - marker.frame,
                    ..d.clone()
                })
                .collect();
            let mut aa =
                variant::codon_changes_with(framed, &shifted, marker.translation_table);
            // A frameshift invalidates codon numbering downstream of it, so any
            // amino-acid "change" past that point is an artefact of translating
            // out of frame — drop those rather than report them. (Observed in
            // real Typhi assemblies as a dense block of bogus calls in the last
            // codons of gyrA, including a spurious change to the stop codon.)
            // Computed from the aligned strings so the global alignment's
            // reference-padding gaps are not mistaken for a frameshift.
            // Use the stricter out-of-frame test: only suppress when the frame
            // break actually garbles the downstream. A cosmetic 1 bp WFA indel
            // leaves the reference-anchored codons past it valid, so their
            // calls (e.g. Spike D614G) must survive. `frameshift_start_aligned`
            // (used below for the `*_fs` LoF rules) stays broader on purpose.
            if let Some(fs_pos) = variant::out_of_frame_start_aligned(ref_aln, sample_aln) {
                let fs_codon = fs_pos.saturating_sub(marker.frame) / 3 + 1;
                aa.retain(|c| c.codon <= fs_codon);
            }
            let res = interpret::interpret_marker(marker, &aa);
            (aa, res)
        }
        MarkerKind::Noncoding => {
            let res = interpret::interpret_noncoding(marker, &nuc_diffs);
            (Vec::new(), res)
        }
    };

    // Structural / loss-of-function rules. Whole-gene deletion
    // (`GeneDeletion`) is a coverage decision made at the search layer, so it
    // is left false here and applied by the report stage.
    let obs = interpret::StructuralObs {
        // Presence and absence are both COVERAGE decisions, and coverage is
        // only known at the search/report layer — `type_marker` runs per
        // aligned marker and cannot see whether that alignment met the
        // presence threshold. Both are therefore left false here and resolved
        // in `build_report`.
        marker_absent: false,
        marker_present: false,
        frameshift: indel_effect == IndelEffect::Frameshift,
        nonsense: aa_changes.iter().any(|c| c.is_nonsense()),
        // NOT `any indel in nuc_diffs` — that includes the global alignment's
        // extraction padding and fired on every genome (isoniazid specificity
        // fell to 0). Only plausibly-biological runs count.
        any_indel: variant::has_biological_indel(ref_aln, sample_aln),
    };
    resistance.extend(interpret::interpret_structural(marker, &indel_events, obs));

    // Contribute barcode observations: a barcode anchored to this marker is
    // "observed" when the sample base at that position matches the derived
    // allele. We recover the sample base by re-walking substitutions (and, for
    // clean matches, the reference base carries through). The caller supplies
    // the marker's barcode positions via the catalogue; here we surface every
    // substitution so the caller can test membership cheaply.
    let barcode_obs = variant::sample_bases_at(ref_aln, sample_aln, barcode_positions)
        .into_iter()
        .map(|(ref_pos, base)| BarcodeObs {
            marker: marker.name.clone(),
            ref_pos,
            alt: base as char,
        })
        .collect();

    MarkerTyping {
        marker: marker.name.clone(),
        aa_changes,
        nuc_diffs,
        indel_effect,
        indel_events,
        resistance,
        barcode_obs,
    }
}

/// Type a marker from WFA aligned strings that may be on the reverse strand.
/// When `is_reverse`, both gapped strings are reverse-complemented back to the
/// marker's coding orientation first, so codon numbering matches the catalogue.
pub fn type_marker_oriented(
    marker: &Marker,
    barcode_positions: &[usize],
    query_aligned: &[u8],
    text_aligned: &[u8],
    is_reverse: bool,
) -> MarkerTyping {
    if is_reverse {
        let qa = rc_gapped(query_aligned);
        let ta = rc_gapped(text_aligned);
        type_marker_with(marker, barcode_positions, &qa, &ta)
    } else {
        type_marker_with(marker, barcode_positions, query_aligned, text_aligned)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catalogue::Catalogue;

    const CAT: &str = r#"
schema_version = 0
organism = "T"

[[marker]]
name = "gyrA"
kind = "cds"
frame = 0
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["ciprofloxacin","nalidixic acid"]
grade = "assoc_r"
source = "PMID:1"
"#;

    #[test]
    fn end_to_end_calls_s3f_from_alignment() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        // Reference query vs. a sample carrying TCT->TTT at codon 3.
        let ref_aln = b"ATGAAATCTGGG";
        let sam_aln = b"ATGAAATTTGGG";
        let t = type_marker(m, ref_aln, sam_aln);
        assert_eq!(t.aa_changes.len(), 1);
        assert_eq!(t.aa_changes[0].short(), "S3F");
        assert_eq!(t.resistance.len(), 1);
        assert!(t.resistance[0].grade.is_resistant());
        assert_eq!(t.resistance[0].drugs.len(), 2);
        assert_eq!(t.indel_effect, IndelEffect::None);
    }

    #[test]
    fn reverse_strand_alignment_recovers_same_call() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        let ref_fwd = b"ATGAAATCTGGG";
        let sam_fwd = b"ATGAAATTTGGG";
        // Simulate a reverse-strand alignment: WFA would have RC'd both.
        let ref_rev = rc_gapped(ref_fwd);
        let sam_rev = rc_gapped(sam_fwd);
        let t = type_marker_oriented(m, &[], &ref_rev, &sam_rev, true);
        assert_eq!(t.aa_changes.len(), 1);
        assert_eq!(t.aa_changes[0].short(), "S3F");
    }

    #[test]
    fn barcode_observed_even_when_derived_allele_equals_reference() {
        // GenoTyphi (and most SNP barcodes) define some genotypes by the allele
        // the REFERENCE already carries — genotype 2 is CT18's own base. Such a
        // genome produces no substitution, so reading barcodes off the
        // substitution list would silently miss them. We must look the position
        // up and report whatever base is there.
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        let seq = b"ATGAAATCTGGG";
        // Sample identical to the reference: zero substitutions…
        let t = type_marker_with(m, &[4, 7], seq, seq);
        assert!(t.aa_changes.is_empty());
        // …yet both barcode positions are observed, carrying the reference base.
        assert_eq!(t.barcode_obs.len(), 2);
        assert_eq!(t.barcode_obs[0].ref_pos, 4);
        assert_eq!(t.barcode_obs[0].alt, 'A'); // seq[4]
        assert_eq!(t.barcode_obs[1].ref_pos, 7);
        assert_eq!(t.barcode_obs[1].alt, 'C'); // seq[7]
    }

    #[test]
    fn typing_context_exposes_barcode_positions() {
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "m1"
kind = "noncoding"
ref_cds = "ACGTACGTACGT"

[[barcode]]
genotype = "2"
marker = "m1"
ref_pos = 5
alt = "A"

[[barcode]]
genotype = "2.1"
marker = "m1"
ref_pos = 9
alt = "T"
parent = "2"
"#,
        )
        .unwrap();
        let ctx = TypingContext::new(cat);
        assert_eq!(ctx.barcode_positions("m1"), &[5, 9]);
        assert!(ctx.barcode_positions("nope").is_empty());
    }

    #[test]
    fn typing_wire_round_trips_through_tag() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        let t = type_marker(m, b"ATGAAATCTGGG", b"ATGAAATTTGGG");
        let wire = TypingWire::from_typing(&t);
        let tag = wire.to_tag();
        assert!(tag.starts_with("tp:Z:"));
        assert!(!tag.contains('\t') && !tag.contains('\n'));
        let back = TypingWire::from_tag(&tag).expect("parse");
        assert_eq!(back.marker, "gyrA");
        assert_eq!(back.aa, vec!["S3F".to_string()]);
        assert!(back.res[0].resistant);
    }

    #[test]
    fn typing_context_lookup_and_fasta() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let ctx = TypingContext::new(cat);
        assert!(ctx.marker_for("gyrA").is_some());
        assert!(ctx.marker_for("nope").is_none());
        assert!(ctx.query_fasta().contains(">gyrA"));
    }

    #[test]
    fn frameshift_suppresses_downstream_amino_acid_calls() {
        // A 1 bp deletion early in the gene breaks the frame; everything
        // translated after it is out of frame and must NOT be reported as
        // amino-acid changes (this produced a block of bogus calls — including
        // a change to the stop codon — on real Typhi gyrA assemblies).
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        //                 codon: 1   2   3   4
        let ref_aln = b"ATGAAATCTGGG";
        let sam_aln = b"ATG-AATCTGGG"; // 1 bp deletion at ref_pos 3 (codon 2)
        let t = type_marker(m, ref_aln, sam_aln);
        assert_eq!(t.indel_effect, IndelEffect::Frameshift);
        assert!(
            t.aa_changes.iter().all(|c| c.codon <= 2),
            "no aa calls past the frameshift codon, got {:?}",
            t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn cosmetic_insertion_does_not_suppress_a_real_downstream_call() {
        // REGRESSION (SARS-CoV-2 Gamma/Delta): WFA sometimes represents a
        // locally divergent stretch as a lone 1 bp insertion in the sample. The
        // frame past it still matches the in-frame reference, so a real
        // downstream substitution (here codon 15) must STILL be called — the
        // old blanket frameshift-suppression dropped every call past the 1I,
        // collapsing Gamma recovery to 53%.
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "S"
kind = "cds"
ref_cds = "ATGAAATCTGGGCCCTTTAAAGGGCCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTTAA"
"#,
        )
        .unwrap();
        let m = cat.marker("S").unwrap();
        // Build the aligned pair: a cosmetic 1 bp insertion after codon 4 and a
        // genuine substitution at reference codon 15; everything else matches.
        let cds: &[u8] = b"ATGAAATCTGGGCCCTTTAAAGGGCCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTTAA";
        let (mut ra, mut sa) = (Vec::new(), Vec::new());
        for (i, &b) in cds.iter().enumerate() {
            if i == 12 {
                ra.push(b'-');
                sa.push(b'A'); // inserted base in sample (cosmetic 1I)
            }
            ra.push(b);
            sa.push(if i == 44 {
                if b == b'T' { b'A' } else { b'T' }
            } else {
                b
            });
        }
        let t = type_marker(m, &ra, &sa);
        assert!(
            t.aa_changes.iter().any(|c| c.codon == 15),
            "a real substitution downstream of a cosmetic 1I must survive, got {:?}",
            t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn padded_global_alignment_still_calls_substitutions() {
        // REGRESSION: Dragon's WFA globally aligns the marker against a padded
        // reference window, so the alignment opens/closes with gap runs. Those
        // must not be read as a frameshift — doing so suppressed every call in
        // every gene (sensitivity collapsed to ~0 on the real TB pilot).
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        //                 pad          gene(S3F)      pad
        let ref_aln = b"-----ATGAAATTTGGG-----";
        let sam_aln = b"ACGTAATGAAATTTGGGACGTA";
        // Reference allele carries TCT at codon 3; sample carries TTT.
        let ref_aln2 = b"-----ATGAAATCTGGG-----";
        let t = type_marker(m, ref_aln2, sam_aln);
        // Padding is neither a frameshift nor a biological indel…
        assert_eq!(t.indel_effect, IndelEffect::None, "padding is not an indel");
        // …and it must not suppress the real substitution call.
        assert!(
            t.aa_changes.iter().any(|c| c.short() == "S3F"),
            "padding must not suppress the real call, got {:?}",
            t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
        );
        let _ = ref_aln;
    }

    #[test]
    fn padding_does_not_trigger_loss_of_function_rules() {
        // REGRESSION: `*_indel` loss-of-function rules fired on EVERY genome
        // because the global alignment's padding gaps were counted as indels
        // (isoniazid specificity 0.0, major-error 100%).
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "katG"
kind = "cds"
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
event = "any_indel"
drugs = ["isoniazid"]
grade = "assoc_r"
"#,
        )
        .unwrap();
        let m = cat.marker("katG").unwrap();
        // Wild-type sample, but aligned inside a padded window.
        let ref_aln = b"-----ATGAAATCTGGG-----";
        let sam_aln = b"ACGTAATGAAATCTGGGACGTA";
        let t = type_marker(m, ref_aln, sam_aln);
        assert!(
            t.resistance.is_empty(),
            "padding must not fire a LoF rule, got {:?}",
            t.resistance
        );
        // A real 1 bp internal deletion DOES fire it.
        let ref_aln2 = b"-----ATGAAATCTGGG-----";
        let sam_aln2 = b"ACGTAATG-AATCTGGGACGTA";
        let t2 = type_marker(m, ref_aln2, sam_aln2);
        assert!(
            t2.resistance.iter().any(|r| r.change == "indel"),
            "a real small indel fires the LoF rule, got {:?}",
            t2.resistance
        );
    }

    #[test]
    fn padding_is_not_reported_as_a_frameshift() {
        // REGRESSION: `indel_effect` came from the raw diff list, which counts
        // extraction padding, so nearly every genome looked frameshifted and
        // every `*_fs` loss-of-function rule fired (~968/974 genomes per gene).
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "katG"
kind = "cds"
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
event = "frameshift"
drugs = ["isoniazid"]
grade = "assoc_r"
"#,
        )
        .unwrap();
        let m = cat.marker("katG").unwrap();
        let ref_aln = b"-----ATGAAATCTGGG-----";
        let sam_aln = b"ACGTAATGAAATCTGGGACGTA";
        let t = type_marker(m, ref_aln, sam_aln);
        assert_eq!(t.indel_effect, IndelEffect::None, "padding is not a frameshift");
        assert!(t.resistance.is_empty(), "no LoF call: {:?}", t.resistance);

        // A genuine 1 bp deletion is still a frameshift.
        let sam_fs = b"ACGTAATG-AATCTGGGACGTA";
        let t2 = type_marker(m, ref_aln, sam_fs);
        assert_eq!(t2.indel_effect, IndelEffect::Frameshift);
        assert!(t2.resistance.iter().any(|r| r.change == "frameshift"));
    }

    #[test]
    fn one_change_can_match_several_drug_rules() {
        // The WHO catalogue grades the same mutation once per drug; every
        // matching rule must be reported, not just one.
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "gyrA"
kind = "cds"
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["levofloxacin"]
grade = "assoc_r"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["moxifloxacin"]
grade = "assoc_r_interim"
"#,
        )
        .unwrap();
        let m = cat.marker("gyrA").unwrap();
        let t = type_marker(m, b"ATGAAATCTGGG", b"ATGAAATTTGGG");
        assert_eq!(t.resistance.len(), 2, "both drug rules fire: {:?}", t.resistance);
        let drugs: Vec<&str> = t
            .resistance
            .iter()
            .flat_map(|r| r.drugs.iter().map(|s| s.as_str()))
            .collect();
        assert!(drugs.contains(&"levofloxacin") && drugs.contains(&"moxifloxacin"));
    }

    #[test]
    fn wildtype_alignment_calls_nothing() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        let ref_aln = b"ATGAAATCTGGG";
        let sam_aln = b"ATGAAATCTGGG";
        let t = type_marker(m, ref_aln, sam_aln);
        assert!(t.aa_changes.is_empty());
        assert!(t.resistance.is_empty());
    }
}
