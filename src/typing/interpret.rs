//! Interpretation: map called variants onto catalogue rules (resistance) and
//! resolve barcode SNPs into a hierarchical genotype (lineage).

use std::collections::{HashMap, HashSet};

use super::catalogue::{Barcode, Catalogue, Grade, Marker, StructuralEvent};
use super::variant::{hgvs_c_sub, AaChange, IndelEvent, NucDiff, NucDiffKind};

/// A resistance call: an observed amino-acid (or nucleotide) change matched
/// against the catalogue.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResistanceCall {
    pub marker: String,
    /// Short form of the change, e.g. `S83F`.
    pub change: String,
    pub drugs: Vec<String>,
    pub grade: Grade,
    pub source: Option<String>,
}

/// Match amino-acid changes in one marker against its rules. Changes with no
/// matching rule are still reported, graded `Uncatalogued`, so novel variants
/// in a catalogued region are never silently dropped (a key advantage over
/// fixed-panel k-mer tools).
pub fn interpret_marker(marker: &Marker, changes: &[AaChange]) -> Vec<ResistanceCall> {
    // Index rules by their short protein form. A single change can carry
    // several rules — the WHO catalogue grades the same mutation separately
    // per drug (e.g. gyrA D94G for levofloxacin and moxifloxacin) — so keep
    // every rule, not just the last one seen.
    let mut by_change: HashMap<&str, Vec<&super::catalogue::Rule>> = HashMap::new();
    for rule in &marker.rules {
        if let Some(p) = rule.hgvs_p.as_deref() {
            by_change.entry(p).or_default().push(rule);
        }
    }

    let mut calls = Vec::new();
    for c in changes {
        let short = c.short();
        if let Some(rules) = by_change.get(short.as_str()) {
            for rule in rules {
                calls.push(ResistanceCall {
                    marker: marker.name.clone(),
                    change: short.clone(),
                    drugs: rule.drugs.clone(),
                    grade: rule.grade,
                    source: rule.source.clone(),
                });
            }
        } else {
            calls.push(ResistanceCall {
                marker: marker.name.clone(),
                change: short,
                drugs: Vec::new(),
                grade: Grade::Uncatalogued,
                source: None,
            });
        }
    }
    calls
}

/// Match nucleotide-level substitutions in a **non-coding** marker against its
/// `hgvs_c` rules (promoters: `inhA`, `pncA`, `eis`). Uncatalogued changes are
/// not emitted here (a promoter has many neutral sites); only rule hits are
/// reported.
pub fn interpret_noncoding(marker: &Marker, diffs: &[NucDiff]) -> Vec<ResistanceCall> {
    // Keep EVERY rule per change, not just the last: the WHO catalogue grades
    // one nucleotide change separately per drug. `rrs c.1401A>G` carries
    // distinct amikacin, kanamycin and capreomycin rules, and collapsing them
    // into a map silently dropped all but one (amikacin sensitivity 0).
    let mut by_change: HashMap<&str, Vec<&super::catalogue::Rule>> = HashMap::new();
    for rule in &marker.rules {
        if let Some(c) = rule.hgvs_c.as_deref() {
            by_change.entry(c).or_default().push(rule);
        }
    }
    let mut calls = Vec::new();
    for d in diffs.iter().filter(|d| d.kind == NucDiffKind::Sub) {
        let key = hgvs_c_sub(marker.coord_start, d);
        if let Some(rules) = by_change.get(key.as_str()) {
            for rule in rules {
                calls.push(ResistanceCall {
                    marker: marker.name.clone(),
                    change: key.clone(),
                    drugs: rule.drugs.clone(),
                    grade: rule.grade,
                    source: rule.source.clone(),
                });
            }
        }
    }
    calls
}

/// Match structural events against a marker's structural rules.
///
/// * `events`        — large indel runs from `variant::indel_events`.
/// * `marker_absent` — true when the marker's genome coverage fell below the
///   presence threshold (whole-gene deletion). Supplied by the search layer.
/// What the aligner observed for a marker, beyond point substitutions. Supplied
/// to [`interpret_structural`] so loss-of-function rules can fire.
#[derive(Debug, Clone, Copy, Default)]
pub struct StructuralObs {
    /// Marker coverage fell below the presence threshold (whole-gene loss).
    pub marker_absent: bool,
    /// The marker aligned at adequate coverage and identity — i.e. the gene is
    /// carried. Drives `gene_presence` rules for acquired resistance genes.
    /// Unlike `marker_absent`, this is meaningful in every input mode.
    pub marker_present: bool,
    /// A frameshift was detected within the marker.
    pub frameshift: bool,
    /// A premature stop codon was introduced.
    pub nonsense: bool,
    /// Any insertion or deletion was observed inside the aligned marker.
    pub any_indel: bool,
}

pub fn interpret_structural(
    marker: &Marker,
    events: &[IndelEvent],
    obs: StructuralObs,
) -> Vec<ResistanceCall> {
    let mut calls = Vec::new();
    for rule in &marker.rules {
        let Some(event) = rule.event else { continue };
        let fired = match event {
            StructuralEvent::GeneDeletion => obs.marker_absent,
            StructuralEvent::GenePresence => obs.marker_present,
            StructuralEvent::LargeDeletion => {
                let min = rule.min_del_len.unwrap_or(50);
                events
                    .iter()
                    .any(|e| e.kind == NucDiffKind::Del && e.len >= min)
            }
            StructuralEvent::AnyIndel => obs.any_indel,
            StructuralEvent::Frameshift => obs.frameshift,
            StructuralEvent::Nonsense => obs.nonsense,
        };
        if fired {
            let change = match event {
                StructuralEvent::GeneDeletion => format!("{}_deletion", marker.name),
                StructuralEvent::GenePresence => format!("{}_present", marker.name),
                StructuralEvent::AnyIndel => "indel".to_string(),
                StructuralEvent::Frameshift => "frameshift".to_string(),
                StructuralEvent::Nonsense => "nonsense".to_string(),
                StructuralEvent::LargeDeletion => events
                    .iter()
                    .filter(|e| e.kind == NucDiffKind::Del)
                    .max_by_key(|e| e.len)
                    .map(|e| e.hgvs_c(1))
                    .unwrap_or_else(|| "large_deletion".to_string()),
            };
            calls.push(ResistanceCall {
                marker: marker.name.clone(),
                change,
                drugs: rule.drugs.clone(),
                grade: rule.grade,
                source: rule.source.clone(),
            });
        }
    }
    calls
}

/// Decide whether a marker is present in a genome from its alignment coverage
/// and identity. `aligned_query_span` is the number of query (reference) bases
/// covered by the alignment; `identity` is matches / alignment_len.
pub fn marker_present(
    query_len: usize,
    aligned_query_span: usize,
    identity: f64,
    min_coverage: f64,
    min_identity: f64,
) -> bool {
    if query_len == 0 {
        return false;
    }
    let coverage = aligned_query_span as f64 / query_len as f64;
    coverage >= min_coverage && identity >= min_identity
}

/// Resolve presence/absence lineage or speciation labels. `absent_markers` is
/// the set of marker names judged absent by [`marker_present`].
pub fn resolve_presence(catalogue: &Catalogue, absent_markers: &HashSet<String>) -> Vec<String> {
    let mut labels = Vec::new();
    for p in &catalogue.presence {
        let label = if absent_markers.contains(&p.marker) {
            p.absent_genotype.as_deref()
        } else {
            p.present_genotype.as_deref()
        };
        if let Some(l) = label {
            labels.push(l.to_string());
        }
    }
    labels
}

/// An observed barcode SNP hit: the genome carries `alt` at (`marker`, `pos`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BarcodeObs {
    pub marker: String,
    pub ref_pos: usize,
    pub alt: char,
}

/// Resolve barcode observations into the most-derived (deepest) genotype whose
/// full ancestral chain of defining SNPs is present.
///
/// A genotype is *callable* only if it and every ancestor up to the root have
/// their defining SNP observed. Among all callable genotypes we return the one
/// with the longest ancestral chain (the most specific consistent call), which
/// is the standard GenoTyphi / TB-lineage resolution rule.
pub fn assign_lineage(catalogue: &Catalogue, observed: &[BarcodeObs]) -> Option<String> {
    if catalogue.barcodes.is_empty() {
        return None;
    }
    let obs_set: HashSet<(&str, usize, char)> = observed
        .iter()
        .map(|o| (o.marker.as_str(), o.ref_pos, o.alt.to_ascii_uppercase()))
        .collect();

    // genotype -> its defining barcode
    let by_genotype: HashMap<&str, &Barcode> = catalogue
        .barcodes
        .iter()
        .map(|b| (b.genotype.as_str(), b))
        .collect();

    let snp_present = |b: &Barcode| -> bool {
        obs_set.contains(&(b.marker.as_str(), b.ref_pos, b.alt.to_ascii_uppercase()))
    };

    // A genotype is callable if its whole ancestral chain is present.
    let chain_present = |start: &Barcode| -> Option<usize> {
        let mut depth = 0usize;
        let mut cur = Some(start);
        let mut guard = 0usize;
        while let Some(b) = cur {
            if !snp_present(b) {
                return None;
            }
            depth += 1;
            guard += 1;
            if guard > 512 {
                return None; // cycle guard
            }
            cur = b.parent.as_deref().and_then(|p| by_genotype.get(p).copied());
        }
        Some(depth)
    };

    let mut best: Option<(usize, &str)> = None;
    for b in &catalogue.barcodes {
        if let Some(depth) = chain_present(b) {
            let better = match best {
                None => true,
                Some((d, _)) => depth > d,
            };
            if better {
                best = Some((depth, b.genotype.as_str()));
            }
        }
    }
    best.map(|(_, g)| g.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::typing::catalogue::Catalogue;

    const CAT: &str = r#"
schema_version = 0
organism = "T"

[[marker]]
name = "gyrA"
kind = "cds"
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["ciprofloxacin"]
grade = "assoc_r"
source = "PMID:1"

[[barcode]]
genotype = "1"
marker = "gyrA"
ref_pos = 1
alt = "T"

[[barcode]]
genotype = "1.1"
marker = "gyrA"
ref_pos = 2
alt = "G"
parent = "1"

[[barcode]]
genotype = "1.1.1"
marker = "gyrA"
ref_pos = 3
alt = "C"
parent = "1.1"
"#;

    fn aac(codon: usize, r: char, a: char) -> AaChange {
        AaChange { codon, ref_aa: r, alt_aa: a }
    }

    #[test]
    fn catalogued_and_novel_changes() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        let calls = interpret_marker(m, &[aac(3, 'S', 'F'), aac(3, 'S', 'Y')]);
        assert_eq!(calls.len(), 2);
        assert_eq!(calls[0].change, "S3F");
        assert_eq!(calls[0].grade, Grade::AssocR);
        assert_eq!(calls[0].drugs, vec!["ciprofloxacin".to_string()]);
        // S3Y is not in the catalogue -> uncatalogued, but still surfaced.
        assert_eq!(calls[1].change, "S3Y");
        assert_eq!(calls[1].grade, Grade::Uncatalogued);
    }

    #[test]
    fn noncoding_change_can_match_several_drug_rules() {
        // REGRESSION: rrs c.1401A>G is graded separately for amikacin,
        // kanamycin and capreomycin. Keying rules by change alone kept one, so
        // amikacin sensitivity was 0 while kanamycin worked off the same base.
        let cat = Catalogue::from_toml_str(
            r#"
schema_version = 0
organism = "T"

[[marker]]
name = "rrs"
kind = "noncoding"
coord_start = 1
ref_cds = "ACGTACGTAC"

[[marker.rule]]
hgvs_c = "c.5A>G"
drugs = ["amikacin"]
grade = "assoc_r"

[[marker.rule]]
hgvs_c = "c.5A>G"
drugs = ["kanamycin"]
grade = "assoc_r"

[[marker.rule]]
hgvs_c = "c.5A>G"
drugs = ["capreomycin"]
grade = "assoc_r"
"#,
        )
        .unwrap();
        let m = cat.marker("rrs").unwrap();
        //                      pos 4 (c.5) A -> G
        let t = crate::typing::type_marker(m, b"ACGTACGTAC", b"ACGTGCGTAC");
        let drugs: Vec<&str> = t
            .resistance
            .iter()
            .flat_map(|r| r.drugs.iter().map(|s| s.as_str()))
            .collect();
        assert!(
            drugs.contains(&"amikacin")
                && drugs.contains(&"kanamycin")
                && drugs.contains(&"capreomycin"),
            "all three drug rules must fire, got {drugs:?}"
        );
    }

    #[test]
    fn lineage_resolves_to_deepest_consistent() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        // Present: 1 (pos1=T), 1.1 (pos2=G), 1.1.1 (pos3=C) -> deepest 1.1.1
        let obs = vec![
            BarcodeObs { marker: "gyrA".into(), ref_pos: 1, alt: 'T' },
            BarcodeObs { marker: "gyrA".into(), ref_pos: 2, alt: 'G' },
            BarcodeObs { marker: "gyrA".into(), ref_pos: 3, alt: 'C' },
        ];
        assert_eq!(assign_lineage(&cat, &obs).as_deref(), Some("1.1.1"));
    }

    #[test]
    fn lineage_stops_when_chain_breaks() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        // Present: 1 and 1.1.1 but NOT 1.1 -> chain for 1.1.1 is broken,
        // so the deepest callable genotype is "1".
        let obs = vec![
            BarcodeObs { marker: "gyrA".into(), ref_pos: 1, alt: 'T' },
            BarcodeObs { marker: "gyrA".into(), ref_pos: 3, alt: 'C' },
        ];
        assert_eq!(assign_lineage(&cat, &obs).as_deref(), Some("1"));
    }

    #[test]
    fn no_barcode_no_lineage() {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        assert_eq!(assign_lineage(&cat, &[]), None);
    }
}
