//! Typing report: aggregate per-genome resistance + lineage from the `tp:Z:`
//! tags emitted during an align-once typing search, and roll up corpus-wide
//! allele frequencies (the "report-everywhere" payoff — allele prevalence
//! across the whole indexed collection falls straight out of the group sizes).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;

use crate::io::paf::PafRecord;

use crate::index::metadata::InputMode;

use super::catalogue::{Catalogue, StructuralEvent};
use super::interpret::{
    assign_lineage, interpret_structural, marker_present, resolve_presence, BarcodeObs,
    StructuralObs,
};
use super::{ResWire, TypingWire};

/// Coverage/identity thresholds for judging a marker (esp. an RD region)
/// present in a genome.
pub const MIN_PRESENCE_COVERAGE: f64 = 0.60;
pub const MIN_PRESENCE_IDENTITY: f64 = 0.85;

/// Per-genome typing summary.
#[derive(Debug, Clone, Default)]
pub struct GenomeTyping {
    pub genome: String,
    pub lineage: Option<String>,
    pub speciation: Vec<String>,
    pub resistance: Vec<ResWire>,
    pub markers_typed: Vec<String>,
    /// Catalogued markers carrying an absence-dependent rule (whole-gene
    /// deletion, or a presence/absence speciation call) that could NOT be
    /// evaluated for this genome because the input mode does not license the
    /// inference — an amplicon panel that never targeted the gene, or a
    /// clinical specimen too thin to cover it. Reported explicitly so a silent
    /// gene never reads as a deleted one.
    pub not_assessed: Vec<String>,
}

/// Full report across all genomes in the search, plus a corpus aggregate.
#[derive(Debug, Clone, Default)]
pub struct TypingReport {
    pub genomes: Vec<GenomeTyping>,
    /// `marker:change` → number of genomes carrying it (allele frequency
    /// numerator across the searched corpus).
    pub allele_counts: BTreeMap<String, usize>,
}

/// Build a typing report from the flat list of PAF records produced by a
/// typing search (records carrying `tp:Z:` tags). Pure and deterministic.
pub fn build_report(records: &[PafRecord], catalogue: &Catalogue) -> TypingReport {
    build_report_with_mode(records, catalogue, InputMode::default())
}

/// As [`build_report`], honouring the index's input mode.
///
/// The mode decides whether the *absence* of a marker may be read as evidence.
/// On whole-genome assemblies it may: a catalogued gene that fails to align is
/// deleted, and whole-gene deletion is itself a resistance mechanism. On
/// amplicon or clinical input it may not — silence there means "never
/// targeted" or "not covered", and calling it a deletion would manufacture a
/// resistance result from missing data. In those modes the affected markers are
/// reported under `not_assessed` instead.
pub fn build_report_with_mode(
    records: &[PafRecord],
    catalogue: &Catalogue,
    input_mode: InputMode,
) -> TypingReport {
    // Group records by genome, keeping (marker, wire, coverage, identity).
    struct Hit {
        wire: TypingWire,
        present: bool,
    }
    let mut by_genome: HashMap<String, Vec<Hit>> = HashMap::new();

    for r in records {
        let Some(wire) = r.tags.iter().find_map(|t| TypingWire::from_tag(t)) else {
            continue;
        };
        let span = r.query_end.saturating_sub(r.query_start);
        let present = marker_present(
            r.query_len,
            span,
            r.identity(),
            MIN_PRESENCE_COVERAGE,
            MIN_PRESENCE_IDENTITY,
        );
        by_genome
            .entry(r.target_name.clone())
            .or_default()
            .push(Hit { wire, present });
    }

    let presence_markers: HashSet<&str> =
        catalogue.presence.iter().map(|p| p.marker.as_str()).collect();

    let mut report = TypingReport::default();

    // Deterministic genome order.
    let mut genome_names: Vec<&String> = by_genome.keys().collect();
    genome_names.sort();

    for gname in genome_names {
        let hits = &by_genome[gname];
        let mut gt = GenomeTyping {
            genome: gname.clone(),
            ..Default::default()
        };
        // Dedup key for absence-derived calls, mirroring `seen_res` below:
        // (marker, change, drugs) — the drug set must be part of the key
        // because the same event is graded once per drug.
        let mut seen_res_absent: HashSet<(String, String, String)> = HashSet::new();

        // Which markers are present (met coverage/identity)?
        let present_markers: HashSet<&str> = hits
            .iter()
            .filter(|h| h.present)
            .map(|h| h.wire.marker.as_str())
            .collect();
        // Presence markers absent from this genome (no adequately-covered hit).
        let absent_presence: HashSet<String> = presence_markers
            .iter()
            .filter(|m| !present_markers.contains(*m))
            .map(|m| m.to_string())
            .collect();

        // Catalogued markers carrying a whole-gene-deletion resistance rule
        // that produced no adequately-covered alignment here.
        let absent_deletion_markers: Vec<&str> = catalogue
            .markers
            .iter()
            .filter(|m| {
                m.rules
                    .iter()
                    .any(|r| r.event == Some(StructuralEvent::GeneDeletion))
            })
            .map(|m| m.name.as_str())
            .filter(|name| !present_markers.contains(name))
            .collect();

        if input_mode.absence_is_evidence() {
            gt.speciation = resolve_presence(catalogue, &absent_presence);
            // Whole-gene deletion IS a resistance mechanism (e.g. loss of katG
            // confers isoniazid resistance). It cannot be seen by `type_marker`,
            // which only runs on markers that produced an alignment — an
            // entirely deleted gene produces none. So it is resolved here, the
            // one place that knows which catalogued markers never showed up.
            for name in &absent_deletion_markers {
                let Some(marker) = catalogue.marker(name) else {
                    continue;
                };
                let obs = StructuralObs {
                    marker_absent: true,
                    marker_present: false,
                    frameshift: false,
                    nonsense: false,
                    any_indel: false,
                };
                for call in interpret_structural(marker, &[], obs) {
                    let key = (
                        marker.name.clone(),
                        call.change.clone(),
                        call.drugs.join(","),
                    );
                    if seen_res_absent.insert(key) {
                        gt.resistance.push(ResWire {
                            marker: call.marker.clone(),
                            change: call.change.clone(),
                            drugs: call.drugs.clone(),
                            grade: call.grade.label().to_string(),
                            resistant: call.grade.is_resistant(),
                            source: call.source.clone(),
                        });
                    }
                }
            }
        } else {
            // Absence is uninformative in this mode: say so rather than
            // inferring a deletion (or an absent-genotype speciation label)
            // from data that was never able to show the gene.
            let mut na: Vec<String> = absent_presence.iter().cloned().collect();
            na.extend(absent_deletion_markers.iter().map(|s| s.to_string()));
            na.sort();
            na.dedup();
            gt.not_assessed = na;
            // Presence-based speciation still resolves for markers that WERE
            // seen; only the absent ones are withheld.
            gt.speciation = resolve_presence(catalogue, &HashSet::new());
        }

        // Acquired resistance genes confer resistance by being CARRIED
        // (blaCTX-M, mecA, vanA…), the inverse of the loss-of-function case
        // above. This is what makes an AMRFinderPlus-/ResFinder-style
        // acquired-gene catalogue work, and unlike absence it is valid in
        // every input mode: a gene that aligned is present whether the run was
        // a whole genome, an amplicon panel or a clinical specimen.
        for name in &present_markers {
            let Some(marker) = catalogue.marker(name) else { continue };
            if !marker
                .rules
                .iter()
                .any(|r| r.event == Some(StructuralEvent::GenePresence))
            {
                continue;
            }
            let obs = StructuralObs {
                marker_absent: false,
                marker_present: true,
                frameshift: false,
                nonsense: false,
                any_indel: false,
            };
            for call in interpret_structural(marker, &[], obs) {
                let key = (
                    marker.name.clone(),
                    call.change.clone(),
                    call.drugs.join(","),
                );
                if seen_res_absent.insert(key) {
                    gt.resistance.push(ResWire {
                        marker: call.marker.clone(),
                        change: call.change.clone(),
                        drugs: call.drugs.clone(),
                        grade: call.grade.label().to_string(),
                        resistant: call.grade.is_resistant(),
                        source: call.source.clone(),
                    });
                }
            }
        }

        // Resistance: collect from all markers, deduping identical calls.
        // The dedup key MUST include the drug set: the WHO catalogue grades the
        // same mutation once per drug (gyrA D94G is graded separately for
        // levofloxacin and moxifloxacin), so keying on (marker, change) alone
        // silently drops every drug after the first — which zeroed
        // moxifloxacin sensitivity on the real TB pilot.
        let mut seen_res: HashSet<(String, String, String)> = HashSet::new();
        let mut seen_allele: HashSet<(String, String)> = HashSet::new();
        let mut barcode_obs: Vec<BarcodeObs> = Vec::new();
        for h in hits {
            gt.markers_typed.push(h.wire.marker.clone());
            for res in &h.wire.res {
                let key = (
                    h.wire.marker.clone(),
                    res.change.clone(),
                    res.drugs.join(","),
                );
                if seen_res.insert(key) {
                    gt.resistance.push(res.clone());
                    // Corpus allele counter — keyed on the ALLELE, so a
                    // mutation graded for several drugs counts once per genome.
                    if seen_allele.insert((h.wire.marker.clone(), res.change.clone())) {
                        *report
                            .allele_counts
                            .entry(format!("{}:{}", h.wire.marker, res.change))
                            .or_insert(0) += 1;
                    }
                }
            }
            for &(pos, alt) in &h.wire.bc {
                barcode_obs.push(BarcodeObs {
                    marker: h.wire.marker.clone(),
                    ref_pos: pos,
                    alt,
                });
            }
        }
        gt.markers_typed.sort();
        gt.markers_typed.dedup();
        gt.lineage = assign_lineage(catalogue, &barcode_obs);

        report.genomes.push(gt);
    }

    report
}

/// Write a per-genome typing report as TSV.
pub fn write_tsv<W: Write>(w: &mut W, report: &TypingReport) -> std::io::Result<()> {
    writeln!(
        w,
        "genome\tlineage\tspeciation\tresistant_drugs\tresistance_calls\tmarkers_typed\tnot_assessed"
    )?;
    for g in &report.genomes {
        let drugs: HashSet<&str> = g
            .resistance
            .iter()
            .filter(|r| r.resistant)
            .flat_map(|r| r.drugs.iter().map(|s| s.as_str()))
            .collect();
        let mut drugs: Vec<&str> = drugs.into_iter().collect();
        drugs.sort();
        // `marker_change` matches the naming used by curated truth tables
        // (e.g. the Typhoid Genomics Consortium's `gyrA_S83F` columns), so a
        // variant-level concordance join needs no translation.
        // One display entry per distinct allele: a mutation graded for several
        // drugs yields several rules but is one call.
        let mut seen_call = HashSet::new();
        let calls: Vec<String> = g
            .resistance
            .iter()
            .map(|r| {
                if r.marker.is_empty() {
                    format!("{}({})", r.change, r.grade)
                } else {
                    format!("{}_{}({})", r.marker, r.change, r.grade)
                }
            })
            .filter(|c| seen_call.insert(c.clone()))
            .collect();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            g.genome,
            g.lineage.as_deref().unwrap_or("-"),
            if g.speciation.is_empty() { "-".to_string() } else { g.speciation.join(";") },
            if drugs.is_empty() { "-".to_string() } else { drugs.join(";") },
            if calls.is_empty() { "-".to_string() } else { calls.join(";") },
            g.markers_typed.join(";"),
            // Markers whose absence could not be interpreted in this input
            // mode. Empty for assembly input, where absence IS evidence.
            if g.not_assessed.is_empty() { "-".to_string() } else { g.not_assessed.join(";") },
        )?;
    }
    Ok(())
}

/// Write the corpus allele-frequency aggregate as TSV.
pub fn write_allele_freq_tsv<W: Write>(w: &mut W, report: &TypingReport) -> std::io::Result<()> {
    let n = report.genomes.len().max(1);
    writeln!(w, "allele\tn_genomes\tn_total\tfrequency")?;
    for (allele, count) in &report.allele_counts {
        writeln!(
            w,
            "{}\t{}\t{}\t{:.4}",
            allele,
            count,
            report.genomes.len(),
            *count as f64 / n as f64
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::typing::{type_marker, TypingWire};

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

[[marker]]
name = "RD9"
kind = "noncoding"
ref_cds = "ACGTACGTACGT"

[[presence]]
marker = "RD9"
present_genotype = "M. tuberculosis"
absent_genotype = "M. bovis branch"
"#;

    fn rec(query: &str, target: &str, qlen: usize, span: usize, matches: usize, tag: &str) -> PafRecord {
        PafRecord {
            query_name: query.into(),
            query_len: qlen,
            query_start: 0,
            query_end: span,
            strand: '+',
            target_name: target.into(),
            target_len: 1000,
            target_start: 0,
            target_end: span,
            num_matches: matches,
            alignment_len: span,
            mapq: 60,
            tags: vec![tag.to_string()],
        }
    }

    #[test]
    fn aggregates_resistance_and_allele_frequency() {
        let cat = crate::typing::catalogue::Catalogue::from_toml_str(CAT).unwrap();
        let m = cat.marker("gyrA").unwrap();
        // Two genomes carry gyrA S3F, one is wild-type.
        let t_mut = TypingWire::from_typing(&type_marker(m, b"ATGAAATCTGGG", b"ATGAAATTTGGG")).to_tag();
        let t_wt = TypingWire::from_typing(&type_marker(m, b"ATGAAATCTGGG", b"ATGAAATCTGGG")).to_tag();
        let records = vec![
            rec("gyrA", "genomeA", 12, 12, 11, &t_mut),
            rec("gyrA", "genomeB", 12, 12, 11, &t_mut),
            rec("gyrA", "genomeC", 12, 12, 12, &t_wt),
        ];
        let report = build_report(&records, &cat);
        assert_eq!(report.genomes.len(), 3);
        // Allele frequency: 2 of 3 genomes carry gyrA:S3F.
        assert_eq!(report.allele_counts.get("gyrA:S3F"), Some(&2));
        let a = report.genomes.iter().find(|g| g.genome == "genomeA").unwrap();
        assert!(a.resistance.iter().any(|r| r.change == "S3F" && r.resistant));
        let c = report.genomes.iter().find(|g| g.genome == "genomeC").unwrap();
        assert!(c.resistance.is_empty());
    }

    #[test]
    fn same_mutation_graded_for_two_drugs_yields_both() {
        // REGRESSION: the WHO catalogue grades one mutation once per drug
        // (gyrA D94G for levofloxacin AND moxifloxacin). Deduping on
        // (marker, change) dropped every drug after the first, which zeroed
        // moxifloxacin sensitivity on the real TB pilot.
        let cat = crate::typing::catalogue::Catalogue::from_toml_str(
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
grade = "assoc_r"
"#,
        )
        .unwrap();
        let m = cat.marker("gyrA").unwrap();
        let tag = TypingWire::from_typing(&type_marker(m, b"ATGAAATCTGGG", b"ATGAAATTTGGG")).to_tag();
        let report = build_report(&[rec("gyrA", "g1", 12, 12, 11, &tag)], &cat);
        let g = &report.genomes[0];
        let drugs: Vec<&str> = g
            .resistance
            .iter()
            .flat_map(|r| r.drugs.iter().map(|s| s.as_str()))
            .collect();
        assert!(
            drugs.contains(&"levofloxacin") && drugs.contains(&"moxifloxacin"),
            "both drugs must survive, got {drugs:?}"
        );
        // …but the allele is counted once for the corpus frequency.
        assert_eq!(report.allele_counts.get("gyrA:S3F"), Some(&1));
        // …and rendered once in the TSV.
        let mut tsv = Vec::new();
        write_tsv(&mut tsv, &report).unwrap();
        let tsv = String::from_utf8(tsv).unwrap();
        assert_eq!(tsv.matches("gyrA_S3F").count(), 1, "one display entry:\n{tsv}");
    }

    #[test]
    fn rd9_absence_gives_speciation() {
        let cat = crate::typing::catalogue::Catalogue::from_toml_str(CAT).unwrap();
        // A genome with only a gyrA hit and NO RD9 hit → RD9 absent → M. bovis.
        let m = cat.marker("gyrA").unwrap();
        let tag = TypingWire::from_typing(&type_marker(m, b"ATGAAATCTGGG", b"ATGAAATCTGGG")).to_tag();
        let records = vec![rec("gyrA", "genomeX", 12, 12, 12, &tag)];
        let report = build_report(&records, &cat);
        let g = &report.genomes[0];
        assert_eq!(g.speciation, vec!["M. bovis branch".to_string()]);
    }

    #[test]
    fn rd9_presence_gives_tb() {
        let cat = crate::typing::catalogue::Catalogue::from_toml_str(CAT).unwrap();
        let gyra = cat.marker("gyrA").unwrap();
        let rd9 = cat.marker("RD9").unwrap();
        let tag_g = TypingWire::from_typing(&type_marker(gyra, b"ATGAAATCTGGG", b"ATGAAATCTGGG")).to_tag();
        let tag_r = TypingWire::from_typing(&type_marker(rd9, b"ACGTACGTACGT", b"ACGTACGTACGT")).to_tag();
        let records = vec![
            rec("gyrA", "genomeY", 12, 12, 12, &tag_g),
            rec("RD9", "genomeY", 12, 12, 12, &tag_r),
        ];
        let report = build_report(&records, &cat);
        assert_eq!(report.genomes[0].speciation, vec!["M. tuberculosis".to_string()]);
    }
}

#[cfg(test)]
mod input_mode_tests {
    use super::*;
    use crate::io::paf::PafRecord;

    /// Catalogue with a whole-gene-deletion resistance rule (the shape of the
    /// real WHO rule: loss of katG confers isoniazid resistance) plus an
    /// ordinary point rule, so we can check the point call keeps working while
    /// the absence call is gated.
    const CAT: &str = r#"
schema_version = 0
organism = "T"

[[marker]]
name = "katG"
kind = "cds"
ref_cds = "ATGAAATCTGGG"

[[marker.rule]]
event = "gene_deletion"
drugs = ["isoniazid"]
grade = "assoc_r"

[[marker]]
name = "gyrA"
kind = "cds"
ref_cds = "ATGAAATCTGGG"
"#;

    /// A PAF record for a marker that DID align, carrying a typing tag. Used to
    /// put one genome in the report; katG is deliberately never reported, which
    /// is what "absent" looks like to the report stage.
    fn present_record(genome: &str, marker: &str) -> PafRecord {
        let wire = TypingWire {
            marker: marker.to_string(),
            aa: Vec::new(),
            res: Vec::new(),
            bc: Vec::new(),
            frameshift: false,
            sv: Vec::new(),
        };
        PafRecord {
            query_name: marker.to_string(),
            query_len: 12,
            query_start: 0,
            query_end: 12,
            strand: '+',
            target_name: genome.to_string(),
            target_len: 100,
            target_start: 0,
            target_end: 12,
            num_matches: 12,
            alignment_len: 12,
            mapq: 60,
            tags: vec![wire.to_tag()],
        }
    }

    fn report_for(mode: InputMode) -> TypingReport {
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        // gyrA aligns; katG does not appear at all.
        let records = vec![present_record("g1", "gyrA")];
        build_report_with_mode(&records, &cat, mode)
    }

    #[test]
    fn assembly_mode_reports_absent_gene_as_deletion() {
        // With a whole genome in hand, a catalogued gene that produced no
        // alignment really is missing, and its loss is a resistance mechanism.
        let report = report_for(InputMode::Assembly);
        let g = &report.genomes[0];
        assert!(
            g.resistance
                .iter()
                .any(|r| r.change == "katG_deletion" && r.drugs.contains(&"isoniazid".to_string())),
            "assembly input should call the katG deletion, got {:?}",
            g.resistance
        );
        assert!(
            g.not_assessed.is_empty(),
            "nothing is withheld on assembly input, got {:?}",
            g.not_assessed
        );
    }

    #[test]
    fn amplicon_mode_withholds_deletion_call() {
        // REGRESSION: a targeted panel that never amplified katG must not have
        // its silence read as a deletion — that would invent an isoniazid
        // resistance call out of data that could never have shown the gene.
        let report = report_for(InputMode::Amplicon);
        let g = &report.genomes[0];
        assert!(
            !g.resistance.iter().any(|r| r.change == "katG_deletion"),
            "amplicon input must NOT infer a deletion, got {:?}",
            g.resistance
        );
        assert!(
            g.not_assessed.iter().any(|m| m == "katG"),
            "katG should be reported as not assessed, got {:?}",
            g.not_assessed
        );
    }

    #[test]
    fn clinical_mode_withholds_deletion_call() {
        // Same for a low-biomass clinical specimen, where absence may only mean
        // the organism was too sparse to cover the gene.
        let report = report_for(InputMode::Clinical);
        let g = &report.genomes[0];
        assert!(
            !g.resistance.iter().any(|r| r.change == "katG_deletion"),
            "clinical input must NOT infer a deletion, got {:?}",
            g.resistance
        );
        assert!(g.not_assessed.iter().any(|m| m == "katG"));
    }

    #[test]
    fn default_mode_is_assembly_so_existing_behaviour_is_unchanged() {
        // `build_report` (no mode) and indices written before `input_mode`
        // existed must behave exactly as before.
        let cat = Catalogue::from_toml_str(CAT).unwrap();
        let records = vec![present_record("g1", "gyrA")];
        let legacy = build_report(&records, &cat);
        let explicit = build_report_with_mode(&records, &cat, InputMode::Assembly);
        assert_eq!(
            legacy.genomes[0].resistance.len(),
            explicit.genomes[0].resistance.len()
        );
        assert_eq!(InputMode::default(), InputMode::Assembly);
    }

    #[test]
    fn min_abundance_defaults_match_the_input_kind() {
        // Assemblies carry no read errors; amplicons are deep enough to filter
        // hard; clinical specimens must filter gently or the low-abundance
        // target is deleted along with the errors.
        assert_eq!(InputMode::Assembly.default_min_abundance(), 1);
        assert_eq!(InputMode::Amplicon.default_min_abundance(), 3);
        assert_eq!(InputMode::Clinical.default_min_abundance(), 2);
        assert!(InputMode::Assembly.absence_is_evidence());
        assert!(!InputMode::Amplicon.absence_is_evidence());
        assert!(!InputMode::Clinical.absence_is_evidence());
    }
}
