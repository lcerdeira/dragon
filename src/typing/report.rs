//! Typing report: aggregate per-genome resistance + lineage from the `tp:Z:`
//! tags emitted during an align-once typing search, and roll up corpus-wide
//! allele frequencies (the "report-everywhere" payoff — allele prevalence
//! across the whole indexed collection falls straight out of the group sizes).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;

use crate::io::paf::PafRecord;

use super::catalogue::Catalogue;
use super::interpret::{assign_lineage, marker_present, resolve_presence, BarcodeObs};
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

        // Which markers are present (met coverage/identity)?
        let present_markers: HashSet<&str> = hits
            .iter()
            .filter(|h| h.present)
            .map(|h| h.wire.marker.as_str())
            .collect();
        // Presence markers absent from this genome (no adequately-covered hit).
        let absent_markers: HashSet<String> = presence_markers
            .iter()
            .filter(|m| !present_markers.contains(*m))
            .map(|m| m.to_string())
            .collect();
        gt.speciation = resolve_presence(catalogue, &absent_markers);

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
        "genome\tlineage\tspeciation\tresistant_drugs\tresistance_calls\tmarkers_typed"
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
            "{}\t{}\t{}\t{}\t{}\t{}",
            g.genome,
            g.lineage.as_deref().unwrap_or("-"),
            if g.speciation.is_empty() { "-".to_string() } else { g.speciation.join(";") },
            if drugs.is_empty() { "-".to_string() } else { drugs.join(";") },
            if calls.is_empty() { "-".to_string() } else { calls.join(";") },
            g.markers_typed.join(";"),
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
