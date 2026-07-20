//! End-to-end algorithmic validation of the typing module.
//!
//! These tests drive the full public typing stack — alignment → variant call →
//! HGVS → catalogue interpretation — over controlled synthetic sequences, so
//! the logic is validated deterministically without needing reference genomes
//! or network access. Real-genome validation (Typhi + M. tuberculosis vs.
//! TB-Profiler / Mykrobe) is a separate harness that reuses these same public
//! entry points; see `docs/design/typing-and-genotyping.md`.

use std::collections::HashSet;

use dragon::typing::catalogue::Catalogue;
use dragon::typing::interpret::{
    StructuralObs,
    assign_lineage, interpret_structural, marker_present, resolve_presence, BarcodeObs,
};
use dragon::typing::type_marker;

// ── Mycobacterium tuberculosis: all four variant classes it needs ──────────

const TB: &str = r#"
schema_version = 0
organism = "Mycobacterium tuberculosis complex"

# rpoB: rifampicin point mutation (codon 5 Ser->Leu here, S450L in real numbering)
[[marker]]
name = "rpoB"
kind = "cds"
ref_cds = "ATGAAAGGGCCCTCGGAT"

[[marker.rule]]
hgvs_p = "S5L"
drugs = ["rifampicin"]
grade = "assoc_r"
source = "TODO:WHO2023"

# inhA promoter: non-coding c.-15C>T (region numbered from -30)
[[marker]]
name = "inhA_promoter"
kind = "noncoding"
coord_start = -30
ref_cds = "AAAAAAAAAAAAAAACAAAAAAAAAAAAAAAAAAAAAAAA"

[[marker.rule]]
hgvs_c = "c.-15C>T"
drugs = ["isoniazid", "ethionamide"]
grade = "assoc_r"
source = "TODO:WHO2023"

# katG: whole-gene deletion + large intragenic deletion → isoniazid
[[marker]]
name = "katG"
kind = "cds"
ref_cds = "ATGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"

[[marker.rule]]
event = "gene_deletion"
drugs = ["isoniazid"]
grade = "assoc_r"
source = "TODO:WHO2023"

[[marker.rule]]
event = "large_deletion"
min_del_len = 30
drugs = ["isoniazid"]
grade = "assoc_r"
source = "TODO:WHO2023"

# RD9 region for MTBC speciation
[[marker]]
name = "RD9"
kind = "noncoding"
ref_cds = "ACGTACGTACGT"

[[presence]]
marker = "RD9"
present_genotype = "M. tuberculosis (sensu stricto)"
absent_genotype = "MTBC non-tuberculosis branch"
"#;

#[test]
fn tb_rpob_point_mutation_confers_rifampicin_resistance() {
    let cat = Catalogue::from_toml_str(TB).unwrap();
    let m = cat.marker("rpoB").unwrap();
    // codon 5 TCG (Ser) -> TTG (Leu): single base change at position 13.
    let refa = b"ATGAAAGGGCCCTCGGAT";
    let sam = b"ATGAAAGGGCCCTTGGAT";
    let t = type_marker(m, refa, sam);
    assert_eq!(t.aa_changes.len(), 1, "one aa change");
    assert_eq!(t.aa_changes[0].short(), "S5L");
    assert_eq!(t.aa_changes[0].hgvs_p(), "p.Ser5Leu");
    assert_eq!(t.resistance.len(), 1);
    assert!(t.resistance[0].grade.is_resistant());
    assert!(t.resistance[0]
        .drugs
        .contains(&"rifampicin".to_string()));
}

#[test]
fn tb_inha_promoter_noncoding_mutation() {
    let cat = Catalogue::from_toml_str(TB).unwrap();
    let m = cat.marker("inhA_promoter").unwrap();
    // C at reference position 15 (label -30 + 15 = -15) -> T.
    let mut refa = vec![b'A'; 40];
    refa[15] = b'C';
    let mut sam = vec![b'A'; 40];
    sam[15] = b'T';
    let t = type_marker(m, &refa, &sam);
    assert!(t.aa_changes.is_empty(), "non-coding: no aa changes");
    assert_eq!(t.resistance.len(), 1, "one promoter rule hit");
    assert_eq!(t.resistance[0].change, "c.-15C>T");
    assert!(t.resistance[0].drugs.contains(&"isoniazid".to_string()));
}

#[test]
fn tb_katg_large_intragenic_deletion() {
    let cat = Catalogue::from_toml_str(TB).unwrap();
    let m = cat.marker("katG").unwrap();
    // 40 bp deletion within the 60 bp reference (positions 10..50).
    let refa = m.ref_cds.as_bytes().to_vec();
    let mut sam = refa.clone();
    for i in 10..50 {
        sam[i] = b'-';
    }
    let t = type_marker(m, &refa, &sam);
    assert!(!t.indel_events.is_empty(), "a structural event is detected");
    // The large_deletion rule (min 30 bp) fires → isoniazid resistance.
    assert!(
        t.resistance.iter().any(|r| r.grade.is_resistant()
            && r.drugs.contains(&"isoniazid".to_string())),
        "large deletion confers INH-R: {:?}",
        t.resistance
    );
}

#[test]
fn tb_katg_whole_gene_deletion_via_presence_layer() {
    // Whole-gene loss is a presence-absence decision (search layer), applied
    // through interpret_structural with marker_absent = true.
    let cat = Catalogue::from_toml_str(TB).unwrap();
    let m = cat.marker("katG").unwrap();
    let absent = StructuralObs { marker_absent: true, ..Default::default() };
    let calls = interpret_structural(m, &[], absent);
    assert!(
        calls.iter().any(|c| c.change == "katG_deletion"
            && c.drugs.contains(&"isoniazid".to_string())),
        "whole-gene katG loss → INH-R: {:?}",
        calls
    );
    // When present, no structural call fires.
    assert!(interpret_structural(m, &[], StructuralObs::default()).is_empty());
}

#[test]
fn tb_rd9_presence_absence_speciation() {
    let cat = Catalogue::from_toml_str(TB).unwrap();
    // RD9 absent: coverage far below threshold.
    let absent = !marker_present(100, 5, 0.99, 0.80, 0.90);
    assert!(absent, "5/100 covered → absent");
    let mut absent_set = HashSet::new();
    absent_set.insert("RD9".to_string());
    let labels = resolve_presence(&cat, &absent_set);
    assert_eq!(labels, vec!["MTBC non-tuberculosis branch".to_string()]);

    // RD9 present: high coverage & identity.
    assert!(marker_present(100, 98, 0.99, 0.80, 0.90));
    let labels = resolve_presence(&cat, &HashSet::new());
    assert_eq!(
        labels,
        vec!["M. tuberculosis (sensu stricto)".to_string()]
    );
}

// ── Salmonella Typhi: QRDR + GenoTyphi-style hierarchical lineage ───────────

const TYPHI: &str = r#"
schema_version = 0
organism = "Salmonella enterica serovar Typhi"

[[marker]]
name = "gyrA"
kind = "cds"
ref_cds = "ATGAAATCTGGGGATCCC"

[[marker.rule]]
hgvs_p = "S3F"
drugs = ["ciprofloxacin", "nalidixic acid"]
grade = "assoc_r"
source = "TODO:PMID"

# Two nested lineage SNPs anchored to gyrA for the hierarchical resolver.
[[barcode]]
genotype = "4.3.1"
marker = "gyrA"
ref_pos = 4
alt = "T"

[[barcode]]
genotype = "4.3.1.1"
marker = "gyrA"
ref_pos = 5
alt = "G"
parent = "4.3.1"
"#;

#[test]
fn typhi_gyra_qrdr_s83f_style_call() {
    let cat = Catalogue::from_toml_str(TYPHI).unwrap();
    let m = cat.marker("gyrA").unwrap();
    // codon 3 TCT (Ser) -> TTT (Phe): C->T at position 7.
    let refa = b"ATGAAATCTGGGGATCCC";
    let sam = b"ATGAAATTTGGGGATCCC";
    let t = type_marker(m, refa, sam);
    assert_eq!(t.aa_changes[0].short(), "S3F");
    assert_eq!(t.resistance[0].drugs.len(), 2);
    assert!(t.resistance[0].grade.is_resistant());
}

#[test]
fn typhi_hierarchical_lineage_resolves_to_deepest() {
    let cat = Catalogue::from_toml_str(TYPHI).unwrap();
    // Genome carries both nested SNPs → deepest genotype 4.3.1.1.
    let obs = vec![
        BarcodeObs { marker: "gyrA".into(), ref_pos: 4, alt: 'T' },
        BarcodeObs { marker: "gyrA".into(), ref_pos: 5, alt: 'G' },
    ];
    assert_eq!(assign_lineage(&cat, &obs).as_deref(), Some("4.3.1.1"));

    // Only the parent SNP → resolves to 4.3.1.
    let obs = vec![BarcodeObs { marker: "gyrA".into(), ref_pos: 4, alt: 'T' }];
    assert_eq!(assign_lineage(&cat, &obs).as_deref(), Some("4.3.1"));
}
