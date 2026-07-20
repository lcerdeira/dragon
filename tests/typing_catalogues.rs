//! Validate the shipped catalogues (`catalogues/*.toml`) through the real
//! typing caller: take each real reference CDS, introduce the documented
//! resistance substitution at its real codon, and confirm the call + grade.
//! This exercises the actual reference sequences + rules, not synthetic ones.

use std::path::PathBuf;

use dragon::typing::catalogue::Catalogue;
use dragon::typing::type_marker;

fn catalogue(name: &str) -> Catalogue {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("catalogues")
        .join(name);
    Catalogue::from_path(&p).unwrap_or_else(|e| panic!("load {}: {e}", p.display()))
}

/// Replace the 1-based `codon` of `cds` with `new_codon`, returning the mutant.
fn mutate_codon(cds: &str, codon: usize, new_codon: &str) -> Vec<u8> {
    let mut b = cds.as_bytes().to_vec();
    let start = (codon - 1) * 3;
    b[start..start + 3].copy_from_slice(new_codon.as_bytes());
    b
}

#[test]
fn typhi_catalogue_calls_gyra_s83f() {
    let cat = catalogue("salmonella_typhi.toml");
    let m = cat.marker("gyrA").expect("gyrA marker");
    // Wild-type codon 83 is Ser (verified at build time). Mutate to Phe (TTC).
    let sample = mutate_codon(&m.ref_cds, 83, "TTC");
    let t = type_marker(m, m.ref_cds.as_bytes(), &sample);
    assert!(
        t.aa_changes.iter().any(|c| c.short() == "S83F"),
        "expected S83F, got {:?}",
        t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
    );
    assert!(t.resistance.iter().any(|r| r.change == "S83F" && r.grade.is_resistant()));
}

#[test]
fn typhi_catalogue_calls_parc_s80i() {
    let cat = catalogue("salmonella_typhi.toml");
    let m = cat.marker("parC").expect("parC marker");
    // Ser80 -> Ile (ATT).
    let sample = mutate_codon(&m.ref_cds, 80, "ATT");
    let t = type_marker(m, m.ref_cds.as_bytes(), &sample);
    assert!(t.resistance.iter().any(|r| r.change == "S80I" && r.grade.is_resistant()));
}

#[test]
fn tb_catalogue_calls_rpob_s450l() {
    let cat = catalogue("mycobacterium_tuberculosis.toml");
    let m = cat.marker("rpoB").expect("rpoB marker");
    // Ser450 -> Leu (CTG). Confirms the RRDR numbering matches the rule.
    let sample = mutate_codon(&m.ref_cds, 450, "CTG");
    let t = type_marker(m, m.ref_cds.as_bytes(), &sample);
    assert!(
        t.resistance.iter().any(|r| r.change == "S450L" && r.grade.is_resistant()),
        "expected S450L rifampicin resistance, got {:?}",
        t.resistance
    );
}

#[test]
fn tb_catalogue_calls_katg_s315t_and_large_deletion() {
    let cat = catalogue("mycobacterium_tuberculosis.toml");
    let m = cat.marker("katG").expect("katG marker");
    // Point: Ser315 -> Thr (ACC).
    let sample = mutate_codon(&m.ref_cds, 315, "ACC");
    let t = type_marker(m, m.ref_cds.as_bytes(), &sample);
    assert!(t.resistance.iter().any(|r| r.change == "S315T" && r.grade.is_resistant()));

    // Structural: a 60 bp intragenic deletion → large_deletion rule fires.
    let cds = m.ref_cds.as_bytes();
    let mut ref_aln = cds.to_vec();
    let mut sam_aln = cds.to_vec();
    // Represent an aligned deletion of 60 bp starting at position 300.
    for i in 300..360 {
        sam_aln[i] = b'-';
    }
    // Trim both to a common window so the aligned strings stay equal length.
    ref_aln.truncate(600);
    sam_aln.truncate(600);
    let t2 = type_marker(m, &ref_aln, &sam_aln);
    assert!(
        t2.resistance
            .iter()
            .any(|r| r.grade.is_resistant() && r.drugs.iter().any(|d| d == "isoniazid")),
        "60bp katG deletion should confer INH-R: {:?}",
        t2.resistance
    );
}

#[test]
fn both_catalogues_load_and_have_verified_markers() {
    let typhi = catalogue("salmonella_typhi.toml");
    assert!(typhi.marker("gyrA").is_some());
    assert!(typhi.marker("parC").is_some());
    assert!(typhi.marker("gyrB").is_some());
    // Real CDSs are DNA, not placeholders.
    for m in &typhi.markers {
        assert!(
            m.ref_cds.bytes().all(|b| matches!(b, b'A'|b'C'|b'G'|b'T')),
            "marker {} has a non-DNA ref_cds",
            m.name
        );
    }
    let tb = catalogue("mycobacterium_tuberculosis.toml");
    for g in ["rpoB", "katG", "gyrA", "embB", "pncA", "inhA"] {
        assert!(tb.marker(g).is_some(), "TB catalogue missing {g}");
    }
}
