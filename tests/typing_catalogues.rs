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
    // SARS-CoV-2: same engine, a viral catalogue — the pan-organism claim.
    let sars = catalogue("sars_cov_2.toml");
    let nsp5 = sars.marker("nsp5_3CLpro").expect("3CLpro marker");
    assert!(nsp5.rules.iter().any(|r| r.hgvs_p.as_deref() == Some("E166V")),
            "nirmatrelvir E166V rule present");
    assert!(sars.marker("Spike").is_some(), "Spike marker present");
    for m in &sars.markers {
        assert!(m.ref_cds.bytes().all(|b| matches!(b, b'A'|b'C'|b'G'|b'T')),
                "SARS marker {} has a non-DNA ref_cds", m.name);
    }
}

#[test]
fn sars_cov2_nirmatrelvir_call_from_alignment() {
    // Drive the viral catalogue through the caller: mutate 3CLpro codon 166
    // (Glu) to Val and confirm the nirmatrelvir call — proving the same codon
    // caller types a virus.
    let sars = catalogue("sars_cov_2.toml");
    let m = sars.marker("nsp5_3CLpro").unwrap();
    let mut sample = m.ref_cds.as_bytes().to_vec();
    // Glu (GAA/GAG) -> Val (GTG): change middle base of codon 166.
    let p = (166 - 1) * 3 + 1;
    sample[p] = b'T';
    let t = type_marker(m, m.ref_cds.as_bytes(), &sample);
    assert!(
        t.resistance.iter().any(|r| r.change == "E166V"
            && r.drugs.iter().any(|d| d == "nirmatrelvir")),
        "expected E166V nirmatrelvir call, got {:?}",
        t.resistance
    );
}

// ---------------------------------------------------------------------------
// Mycoplasma — the numbering traps and translation table 4
// ---------------------------------------------------------------------------

/// Replace the 1-based nucleotide `pos` of a non-coding marker.
fn mutate_base(seq: &str, pos: usize, new: u8) -> Vec<u8> {
    let mut b = seq.as_bytes().to_vec();
    b[pos - 1] = new;
    b
}

#[test]
fn genitalium_23s_calls_macrolide_resistance_at_the_right_position() {
    // A2059G in the conventional E. coli numbering is position 2072 in this
    // organism's own frame (+13). If the catalogue had been written in E. coli
    // coordinates, mutating 2072 would call nothing.
    let cat = catalogue("mycoplasma_genitalium.toml");
    let m = cat.marker("23S_rRNA").expect("23S_rRNA marker");
    let mutant = mutate_base(&m.ref_cds, 2072, b'G');
    let t = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    assert!(
        t.resistance
            .iter()
            .any(|r| r.grade.is_resistant() && r.drugs.iter().any(|d| d == "azithromycin")),
        "expected azithromycin resistance from 2072A>G (A2059G E. coli), got {:?}",
        t.resistance
    );
}

#[test]
fn genitalium_parc_calls_s83i_the_dominant_fluoroquinolone_marker() {
    let cat = catalogue("mycoplasma_genitalium.toml");
    let m = cat.marker("parC").expect("parC marker");
    // Ser83 -> Ile (ATT). Codon 83 is this organism's numbering, NOT E. coli's.
    let mutant = mutate_codon(&m.ref_cds, 83, "ATT");
    let t = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    assert!(
        t.aa_changes.iter().any(|c| c.short() == "S83I"),
        "expected S83I, got {:?}",
        t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
    );
    assert!(
        t.resistance
            .iter()
            .any(|r| r.change == "S83I" && r.grade.is_resistant()),
        "S83I must be graded resistance-associated, got {:?}",
        t.resistance
    );
}

#[test]
fn genitalium_parc_grades_s83r_as_resistant() {
    // REGRESSION, clinically load-bearing. S83R was first graded `uncertain`
    // here on a misreading of the source cohort: it is NOT among the variants
    // seen only in cured infections. Both S83R cases in the pooled cohort
    // FAILED moxifloxacin (2/2, P=.0022). Grading it uncertain would tell a
    // clinician that a moxifloxacin-resistant infection is treatable with
    // moxifloxacin — an error in the one direction that harms a patient.
    let cat = catalogue("mycoplasma_genitalium.toml");
    let m = cat.marker("parC").expect("parC marker");
    let mutant = mutate_codon(&m.ref_cds, 83, "CGT"); // Ser -> Arg
    let t = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    let call = t
        .resistance
        .iter()
        .find(|r| r.change == "S83R")
        .expect("S83R must be catalogued");
    assert!(
        call.grade.is_resistant(),
        "S83R is associated with moxifloxacin failure and must be graded \
         resistance-associated, got {:?}",
        call.grade
    );
}

#[test]
fn mycoplasma_rules_carry_a_primary_citation() {
    // Every graded rule should name the paper that justifies its grade, so a
    // reviewer can check one rule at a time. The single deliberate exception is
    // M. pneumoniae A2067G, kept as `uncertain` precisely because no MIC or
    // outcome data was located for it.
    for name in ["mycoplasma_genitalium.toml", "mycoplasma_pneumoniae.toml"] {
        let cat = catalogue(name);
        for m in &cat.markers {
            for r in &m.rules {
                let change = r
                    .hgvs_p
                    .clone()
                    .or_else(|| r.hgvs_c.clone())
                    .unwrap_or_default();
                if change == "c.2067A>G" {
                    continue; // documented exception
                }
                assert!(
                    r.pmid.is_some(),
                    "{name}: {}/{change} has no primary citation",
                    m.name
                );
            }
        }
    }
}

#[test]
fn genitalium_parc_grades_unvalidated_variants_as_uncertain() {
    // D87N is common but was found only in successfully treated infections, so
    // it must NOT be reported as conferring resistance. Over-grading here would
    // send a curable patient to a second-line drug.
    let cat = catalogue("mycoplasma_genitalium.toml");
    let m = cat.marker("parC").expect("parC marker");
    let mutant = mutate_codon(&m.ref_cds, 87, "AAT"); // Asp -> Asn
    let t = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    let call = t
        .resistance
        .iter()
        .find(|r| r.change == "D87N")
        .expect("D87N should be catalogued (as uncertain)");
    // Contrast with S83R above: that one DOES fail treatment and is graded
    // resistant. The distinction is the whole point of grading per variant.
    assert!(
        !call.grade.is_resistant(),
        "D87N has no demonstrated failure association and must not be graded \
         resistant, got {:?}",
        call.grade
    );
}

#[test]
fn genitalium_parc_reads_internal_tga_as_tryptophan_not_stop() {
    // REGRESSION: Mollicutes use NCBI translation table 4. parC carries
    // internal TGA at codons 96 and 100 — a few codons past the QRDR. Under
    // table 11 those are stops, which would both truncate the protein and fire
    // `nonsense` loss-of-function rules on a perfectly intact gene.
    let cat = catalogue("mycoplasma_genitalium.toml");
    assert_eq!(
        cat.translation_table,
        dragon::typing::genetic_code::TransTable::Mollicute,
        "the M. genitalium catalogue must declare translation table 4"
    );
    let m = cat.marker("parC").expect("parC marker");
    assert_eq!(
        &m.ref_cds[95 * 3..95 * 3 + 3],
        "TGA",
        "fixture assumption: codon 96 is TGA"
    );
    // Type the wild-type against itself: no changes, and crucially no nonsense.
    let t = type_marker(m, m.ref_cds.as_bytes(), m.ref_cds.as_bytes());
    assert!(
        !t.aa_changes.iter().any(|c| c.is_nonsense()),
        "wild-type parC must not contain a nonsense call, got {:?}",
        t.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
    );
    // And a substitution at the TGA codon must read as a change FROM Trp.
    let mutant = mutate_codon(&m.ref_cds, 96, "AAA"); // Trp -> Lys under table 4
    let t2 = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    assert!(
        t2.aa_changes.iter().any(|c| c.short() == "W96K"),
        "codon 96 must read as Trp (table 4), got {:?}",
        t2.aa_changes.iter().map(|c| c.short()).collect::<Vec<_>>()
    );
}

#[test]
fn pneumoniae_23s_calls_a2063g_in_organism_numbering() {
    // A2063G is the organism's OWN numbering — it is NOT E. coli numbering, in
    // which position 2063 is a C and the substitution is impossible.
    let cat = catalogue("mycoplasma_pneumoniae.toml");
    let m = cat.marker("23S_rRNA").expect("23S_rRNA marker");
    assert_eq!(m.ref_cds.as_bytes()[2062], b'A', "position 2063 must be A");
    let mutant = mutate_base(&m.ref_cds, 2063, b'G');
    let t = type_marker(m, m.ref_cds.as_bytes(), &mutant);
    assert!(
        t.resistance.iter().any(|r| r.grade.is_resistant()),
        "expected macrolide resistance from 2063A>G, got {:?}",
        t.resistance
    );
}

#[test]
fn mycoplasma_catalogues_declare_no_lineage_barcode() {
    // No hierarchical SNP-barcode scheme exists for these organisms (typing is
    // mgpB/MG309, and MG309 is a repeat count, not a SNP). Asserting the
    // absence keeps a future contributor from inventing one.
    for name in ["mycoplasma_genitalium.toml", "mycoplasma_pneumoniae.toml"] {
        let cat = catalogue(name);
        assert!(
            cat.barcodes.is_empty(),
            "{name} must not declare lineage barcodes"
        );
    }
}

// ---------------------------------------------------------------------------
// AMRFinderPlus-derived catalogue: acquired genes AND point mutations
// ---------------------------------------------------------------------------

fn amrfinder_catalogue() -> Catalogue {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("catalogues/amrfinder/amrfinder_escherichia.toml");
    Catalogue::from_path(&p).unwrap_or_else(|e| panic!("load {}: {e}", p.display()))
}

#[test]
fn amrfinder_catalogue_carries_both_halves_of_resistance_detection() {
    // The point of this catalogue is that ONE alignment pass covers what
    // ResFinder and PointFinder do separately: acquired genes whose carriage
    // confers resistance, plus point mutations in chromosomal targets.
    let cat = amrfinder_catalogue();
    let presence = cat
        .markers
        .iter()
        .flat_map(|m| m.rules.iter())
        .filter(|r| r.event == Some(dragon::typing::catalogue::StructuralEvent::GenePresence))
        .count();
    let point = cat
        .markers
        .iter()
        .flat_map(|m| m.rules.iter())
        .filter(|r| r.hgvs_p.is_some() || r.hgvs_c.is_some())
        .count();
    assert!(
        presence > 500,
        "expected a large acquired-gene set, got {presence}"
    );
    assert!(point > 100, "expected a substantial mutation set, got {point}");
    // Every rule must name the drugs it confers resistance to — a resistance
    // call with no drug is not actionable.
    for m in &cat.markers {
        for r in &m.rules {
            assert!(
                !r.drugs.is_empty(),
                "{}: rule with no drugs",
                m.name
            );
        }
    }
}

#[test]
fn amrfinder_acquired_gene_presence_is_called() {
    // An acquired gene confers resistance by being carried. Typing its own
    // reference sequence against itself must therefore produce a resistance
    // call — this is the inverse of the gene-deletion path and was a new
    // structural event.
    use dragon::index::metadata::InputMode;
    use dragon::io::paf::PafRecord;
    use dragon::typing::catalogue::StructuralEvent;
    use dragon::typing::{report::build_report_with_mode, TypingWire};

    let cat = amrfinder_catalogue();
    let marker = cat
        .markers
        .iter()
        .find(|m| {
            m.rules
                .iter()
                .any(|r| r.event == Some(StructuralEvent::GenePresence))
        })
        .expect("an acquired-gene marker");

    let wire = TypingWire {
        marker: marker.name.clone(),
        aa: Vec::new(),
        res: Vec::new(),
        bc: Vec::new(),
        frameshift: false,
        sv: Vec::new(),
    };
    let qlen = marker.ref_cds.len();
    let rec = PafRecord {
        query_name: marker.name.clone(),
        query_len: qlen,
        query_start: 0,
        query_end: qlen,
        strand: '+',
        target_name: "g1".to_string(),
        target_len: qlen,
        target_start: 0,
        target_end: qlen,
        num_matches: qlen,
        alignment_len: qlen,
        mapq: 60,
        tags: vec![wire.to_tag()],
    };

    // Presence is evidence in EVERY input mode: a gene that aligned is carried
    // whether the run was a whole genome, an amplicon panel or a clinical
    // specimen. (Contrast gene DELETION, which only assembly input licenses.)
    for mode in [InputMode::Assembly, InputMode::Amplicon, InputMode::Clinical] {
        let report = build_report_with_mode(&[rec.clone()], &cat, mode);
        let g = &report.genomes[0];
        assert!(
            g.resistance
                .iter()
                .any(|r| r.change == format!("{}_present", marker.name)),
            "{mode:?}: carrying {} must be reported, got {:?}",
            marker.name,
            g.resistance
        );
    }
}
