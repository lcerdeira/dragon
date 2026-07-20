//! Full-pipeline test for `dragon type`: build a real index containing a gene
//! that carries a QRDR-style S->F mutation, run the align-once typing search
//! through the actual aligner, and confirm the resistance call is captured in
//! the `tp:Z:` PAF tag and aggregated into the report.
//!
//! This exercises the in-aligner capture path (`direct_align_once` → typing)
//! that the unit tests can't reach, and is the template the real Typhi / TB
//! validation reuses with real reference sequences.

use std::path::Path;

use dragon::index::build_index_with_options;
use dragon::query::{search, SearchConfig};
use dragon::typing::report::build_report;
use dragon::typing::{catalogue::Catalogue, TypingContext, TypingWire};

/// Build a synthetic gene of `n_codons` codons: ATG start, filler `GCA` (Ala),
/// with codon `mut_codon` (1-based) set to `codon`.
fn make_gene(n_codons: usize, mut_codon: usize, codon: &[u8]) -> Vec<u8> {
    let mut g = Vec::new();
    for i in 1..=n_codons {
        if i == 1 {
            g.extend_from_slice(b"ATG");
        } else if i == mut_codon {
            g.extend_from_slice(codon);
        } else {
            g.extend_from_slice(b"GCA");
        }
    }
    g
}

fn flank(seed: u8, len: usize) -> Vec<u8> {
    // A varied (non-homopolymer) flank so the de Bruijn graph is well-formed.
    let pat = [b'A', b'C', b'G', b'T', seed, b'T', b'G', b'C'];
    (0..len).map(|i| pat[i % pat.len()]).collect()
}

#[test]
fn type_pipeline_captures_qrdr_resistance() {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");

    // Wild-type gyrA CDS (codon 20 = TCT / Ser) and the mutant carried by the
    // genome (codon 20 = TTT / Phe) — a clean Ser20Phe QRDR-style change.
    let wt_gene = make_gene(40, 20, b"TCT");
    let mut_gene = make_gene(40, 20, b"TTT");

    // Genome = flank + mutant gene + flank.
    let mut genome = flank(b'A', 120);
    genome.extend_from_slice(&mut_gene);
    genome.extend_from_slice(&flank(b'G', 120));

    let mut genome_fa = Vec::new();
    genome_fa.extend_from_slice(b">genome1\n");
    for chunk in genome.chunks(70) {
        genome_fa.extend_from_slice(chunk);
        genome_fa.push(b'\n');
    }

    // Build the index.
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    std::fs::write(g_dir.join("g.fa"), &genome_fa).unwrap();
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");

    // Catalogue: gyrA marker (WT ref_cds) with an S20F rule.
    let cat_toml = format!(
        r#"
schema_version = 0
organism = "Test"

[[marker]]
name = "gyrA"
kind = "cds"
ref_cds = "{}"

[[marker.rule]]
hgvs_p = "S20F"
drugs = ["ciprofloxacin"]
grade = "assoc_r"
source = "test"
"#,
        String::from_utf8(wt_gene.clone()).unwrap()
    );
    let catalogue = Catalogue::from_toml_str(&cat_toml).expect("catalogue");
    let ctx = TypingContext::new(catalogue.clone());

    // Query set = marker reference alleles.
    let q_path = tmp.path().join("query.fa");
    std::fs::write(&q_path, ctx.query_fasta()).unwrap();

    let config = SearchConfig {
        index_dir: idx_dir.as_path().into(),
        min_seed_len: 15,
        max_seed_freq: 10_000,
        min_chain_score: 0.0,
        max_target_seqs: 100,
        threads: 1,
        max_ram_gb: 4.0,
        min_identity: 0.5,
        min_query_coverage: 0.5,
        min_score_ratio: 0.0,
        no_ml: true,
        ml_weights_path: None,
        dump_seeds_path: None,
        ground_truth_genome: None,
        batch_queries: true,
        parallel_shards: false,
        cross_species: false,
        align_once: true,
        typing: Some(ctx.clone()),
        candidate_target: None,
    };

    let results = search(&q_path, &config).expect("search");

    // The gyrA query hit genome1 and carries a typing tag.
    let mut records = Vec::new();
    for r in &results {
        for a in &r.alignments {
            let mut rec = a.clone();
            rec.query_name = r.query_name.clone();
            records.push(rec);
        }
    }
    assert!(!records.is_empty(), "typing search returned no alignments");

    let wire = records
        .iter()
        .find_map(|r| r.tags.iter().find_map(|t| TypingWire::from_tag(t)))
        .expect("a tp:Z: typing tag is present on the alignment");
    assert_eq!(wire.marker, "gyrA");
    assert!(
        wire.aa.contains(&"S20F".to_string()),
        "expected S20F, got {:?}",
        wire.aa
    );
    assert!(wire.res.iter().any(|r| r.resistant && r.change == "S20F"));

    // Report aggregation. Exactly one genome was indexed; assert on it.
    let report = build_report(&records, &catalogue);
    assert_eq!(report.allele_counts.get("gyrA:S20F"), Some(&1));
    assert_eq!(report.genomes.len(), 1);
    let g1 = &report.genomes[0];
    assert!(
        g1.resistance.iter().any(|r| r.change == "S20F" && r.resistant),
        "the genome should be ciprofloxacin-resistant via gyrA S20F: {:?}",
        g1.resistance
    );
    // TSV output renders without error.
    let mut tsv = Vec::new();
    dragon::typing::report::write_tsv(&mut tsv, &report).unwrap();
    let tsv = String::from_utf8(tsv).unwrap();
    assert!(tsv.contains("S20F"), "TSV should mention the call:\n{tsv}");
    assert!(tsv.contains("ciprofloxacin"));
}

// Keep a reference to Path so the import is used even if the test body changes.
#[allow(dead_code)]
fn _p(_: &Path) {}
