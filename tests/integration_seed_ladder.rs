//! Regression tests for the intermediate exact-seed ladder in
//! `query::containment` (k=31 solid k-mers -> k=19 -> k=15 -> pigeonhole).
//!
//! The failure this guards against was measured on 127,016 S. aureus genomes:
//! at 15% divergence most missed 1 kb queries had no exact 31-mer left, so the
//! search fell straight through to 10-bp pigeonhole anchors and lost the true
//! locus. Each test here builds a query in which, by construction, NO exact
//! 31-mer survives but exact 19-mers do, and checks that the planted locus is
//! found, on either strand, at the right coordinates.
//!
//! Run with `cargo test --test integration_seed_ladder --release`.

use std::path::Path;

use dragon::index::build_index_with_options;
use dragon::query::{search, SearchConfig};

fn random_dna(n: usize, seed: u64) -> Vec<u8> {
    let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
    let bases = b"ACGT";
    (0..n)
        .map(|_| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            bases[(s >> 60) as usize & 3]
        })
        .collect()
}

fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect()
}

/// Substitute bases so that the longest exact run shared with `gene` is 24 bp:
/// in every 100-bp block, position 22 and then every 5th base from 27 to 97
/// are changed (16 substitutions per 100 bp = 16% divergence). Runs of 24
/// leave six exact 19-mers per block and not a single exact 31-mer.
fn diverge_16pct(gene: &[u8]) -> Vec<u8> {
    let mut q = gene.to_vec();
    for (i, b) in q.iter_mut().enumerate() {
        let r = i % 100;
        if r == 22 || (r >= 27 && (r - 27) % 5 == 0) {
            *b = match *b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
    }
    q
}

/// Longest run of positions at which `a` and `b` agree.
fn longest_shared_run(a: &[u8], b: &[u8]) -> usize {
    let (mut best, mut cur) = (0usize, 0usize);
    for (x, y) in a.iter().zip(b.iter()) {
        if x == y {
            cur += 1;
            best = best.max(cur);
        } else {
            cur = 0;
        }
    }
    best
}

fn write_fasta(path: &Path, name: &str, seq: &[u8]) {
    let mut out: Vec<u8> = Vec::new();
    out.extend_from_slice(b">");
    out.extend_from_slice(name.as_bytes());
    out.push(b'\n');
    for chunk in seq.chunks(80) {
        out.extend_from_slice(chunk);
        out.push(b'\n');
    }
    std::fs::write(path, &out).unwrap();
}

/// Index one genome that carries `gene` at `pos`, search `query`, return hits.
fn search_planted(gene: &[u8], pos: usize, query: &[u8]) -> Vec<dragon::query::QueryResult> {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let mut genome = random_dna(20_000, 0xD3A60001);
    genome[pos..pos + gene.len()].copy_from_slice(gene);
    write_fasta(&g_dir.join("g.fa"), "g", &genome);
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");
    let q_path = tmp.path().join("query.fa");
    write_fasta(&q_path, "q", query);

    let config = SearchConfig {
        index_dir: idx_dir.into(),
        min_seed_len: 15,
        max_seed_freq: 10_000,
        min_chain_score: 0.0,
        max_target_seqs: 10,
        threads: 1,
        max_ram_gb: 4.0,
        min_identity: 0.70,
        min_query_coverage: 0.50,
        min_score_ratio: 0.0,
        no_ml: true,
        ml_weights_path: None,
        dump_seeds_path: None,
        ground_truth_genome: None,
        batch_queries: true,
        parallel_shards: false,
        cross_species: false,
        align_once: false,
        // Any field added to `SearchConfig` since keeps its default.
        ..SearchConfig::default()
    };
    search(&q_path, &config).expect("search")
}

/// Assert that exactly the planted locus is reported for the diverged query.
fn assert_locus_found(results: &[dragon::query::QueryResult], pos: usize, gene_len: usize, reverse: bool) {
    assert_eq!(results.len(), 1, "one query in, one QueryResult out");
    let hits = &results[0].alignments;
    assert!(
        !hits.is_empty(),
        "a 16%-diverged query with no exact 31-mer must still be found (seed ladder)"
    );
    let best = &hits[0];
    let identity = best.num_matches as f64 / best.alignment_len.max(1) as f64;
    assert!(
        (0.78..=0.90).contains(&identity),
        "identity should reflect the 16% planted divergence, got {identity:.3}"
    );
    // The alignment must sit on the planted locus (a few bp of end slack is
    // fine: the outermost bases can be soft-trimmed around a substitution).
    let (ts, te) = (best.target_start as i64, best.target_end as i64);
    assert!(
        (ts - pos as i64).abs() <= 30 && (te - (pos + gene_len) as i64).abs() <= 30,
        "hit at {ts}..{te}, planted at {pos}..{}",
        pos + gene_len
    );
    assert_eq!(
        best.strand == '-',
        reverse,
        "strand should be {}",
        if reverse { '-' } else { '+' }
    );
}

#[test]
fn diverged_query_without_any_exact_31mer_is_found_forward() {
    let gene = random_dna(1000, 0xBEEF_0001);
    let query = diverge_16pct(&gene);
    let run = longest_shared_run(&gene, &query);
    assert!(run < 31 && run >= 19, "test premise: longest exact run is {run}");
    let pos = 7_000;
    let results = search_planted(&gene, pos, &query);
    assert_locus_found(&results, pos, gene.len(), false);
}

#[test]
fn diverged_query_without_any_exact_31mer_is_found_reverse() {
    let gene = random_dna(1000, 0xBEEF_0002);
    let diverged = diverge_16pct(&gene);
    let run = longest_shared_run(&gene, &diverged);
    assert!(run < 31 && run >= 19, "test premise: longest exact run is {run}");
    let query = reverse_complement(&diverged);
    let pos = 11_500;
    let results = search_planted(&gene, pos, &query);
    assert_locus_found(&results, pos, gene.len(), true);
}

/// The ladder must not invent hits: a query unrelated to the index has plenty
/// of chance 15-mer matches in a large text, but none of them aligns.
#[test]
fn unrelated_query_reports_nothing() {
    let gene = random_dna(1000, 0xBEEF_0003);
    let unrelated = random_dna(1000, 0x5EED_9999);
    let results = search_planted(&gene, 3_000, &unrelated);
    assert_eq!(results.len(), 1);
    assert!(
        results[0].alignments.is_empty(),
        "random query must not produce an alignment passing 70% identity / 50% coverage, got {}",
        results[0].alignments.len()
    );
}
