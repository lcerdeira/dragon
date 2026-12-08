//! Regression test: batch mode must not silently lose short queries.
//!
//! The batch `KmerCache` is built at one k (`metadata.kmer_size`), but
//! `adaptive_k` picks k per query from its length — a short query gets a
//! smaller k. Passing such a query the cache made it look up k-mers the cache
//! never stored, so it found no seeds and returned ZERO hits, with no error.
//!
//! This silently erased short queries from every batched search. It was found
//! via the typing module (a 120 bp lineage-barcode marker matched 974 genomes
//! when searched alone and 0 when batched), but it affects `dragon search` for
//! any panel containing short queries.

use std::path::Path;

use dragon::index::build_index_with_options;
use dragon::query::{search, SearchConfig};

fn config(idx: &Path, batch: bool) -> SearchConfig {
    SearchConfig {
        index_dir: idx.into(),
        min_seed_len: 15,
        max_seed_freq: 10_000,
        min_chain_score: 0.0,
        max_target_seqs: 100,
        threads: 1,
        max_ram_gb: 4.0,
        min_identity: 0.0,
        min_query_coverage: 0.0,
        min_score_ratio: 0.0,
        no_ml: true,
        ml_weights_path: None,
        dump_seeds_path: None,
        ground_truth_genome: None,
        batch_queries: batch,
        parallel_shards: false,
        cross_species: false,
        align_once: false,
        // Any field added to SearchConfig since keeps its default.
        ..SearchConfig::default()
    }
}

/// Deterministic pseudo-random DNA (no external rng, stable across runs).
fn dna(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
    (0..len)
        .map(|_| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[((x >> 33) % 4) as usize]
        })
        .collect()
}

#[test]
fn batch_mode_finds_short_queries() {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");

    // A genome containing a long region and a short region we will query for.
    let genome = dna(42, 20_000);
    let long_q = genome[2_000..5_000].to_vec(); // 3 kb — adaptive k == 31
    let short_q = genome[9_000..9_120].to_vec(); // 120 bp — adaptive k < 31

    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let mut fa = b">g1\n".to_vec();
    for chunk in genome.chunks(70) {
        fa.extend_from_slice(chunk);
        fa.push(b'\n');
    }
    std::fs::write(g_dir.join("g1.fa"), &fa).unwrap();
    let idx = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx, 31, 2, None).expect("build_index");

    // Query set mixing a long and a short query — the batch case.
    let q = tmp.path().join("q.fa");
    let mut qb = b">long\n".to_vec();
    qb.extend_from_slice(&long_q);
    qb.extend_from_slice(b"\n>short\n");
    qb.extend_from_slice(&short_q);
    qb.push(b'\n');
    std::fs::write(&q, &qb).unwrap();

    let batched = search(&q, &config(&idx, true)).expect("batched search");
    let unbatched = search(&q, &config(&idx, false)).expect("unbatched search");

    let hits = |rs: &[dragon::query::QueryResult], name: &str| -> usize {
        rs.iter()
            .find(|r| r.query_name == name)
            .map(|r| r.alignments.len())
            .unwrap_or(0)
    };

    // The short query must be found unbatched (sanity) …
    assert!(
        hits(&unbatched, "short") > 0,
        "short query must match its own genome when unbatched"
    );
    // … and batching must not lose it.
    assert!(
        hits(&batched, "short") > 0,
        "REGRESSION: batch mode returned no hits for the short query \
         (unbatched found {})",
        hits(&unbatched, "short")
    );
    // The long query must be unaffected either way.
    assert!(hits(&batched, "long") > 0, "long query lost in batch mode");
    assert!(hits(&unbatched, "long") > 0, "long query lost unbatched");
}
