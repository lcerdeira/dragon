//! The same search must report the same hits every time.
//!
//! A conserved gene is identical in thousands of genomes, so far more genomes
//! tie than `--max-target-seqs` can report. Which of them were reported used to
//! depend on HashMap iteration order (candidate selection) and on which shard
//! finished first (merge), so two runs of one command on 127,016 S. aureus
//! genomes shared only 61 of their 1,000 (query, genome) rows.
//!
//! Here one gene is planted in 30 otherwise unrelated genomes and searched
//! repeatedly with room for 5 targets.
//!
//! Run with `cargo test --test integration_deterministic_ties --release`.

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

#[test]
fn tied_hits_are_reported_identically_on_every_run() {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();

    let gene = random_dna(600, 0x7135_0001);
    for i in 0..30u64 {
        let mut genome = random_dna(6_000, 0xABC0_0000 + i);
        let pos = 1_000 + (i as usize) * 100;
        genome[pos..pos + gene.len()].copy_from_slice(&gene);
        let mut fa = format!(">g{i:02}\n").into_bytes();
        for chunk in genome.chunks(80) {
            fa.extend_from_slice(chunk);
            fa.push(b'\n');
        }
        std::fs::write(g_dir.join(format!("g{i:02}.fa")), &fa).unwrap();
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");

    let q_path = tmp.path().join("query.fa");
    let mut q = b">gene\n".to_vec();
    q.extend_from_slice(&gene);
    q.push(b'\n');
    std::fs::write(&q_path, &q).unwrap();

    let config = SearchConfig {
        index_dir: idx_dir.into(),
        min_seed_len: 15,
        max_seed_freq: 10_000,
        min_chain_score: 0.0,
        max_target_seqs: 5,
        threads: 2,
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

    let run = || -> Vec<(String, usize, usize)> {
        let results = search(&q_path, &config).expect("search");
        assert_eq!(results.len(), 1);
        results[0]
            .alignments
            .iter()
            .map(|a| (a.target_name.clone(), a.target_start, a.num_matches))
            .collect()
    };

    let first = run();
    assert_eq!(first.len(), 5, "five of the thirty tied genomes are reported: {first:?}");
    assert!(first.iter().all(|h| h.2 == gene.len()), "every reported hit is exact: {first:?}");
    for attempt in 1..8 {
        assert_eq!(run(), first, "run {attempt} reported different hits for the same search");
    }
}
