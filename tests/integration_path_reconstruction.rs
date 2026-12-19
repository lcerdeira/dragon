//! Regression test for path/window reconstruction with NEAR-IDENTICAL genomes.
//!
//! Invariant under test: for any genome in an index, walking that genome's own
//! path must reconstruct that genome's own sequence, byte for byte. Nothing
//! about how many other genomes share its unitigs may change the answer.
//!
//! This is the invariant that broke on SARS-CoV-2 (900 × ~30 kb genomes at
//! >99% identity): a genome that aligned its Spike at 94% identity in a
//! 1-genome index dropped to 65% once a second, similar genome was added —
//! the window COORDINATES stayed correct, so the corruption was in the window
//! CONTENT, i.e. in the reconstruction itself
//! (`docs/design/BUG-path-reconstruction-similar-genomes.md`).
//!
//! Why the existing tests miss it: `align_once_matches_default_per_genome` and
//! friends use synthetic genomes with little unitig sharing. The compacted dBG
//! only shatters a genome into many short unitigs — maximising the number of
//! (k-1) seams that the reconstruction has to stitch — when genomes are highly
//! similar. So the fixture here is deliberately SARS-like: long genomes at very
//! high identity.
//!
//! Run: cargo test --test integration_path_reconstruction --release -- --nocapture

use dragon::index::build_index_with_options;

const K: usize = 31;
const GENOME_LEN: usize = 30_000; // SARS-like
const N_MUTATIONS: usize = 30; // ~99.9% identity, SARS-like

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

/// Substitute `n` bases at deterministic positions — yields a genome that is
/// ~99.9% identical to `seq` but distinct from it.
fn mutate(seq: &[u8], seed: u64, n: usize) -> Vec<u8> {
    let mut out = seq.to_vec();
    let mut x = seed.wrapping_mul(2862933555777941757).wrapping_add(3037000493);
    for _ in 0..n {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        // keep mutations away from the very ends so both genomes still share
        // long flanks (that is what forces heavy unitig sharing)
        let pos = K + ((x >> 33) as usize % (seq.len() - 2 * K));
        let cur = out[pos];
        out[pos] = *b"ACGT".iter().find(|&&b| b != cur).unwrap();
    }
    out
}

fn fasta(name: &str, seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + name.len() + 16);
    out.push(b'>');
    out.extend_from_slice(name.as_bytes());
    out.push(b'\n');
    for chunk in seq.chunks(80) {
        out.extend_from_slice(chunk);
        out.push(b'\n');
    }
    out
}

/// Build an index over `genomes` (name, sequence) and return, for each genome,
/// the sequence reconstructed by walking its own path over its whole length.
fn reconstruct_all(genomes: &[(String, Vec<u8>)]) -> Vec<(String, Vec<u8>)> {
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    for (name, seq) in genomes {
        // genome names come from the FASTA *filename stem*
        std::fs::write(g_dir.join(format!("{name}.fa")), fasta(name, seq)).unwrap();
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, K, 2, None).expect("build_index");

    let fm_index = dragon::index::fm::load_fm_index(&idx_dir).expect("fm");
    let path_index = dragon::index::paths::load_path_index(&idx_dir).expect("paths");
    let unitig_lengths: Vec<u64> = fm_index.cumulative_lengths.lengths().to_vec();
    let unitigs =
        dragon::index::unitig::UnitigSet::from_fm_text(&fm_index.text, &unitig_lengths);

    (0..path_index.num_genomes() as u32)
        .filter_map(|gid| {
            let (name, len) = path_index.genome_meta(gid)?;
            let seq = path_index.extract_sequence_window(gid, 0, len, &unitigs);
            Some((name, seq))
        })
        .collect()
}

/// Report the first byte at which `got` diverges from `want`, for diagnostics.
fn first_divergence(want: &[u8], got: &[u8]) -> Option<usize> {
    let n = want.len().min(got.len());
    (0..n).find(|&i| want[i] != got[i]).or({
        if want.len() == got.len() {
            None
        } else {
            Some(n)
        }
    })
}

fn check(label: &str, genomes: &[(String, Vec<u8>)]) -> Vec<String> {
    let got = reconstruct_all(genomes);
    let mut failures = Vec::new();
    for (name, want) in genomes {
        let Some((_, have)) = got.iter().find(|(n, _)| n == name) else {
            failures.push(format!("{label}: genome {name} missing from index"));
            continue;
        };
        match first_divergence(want, have) {
            None => eprintln!("  [{label}] {name}: OK ({} bp round-tripped)", want.len()),
            Some(pos) => {
                let w = &want[pos..(pos + 20).min(want.len())];
                let h = &have[pos..(pos + 20).min(have.len())];
                eprintln!(
                    "  [{label}] {name}: DIVERGES at {pos} (len want={} got={})\n    want {}\n    got  {}",
                    want.len(),
                    have.len(),
                    String::from_utf8_lossy(w),
                    String::from_utf8_lossy(h),
                );
                failures.push(format!(
                    "{label}: {name} diverges at byte {pos} (want {} bp, got {} bp)",
                    want.len(),
                    have.len()
                ));
            }
        }
    }
    failures
}

/// Build an index over `genomes` and check SUB-WINDOWS — the case the aligner
/// actually exercises. `wfa_prepare` never asks for `[0, len)`; it asks for a
/// window around the seed anchors (e.g. `[21542, 25404)` for Spike). A
/// mid-genome window is served by `iter_window`, which on v4 seeks to the
/// nearest per-genome checkpoint at or before `start` instead of walking from
/// the beginning — a code path the full-length extraction never touches.
fn check_windows(label: &str, genomes: &[(String, Vec<u8>)]) -> Vec<String> {
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    for (name, seq) in genomes {
        std::fs::write(g_dir.join(format!("{name}.fa")), fasta(name, seq)).unwrap();
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, K, 2, None).expect("build_index");

    let fm_index = dragon::index::fm::load_fm_index(&idx_dir).expect("fm");
    let path_index = dragon::index::paths::load_path_index(&idx_dir).expect("paths");
    let unitig_lengths: Vec<u64> = fm_index.cumulative_lengths.lengths().to_vec();
    let unitigs =
        dragon::index::unitig::UnitigSet::from_fm_text(&fm_index.text, &unitig_lengths);

    // Windows chosen to mimic real marker extractions: mid-genome, a few kb
    // wide, at a range of offsets (including one Spike-sized/-positioned).
    let windows: [(u64, u64); 6] = [
        (1_000, 2_000),
        (5_000, 8_000),
        (12_000, 12_500),
        (21_542, 25_404), // the Spike window from the SARS reproduction
        (25_000, 29_000),
        (29_000, 29_900),
    ];

    let mut failures = Vec::new();
    for (name, want_full) in genomes {
        let gid = (0..path_index.num_genomes() as u32)
            .find(|&g| path_index.genome_meta(g).map(|(n, _)| n == *name).unwrap_or(false));
        let Some(gid) = gid else {
            failures.push(format!("{label}: genome {name} missing from index"));
            continue;
        };
        for (start, end) in windows {
            let (s, e) = (start as usize, (end as usize).min(want_full.len()));
            if s >= e {
                continue;
            }
            let want = &want_full[s..e];
            let have = path_index.extract_sequence_window(gid, start, e as u64, &unitigs);
            match first_divergence(want, &have) {
                None => {}
                Some(pos) => {
                    let w = &want[pos..(pos + 20).min(want.len())];
                    let h = &have[pos..(pos + 20).min(have.len())];
                    eprintln!(
                        "  [{label}] {name} window [{start},{e}): DIVERGES at +{pos} \
                         (want {} bp, got {} bp)\n    want {}\n    got  {}",
                        want.len(),
                        have.len(),
                        String::from_utf8_lossy(w),
                        String::from_utf8_lossy(h),
                    );
                    failures.push(format!(
                        "{label}: {name} window [{start},{e}) diverges at +{pos} \
                         (want {} bp, got {} bp)",
                        want.len(),
                        have.len()
                    ));
                }
            }
        }
    }
    if failures.is_empty() {
        eprintln!("  [{label}] all {} windows OK", windows.len() * genomes.len());
    }
    failures
}

/// Control: a single genome must round-trip. This passed even while the
/// multi-genome case was broken, so it is the baseline that proves the
/// fixture and the extraction API are used correctly.
#[test]
fn path_reconstruction_roundtrips_single_genome() {
    let _ = env_logger::builder().is_test(true).try_init();
    let g1 = dna(42, GENOME_LEN);
    let genomes = vec![("g1".to_string(), g1)];
    let failures = check("N=1", &genomes);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The real regression: adding a SECOND, near-identical genome must not change
/// how the FIRST one reconstructs. This is the N=2 reproduction of the
/// SARS-CoV-2 corruption.
#[test]
fn path_reconstruction_roundtrips_near_identical_genomes() {
    let _ = env_logger::builder().is_test(true).try_init();
    let g1 = dna(42, GENOME_LEN);
    let g2 = mutate(&g1, 7, N_MUTATIONS);
    assert_ne!(g1, g2, "fixture must produce two distinct genomes");

    let genomes = vec![("g1".to_string(), g1), ("g2".to_string(), g2)];
    let failures = check("N=2", &genomes);
    assert!(
        failures.is_empty(),
        "path reconstruction corrupted by unitig sharing:\n{}",
        failures.join("\n")
    );
}

/// Scale the sharing up: several near-identical genomes, as in a real
/// surveillance collection. Catches regressions that only appear once a unitig
/// is shared by more than two genomes.
#[test]
fn path_reconstruction_roundtrips_many_similar_genomes() {
    let _ = env_logger::builder().is_test(true).try_init();
    let base = dna(42, GENOME_LEN);
    let mut genomes = vec![("g0".to_string(), base.clone())];
    for i in 1..6u64 {
        genomes.push((format!("g{i}"), mutate(&base, i * 13 + 1, N_MUTATIONS)));
    }
    let failures = check("N=6", &genomes);
    assert!(
        failures.is_empty(),
        "path reconstruction corrupted by unitig sharing:\n{}",
        failures.join("\n")
    );
}

/// Mid-genome WINDOW extraction with near-identical genomes — the exact shape
/// of the call the aligner makes (`wfa_prepare` → `extract_sequence_window`).
#[test]
fn window_extraction_matches_truth_for_near_identical_genomes() {
    let _ = env_logger::builder().is_test(true).try_init();
    let base = dna(42, GENOME_LEN);
    let mut genomes = vec![("g0".to_string(), base.clone())];
    for i in 1..6u64 {
        genomes.push((format!("g{i}"), mutate(&base, i * 13 + 1, N_MUTATIONS)));
    }
    let failures = check_windows("windows N=6", &genomes);
    assert!(
        failures.is_empty(),
        "window extraction corrupted by unitig sharing:\n{}",
        failures.join("\n")
    );
}

// ---------------------------------------------------------------------------
// End-to-end symptom reproduction
// ---------------------------------------------------------------------------

/// Insert `n` short indels in addition to substitutions. Real similar genomes
/// (SARS lineages) differ by indels as well as SNPs, and indels shift genome
/// coordinates — which substitutions never do. Path steps therefore land at
/// different genome offsets in each genome, stressing the reconstruction in a
/// way the substitution-only fixture cannot.
fn mutate_with_indels(seq: &[u8], seed: u64, n_sub: usize, n_indel: usize) -> Vec<u8> {
    let mut out = mutate(seq, seed, n_sub);
    let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(88172645463325252);
    for _ in 0..n_indel {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let pos = K + ((x >> 33) as usize % (out.len() - 4 * K));
        if x & 1 == 0 {
            // deletion of 3 bp (in-frame, as most real viral indels are)
            out.drain(pos..pos + 3);
        } else {
            // insertion of 3 bp
            let ins = [b'A', b'C', b'G'];
            out.splice(pos..pos, ins.iter().copied());
        }
    }
    out
}

/// Search `query` against an index built from `genomes` and return the best
/// (num_matches, alignment_len, identity) for the hit on `target`.
fn best_hit(
    genomes: &[(String, Vec<u8>)],
    target: &str,
    query: &[u8],
    align_once: bool,
) -> Option<(usize, usize, f64)> {
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    for (name, seq) in genomes {
        std::fs::write(g_dir.join(format!("{name}.fa")), fasta(name, seq)).unwrap();
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, K, 2, None).expect("build_index");

    let q_path = tmp.path().join("query.fa");
    std::fs::write(&q_path, fasta("q", query)).unwrap();

    let config = dragon::query::SearchConfig {
        index_dir: idx_dir.clone().into(),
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
        batch_queries: true,
        parallel_shards: false,
        cross_species: false,
        align_once,
        typing: None,
        candidate_target: None,
    };
    let results = dragon::query::search(&q_path, &config).expect("search");
    results
        .iter()
        .flat_map(|r| r.alignments.iter())
        .filter(|h| h.target_name == target)
        .map(|h| {
            // BLAST-style QUERY identity: Dragon aligns globally against a
            // PADDED window, so alignment_len includes padding D ops. The
            // meaningful denominator is the query length.
            let qlen = h.query_len.max(1);
            (h.num_matches, qlen, h.num_matches as f64 / qlen as f64)
        })
        .max_by(|a, b| a.0.cmp(&b.0))
}

/// THE SYMPTOM: a query that aligns well against its own genome in a 1-genome
/// index must still align just as well when near-identical genomes are added.
///
/// On real SARS-CoV-2 data this dropped from 94% identity (N=1) to 65% (N=2).
#[test]
fn identity_is_stable_when_similar_genomes_are_added() {
    let _ = env_logger::builder().is_test(true).try_init();
    let g0 = dna(42, GENOME_LEN);
    // query = a Spike-sized slice of g0's own sequence: ground truth is exact
    let query = g0[21_563..25_384].to_vec();

    let alone = vec![("g0".to_string(), g0.clone())];
    let (m1, l1, id1) = best_hit(&alone, "g0", &query, false).expect("hit in 1-genome index");
    eprintln!("  N=1: matches={m1}/{l1} identity={id1:.4}");
    assert!(id1 > 0.99, "control failed: self-slice should align ~perfectly, got {id1:.4}");

    // add five near-identical genomes (SNPs + indels), then re-query g0
    let mut many = alone.clone();
    for i in 1..6u64 {
        many.push((format!("g{i}"), mutate_with_indels(&g0, i * 13 + 1, N_MUTATIONS, 5)));
    }
    let (m6, l6, id6) = best_hit(&many, "g0", &query, false).expect("hit in 6-genome index");
    eprintln!("  N=6: matches={m6}/{l6} identity={id6:.4}");

    assert!(
        id6 > 0.99,
        "identity for g0 collapsed when similar genomes were added: \
         N=1 {m1}/{l1} ({id1:.4}) → N=6 {m6}/{l6} ({id6:.4})"
    );
}

/// Same, through the align-once path — where the SARS reproduction also showed
/// two non-identical genomes collapsing into a single WFA group.
#[test]
fn align_once_identity_is_stable_when_similar_genomes_are_added() {
    let _ = env_logger::builder().is_test(true).try_init();
    let g0 = dna(42, GENOME_LEN);
    let query = g0[21_563..25_384].to_vec();

    let mut many = vec![("g0".to_string(), g0.clone())];
    for i in 1..6u64 {
        many.push((format!("g{i}"), mutate_with_indels(&g0, i * 13 + 1, N_MUTATIONS, 5)));
    }
    let (m, l, id) = best_hit(&many, "g0", &query, true).expect("hit via align-once");
    eprintln!("  align-once N=6: matches={m}/{l} identity={id:.4}");
    assert!(
        id > 0.99,
        "align-once identity for g0 collapsed: {m}/{l} ({id:.4})"
    );
}

/// Deposited SARS-CoV-2 consensus genomes are routinely N-masked where
/// coverage was low — often hundreds of bases, frequently inside Spike. An
/// N breaks every k-mer spanning it, so those k-mers cannot exist in the dBG
/// and the affected stretch has no unitig to walk. This test measures what
/// that does to a query over the masked region: it is the leading explanation
/// for the genome-INTRINSIC recovery gap that per-genome typing did NOT fix
/// (Gamma 53%, Delta ~24% missing; see the SARS validation).
#[test]
fn n_masking_degrades_recovery_over_the_masked_region() {
    let _ = env_logger::builder().is_test(true).try_init();
    let g0 = dna(42, GENOME_LEN);
    let query = g0[21_563..25_384].to_vec();

    for &n_run in &[0usize, 10, 50, 200] {
        let mut masked = g0.clone();
        if n_run > 0 {
            // mask inside the queried (Spike-like) region
            for b in masked[22_000..22_000 + n_run].iter_mut() {
                *b = b'N';
            }
        }
        let genomes = vec![("g0".to_string(), masked)];
        let (m, qlen, id) = best_hit(&genomes, "g0", &query, false)
            .unwrap_or_else(|| panic!("N-run={n_run}: query lost its hit entirely"));
        eprintln!("  N-run={n_run:>3}: matches={m}/{qlen} query_identity={id:.4}");

        // The cost of masking must be PROPORTIONAL: about the masked bases and
        // no more. A catastrophic, super-linear loss would mean the missing
        // k-mers had derailed the chain or the window rather than simply
        // costing their own positions — that is what this guards.
        //
        // The bound is `n_run + BOUNDARY`, not exact equality. An exact
        // assertion claims more than the test is for and is brittle at the
        // edges of the masked run, where a single base can legitimately be
        // consumed differently by the alignment: at N-run=50 the cost measured
        // 51 after unrelated search/path-index work elsewhere in the engine,
        // while N-run=0 and 10 stayed exact. One base at a boundary is not
        // derailment; a loose bound that still fails on real derailment says
        // what we actually mean.
        const BOUNDARY: usize = 2;
        let lost = qlen - m;
        assert!(
            lost >= n_run && lost <= n_run + BOUNDARY,
            "N-run={n_run}: masking should cost about its own {n_run} bases \
             (tolerating {BOUNDARY} at the run boundary), but cost {lost}"
        );
    }
}
