//! An exact match must be reported as an exact match.
//!
//! Dragon aligns globally against a reference window padded by 20 bp on each
//! side. Those flanks used to leak into the report: every hit carried 40 extra
//! alignment columns and a subject end 40 bp too far, and when the last query
//! base(s) happened to match the end of the flank — about three hits in ten —
//! the flank gap was placed *inside* the alignment, so an exact 1 kb match came
//! out as 98.04% identity with a 20 bp gap. Measured on 127,016 S. aureus
//! genomes at 0% divergence: 868 of 3,000 reported hits.
//!
//! Here: 40 genes planted in one genome, each searched back unmodified, on
//! both strands. Every one must come back as `<len>=` at its exact coordinates.
//!
//! Run with `cargo test --test integration_pad_gaps --release`.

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

fn config_for(idx_dir: std::path::PathBuf) -> SearchConfig {
    SearchConfig {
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
    }
}

const N_GENES: usize = 40;
const GENE_LEN: usize = 400;
const SPACING: usize = 2_000;

#[test]
fn exact_matches_are_reported_exactly() {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();

    // The genome is one random sequence; "genes" are simply windows of it, so
    // the bases flanking each gene are random (the realistic case).
    let genome = random_dna(N_GENES * SPACING + 1_000, 0xD3A6_0A0A);
    let mut fa = b">g\n".to_vec();
    for chunk in genome.chunks(80) {
        fa.extend_from_slice(chunk);
        fa.push(b'\n');
    }
    std::fs::write(g_dir.join("g.fa"), &fa).unwrap();
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");

    // Even-numbered genes are queried as they are, odd ones reverse-complemented.
    let mut q = Vec::new();
    for i in 0..N_GENES {
        let pos = 500 + i * SPACING;
        let gene = &genome[pos..pos + GENE_LEN];
        let seq = if i % 2 == 0 { gene.to_vec() } else { reverse_complement(gene) };
        q.extend_from_slice(format!(">gene{i}\n").as_bytes());
        q.extend_from_slice(&seq);
        q.push(b'\n');
    }
    let q_path = tmp.path().join("queries.fa");
    std::fs::write(&q_path, &q).unwrap();

    let config = config_for(idx_dir);
    let results = search(&q_path, &config).expect("search");
    assert_eq!(results.len(), N_GENES);

    let mut wrong: Vec<String> = Vec::new();
    for r in &results {
        let i: usize = r.query_name.trim_start_matches("gene").parse().unwrap();
        let pos = 500 + i * SPACING;
        let Some(a) = r.alignments.first() else {
            wrong.push(format!("{}: no hit", r.query_name));
            continue;
        };
        let cigar = a
            .tags
            .iter()
            .find_map(|t| t.strip_prefix("cg:Z:"))
            .unwrap_or("")
            .to_string();
        let ok = a.num_matches == GENE_LEN
            && a.alignment_len == GENE_LEN
            && a.target_start == pos
            && a.target_end == pos + GENE_LEN
            && a.query_start == 0
            && a.query_end == GENE_LEN
            && cigar == format!("{GENE_LEN}=")
            && (a.strand == '-') == (i % 2 == 1);
        if !ok {
            wrong.push(format!(
                "{}: strand {} target {}..{} (planted {}..{}) matches {} alen {} cigar {}",
                r.query_name,
                a.strand,
                a.target_start,
                a.target_end,
                pos,
                pos + GENE_LEN,
                a.num_matches,
                a.alignment_len,
                cigar
            ));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {N_GENES} exact matches were not reported exactly:\n  {}",
        wrong.len(),
        wrong.join("\n  ")
    );
}

/// Divergent short reads: the flank must not come back as a deletion either.
///
/// For an exact match the flank gap inside the alignment is a tie. For a
/// divergent read it is worse: when the read's last bases differ from the
/// reference, a global aligner *gains* score by matching them to the far end
/// of the flank instead, and reports a ~20 bp deletion. On 127,016 S. aureus
/// genomes, 150 bp reads at 5% divergence came back at ~84% identity one time
/// in six (alignment length ~170 for a 150 bp read).
///
/// Here: 120 reads of 150 bp, each with 5% substitutions and no indel, on
/// both strands. None may be reported with a deletion, and each must be
/// placed on exactly the 150 bp it came from.
#[test]
fn divergent_short_reads_are_reported_without_flank_deletions() {
    let _ = env_logger::builder().is_test(true).try_init();
    const N_READS: usize = 120;
    const READ_LEN: usize = 150;
    const STEP: usize = 700;
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let genome = random_dna(N_READS * STEP + 1_000, 0x51DE_CAFE);
    let mut fa = b">g\n".to_vec();
    for chunk in genome.chunks(80) {
        fa.extend_from_slice(chunk);
        fa.push(b'\n');
    }
    std::fs::write(g_dir.join("g.fa"), &fa).unwrap();
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");

    let mut state = 0x0DDB_1A5E_5BAD_5EEDu64;
    let mut next = move || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 33) as u32
    };
    let mut q = Vec::new();
    let mut n_subs = vec![0usize; N_READS];
    for i in 0..N_READS {
        let pos = 300 + i * STEP;
        let mut read = genome[pos..pos + READ_LEN].to_vec();
        for b in read.iter_mut() {
            if next() % 100 < 5 {
                let k = b"ACGT".iter().position(|x| x == b).unwrap();
                *b = b"ACGT"[(k + 1 + (next() % 3) as usize) % 4];
                n_subs[i] += 1;
            }
        }
        let seq = if i % 2 == 0 { read } else { reverse_complement(&read) };
        q.extend_from_slice(format!(">read{i}\n").as_bytes());
        q.extend_from_slice(&seq);
        q.push(b'\n');
    }
    let q_path = tmp.path().join("reads.fa");
    std::fs::write(&q_path, &q).unwrap();

    let results = search(&q_path, &config_for(idx_dir)).expect("search");
    assert_eq!(results.len(), N_READS);
    let mut wrong: Vec<String> = Vec::new();
    for r in &results {
        let i: usize = r.query_name.trim_start_matches("read").parse().unwrap();
        let pos = 300 + i * STEP;
        let Some(a) = r.alignments.first() else {
            wrong.push(format!("{}: no hit ({} substitutions)", r.query_name, n_subs[i]));
            continue;
        };
        let cigar = a.tags.iter().find_map(|t| t.strip_prefix("cg:Z:")).unwrap_or("");
        let ok = !cigar.contains('D')
            && !cigar.contains('I')
            && a.alignment_len == READ_LEN
            && a.num_matches == READ_LEN - n_subs[i]
            && a.target_start == pos
            && a.target_end == pos + READ_LEN;
        if !ok {
            wrong.push(format!(
                "{}: target {}..{} (true {}..{}) matches {} (true {}) alen {} cigar {}",
                r.query_name,
                a.target_start,
                a.target_end,
                pos,
                pos + READ_LEN,
                a.num_matches,
                READ_LEN - n_subs[i],
                a.alignment_len,
                cigar
            ));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {N_READS} divergent reads were not reported as they are:\n  {}",
        wrong.len(),
        wrong.join("\n  ")
    );
}
