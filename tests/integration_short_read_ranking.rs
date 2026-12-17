//! A read with exact copies in the collection must be reported as an exact hit.
//!
//! Reads shorter than ~280 bp are searched with a k-mer shorter than the
//! graph's k (150 bp reads at k=18). A short k-mer is not confined to one
//! unitig — neighbouring unitigs overlap by k-1 bases — and each unitig it was
//! found on used to credit the genome again. A genome carrying a rare variant
//! inside the read gained high-information credits from its private bubble
//! arm and outranked the genomes that hold the read exactly. Only the top
//! `max_target_seqs` candidates are aligned, so the exact genomes were never
//! looked at.
//!
//! Measured on 127,016 S. aureus genomes with 300 unmutated 150 bp reads: the
//! best reported hit was an exact match for 52 reads (LexicMap: 300), although
//! the source genome of every read holds it exactly.
//!
//! Here a 3 kb locus is shared by every genome. Some carry it unchanged, the
//! others each carry one private SNP inside the 150 bp window that is read.
//!
//! The last test covers the order of the report itself. Hits are sorted and
//! cut to `max_target_seqs` on the alignment score, and matched bases alone
//! do not make a score: a genome with a 4 bp insertion inside the query still
//! matches every query base. On the same collection one unmutated 1 kb query
//! lost both of its exact genomes from the top ten that way, to ten genomes
//! with the insertion whose names sort first.
//!
//! Run with `cargo test --test integration_short_read_ranking --release`.

use dragon::index::build_index_with_options;
use dragon::query::{search, SearchConfig};
use std::path::Path;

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

fn substitute(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

const LOCUS_LEN: usize = 3_000;
const READ_START: usize = 1_400;
const READ_LEN: usize = 150;

/// Write one genome: private random flanks around the shared locus, with the
/// given read-relative positions substituted.
fn write_genome(dir: &Path, name: &str, seed: u64, locus: &[u8], snps_in_read: &[usize]) {
    let mut core = locus.to_vec();
    for &p in snps_in_read {
        core[READ_START + p] = substitute(core[READ_START + p]);
    }
    let genome = [random_dna(2_000, seed), core, random_dna(2_000, seed ^ 0xFFFF)].concat();
    let mut fa = format!(">{name}\n").into_bytes();
    for chunk in genome.chunks(80) {
        fa.extend_from_slice(chunk);
        fa.push(b'\n');
    }
    std::fs::write(dir.join(format!("{name}.fa")), &fa).unwrap();
}

/// Matched bases minus edit columns: what hits are ranked on.
fn alignment_score(a: &dragon::io::paf::PafRecord) -> i64 {
    a.num_matches as i64 - (a.alignment_len - a.num_matches) as i64
}

fn config(index_dir: &Path, max_target_seqs: usize) -> SearchConfig {
    SearchConfig {
        index_dir: index_dir.into(),
        min_seed_len: 15,
        max_seed_freq: 10_000,
        min_chain_score: 0.0,
        max_target_seqs,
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
    }
}

/// The read on both strands.
fn write_reads(path: &Path, locus: &[u8]) {
    let read = &locus[READ_START..READ_START + READ_LEN];
    let mut q = b">read_fwd\n".to_vec();
    q.extend_from_slice(read);
    q.extend_from_slice(b"\n>read_rev\n");
    q.extend_from_slice(&reverse_complement(read));
    q.push(b'\n');
    std::fs::write(path, &q).unwrap();
}

#[test]
fn exact_copies_outrank_genomes_with_a_rare_variant_in_the_read() {
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let locus = random_dna(LOCUS_LEN, 0x5107_0001);

    // The variant genomes sort first by name, so a tie broken by name cannot
    // make this pass by accident.
    for i in 0..15usize {
        write_genome(&g_dir, &format!("a_variant{i:02}"), 0x1000 + i as u64, &locus, &[10 + 9 * i]);
    }
    for i in 0..25usize {
        write_genome(&g_dir, &format!("b_exact{i:02}"), 0x2000 + i as u64, &locus, &[]);
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");
    let q_path = tmp.path().join("reads.fa");
    write_reads(&q_path, &locus);

    let results = search(&q_path, &config(&idx_dir, 10)).expect("search");
    assert_eq!(results.len(), 2);
    for r in &results {
        let hits: Vec<(String, usize)> = r
            .alignments
            .iter()
            .map(|a| (a.target_name.clone(), a.num_matches))
            .collect();
        assert_eq!(hits.len(), 10, "{}: ten hits expected, got {hits:?}", r.query_name);
        assert!(
            hits.iter().all(|h| h.1 == READ_LEN && h.0.starts_with("b_exact")),
            "{}: 25 genomes hold the read exactly, yet the report is {hits:?}",
            r.query_name
        );
    }
}

#[test]
fn reported_hits_are_ordered_by_what_the_alignment_found() {
    // Four exact copies, fifteen genomes with one SNP in the middle of the
    // read (149 matches, but 18 of its 133 18-mers lost) and one genome with a
    // SNP at each end of the read (148 matches, only 2 k-mers lost). The
    // k-mer estimate ranks the last one above the one-SNP genomes; the
    // alignment says otherwise, and the alignment is what gets reported.
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let locus = random_dna(LOCUS_LEN, 0x5107_0002);

    write_genome(&g_dir, "a_two_end_snps", 0x3000, &locus, &[0, READ_LEN - 1]);
    for i in 0..15usize {
        write_genome(&g_dir, &format!("b_variant{i:02}"), 0x4000 + i as u64, &locus, &[40 + 4 * i]);
    }
    for i in 0..4usize {
        write_genome(&g_dir, &format!("c_exact{i:02}"), 0x5000 + i as u64, &locus, &[]);
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");
    let q_path = tmp.path().join("reads.fa");
    write_reads(&q_path, &locus);

    let results = search(&q_path, &config(&idx_dir, 20)).expect("search");
    assert_eq!(results.len(), 2);
    for r in &results {
        let hits: Vec<(String, usize)> = r
            .alignments
            .iter()
            .map(|a| (a.target_name.clone(), a.num_matches))
            .collect();
        assert_eq!(hits.len(), 20, "{}: all twenty genomes hold the read: {hits:?}", r.query_name);
        assert!(
            hits[..4].iter().all(|h| h.1 == READ_LEN && h.0.starts_with("c_exact")),
            "{}: the four exact copies come first: {hits:?}",
            r.query_name
        );
        assert!(
            r.alignments.windows(2).all(|w| alignment_score(&w[0]) >= alignment_score(&w[1])),
            "{}: hits are not in order of alignment score: {hits:?}",
            r.query_name
        );
        assert_eq!(
            hits.last().unwrap(),
            &("a_two_end_snps".to_string(), READ_LEN - 2),
            "{}: the genome with two mismatches is the weakest hit: {hits:?}",
            r.query_name
        );
    }
}

#[test]
fn exact_copies_outrank_copies_with_an_insertion_inside_the_query() {
    // A 1 kb query. Three genomes hold it exactly; twelve hold it with 4 bp
    // inserted in the middle, so their alignment has all 1,000 query bases
    // matched plus a 4-column gap. Ranked on matched bases the two groups tie
    // and the insertion genomes, first by name, take the top of the report.
    const QUERY_START: usize = 1_000;
    const QUERY_LEN: usize = 1_000;
    let _ = env_logger::builder().is_test(true).try_init();
    let tmp = tempfile::tempdir().expect("tempdir");
    let g_dir = tmp.path().join("genomes");
    std::fs::create_dir_all(&g_dir).unwrap();
    let locus = random_dna(LOCUS_LEN, 0x5107_0003);

    let write = |name: &str, seed: u64, core: &[u8]| {
        let genome = [random_dna(2_000, seed), core.to_vec(), random_dna(2_000, seed ^ 0xFFFF)].concat();
        let mut fa = format!(">{name}\n").into_bytes();
        for chunk in genome.chunks(80) {
            fa.extend_from_slice(chunk);
            fa.push(b'\n');
        }
        std::fs::write(g_dir.join(format!("{name}.fa")), &fa).unwrap();
    };
    let cut = QUERY_START + QUERY_LEN / 2;
    let with_insertion = [&locus[..cut], b"GATC".as_slice(), &locus[cut..]].concat();
    for i in 0..12usize {
        write(&format!("a_insertion{i:02}"), 0x6000 + i as u64, &with_insertion);
    }
    for i in 0..3usize {
        write(&format!("b_exact{i:02}"), 0x7000 + i as u64, &locus);
    }
    let idx_dir = tmp.path().join("idx");
    build_index_with_options(&g_dir, &idx_dir, 31, 2, None).expect("build_index");

    let query = &locus[QUERY_START..QUERY_START + QUERY_LEN];
    let mut q = b">query_fwd\n".to_vec();
    q.extend_from_slice(query);
    q.extend_from_slice(b"\n>query_rev\n");
    q.extend_from_slice(&reverse_complement(query));
    q.push(b'\n');
    let q_path = tmp.path().join("query.fa");
    std::fs::write(&q_path, &q).unwrap();

    let results = search(&q_path, &config(&idx_dir, 10)).expect("search");
    assert_eq!(results.len(), 2);
    for r in &results {
        let hits: Vec<(String, usize, usize)> = r
            .alignments
            .iter()
            .map(|a| (a.target_name.clone(), a.num_matches, a.alignment_len))
            .collect();
        assert_eq!(hits.len(), 10, "{}: ten hits expected, got {hits:?}", r.query_name);
        assert!(
            hits[..3].iter().all(|h| h.0.starts_with("b_exact") && h.1 == QUERY_LEN && h.2 == QUERY_LEN),
            "{}: the three exact copies come first: {hits:?}",
            r.query_name
        );
        assert!(
            hits[3..].iter().all(|h| h.0.starts_with("a_insertion") && h.1 == QUERY_LEN && h.2 == QUERY_LEN + 4),
            "{}: the insertion copies match every query base across a 4 bp gap: {hits:?}",
            r.query_name
        );
    }
}
