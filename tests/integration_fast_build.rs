//! `dragon index --fast-build` must produce a raw-v2 path index that is faster
//! to finalise (no v2→v4/v5 re-encode) yet returns byte-identical search results
//! to a normally-compressed build. Exercised through the real CLI binary so the
//! flag plumbing itself is covered, with no process-global env-var leakage into
//! other tests.

use std::path::Path;
use std::process::Command;

fn dna(n: usize, seed: u64) -> Vec<u8> {
    let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
    let b = b"ACGT";
    (0..n)
        .map(|_| {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b[(s >> 60) as usize & 3]
        })
        .collect()
}

fn write_fasta(path: &Path, name: &str, seq: &[u8]) {
    let mut out = format!(">{name}\n").into_bytes();
    for c in seq.chunks(80) {
        out.extend_from_slice(c);
        out.push(b'\n');
    }
    std::fs::write(path, out).unwrap();
}

fn dragon() -> Command {
    Command::new(env!("CARGO_BIN_EXE_dragon"))
}

fn magic(p: &Path) -> [u8; 8] {
    let b = std::fs::read(p).unwrap();
    let mut m = [0u8; 8];
    m.copy_from_slice(&b[..8]);
    m
}

#[test]
fn fast_build_is_v2_and_search_matches_compressed() {
    let tmp = tempfile::tempdir().unwrap();
    let g = tmp.path().join("genomes");
    std::fs::create_dir_all(&g).unwrap();

    // Three genomes sharing a planted 600 bp "gene" in distinct backbones.
    let gene = dna(600, 0x6E7E);
    for (i, nm) in ["g1", "g2", "g3"].iter().enumerate() {
        let mut s = dna(6000, 0x100 + i as u64);
        s[2000..2600].copy_from_slice(&gene);
        write_fasta(&g.join(format!("{nm}.fa")), nm, &s);
    }
    let q = tmp.path().join("q.fa");
    write_fasta(&q, "gene", &gene);

    let idx_norm = tmp.path().join("idx_norm");
    let idx_fast = tmp.path().join("idx_fast");

    let ok = |mut c: Command| {
        let st = c.status().unwrap();
        assert!(st.success(), "dragon exited with {st:?}");
    };

    // Normal build (compressed path index).
    ok({
        let mut c = dragon();
        c.args(["index", "-i"]).arg(&g).arg("-o").arg(&idx_norm).args(["-k", "31", "-j", "2"]);
        c
    });
    // Fast build (raw v2 path index).
    ok({
        let mut c = dragon();
        c.args(["index", "-i"]).arg(&g).arg("-o").arg(&idx_fast).args(["-k", "31", "-j", "2", "--fast-build"]);
        c
    });

    // The flag must change the on-disk path format: fast → v2, normal → not v2.
    let norm_magic = magic(&idx_norm.join("paths.bin"));
    let fast_magic = magic(&idx_fast.join("paths.bin"));
    assert_eq!(&fast_magic, b"DRGNPTH2", "fast build should leave paths.bin as v2");
    assert_ne!(&norm_magic, b"DRGNPTH2", "normal build should compress paths.bin past v2 (got {norm_magic:?})");

    // The two indices must return identical search output — the v2 path index is
    // a build-time shortcut, never a change to results.
    let search = |idx: &Path, out: &Path| {
        ok({
            let mut c = dragon();
            c.args(["search", "-i"]).arg(idx).arg("-q").arg(&q)
                .args(["-f", "blast6", "--min-identity", "0", "--min-query-coverage", "0", "--min-score-ratio", "0", "-o"])
                .arg(out);
            c
        });
    };
    let n_out = tmp.path().join("n.tsv");
    let f_out = tmp.path().join("f.tsv");
    search(&idx_norm, &n_out);
    search(&idx_fast, &f_out);

    let mut n: Vec<String> = std::fs::read_to_string(&n_out).unwrap().lines().map(String::from).collect();
    let mut f: Vec<String> = std::fs::read_to_string(&f_out).unwrap().lines().map(String::from).collect();
    n.sort();
    f.sort();
    assert!(!n.is_empty(), "normal search returned no rows");
    assert_eq!(n, f, "fast-build search output must equal compressed-build output");
}
