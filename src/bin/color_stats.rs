//! Report the colour-set cardinality distribution of an index.
//!
//! The size of the colour index is governed by how many genomes each unitig
//! occurs in, and by whether the encoding chosen for that cardinality is the
//! cheapest available. Roaring switches from a 16-bit array to a dense bitmap
//! at 4,096 elements, a threshold tuned for its 65,536-value blocks; when the
//! universe is a few thousand genomes the crossover is far lower, so sets in
//! the middle of the range are stored as arrays when a dense bitmap would be
//! smaller. This tool measures where the sets actually fall.
//!
//! Usage: color_stats <index_dir> [sample_size]

use anyhow::{Context, Result};
use dragon::index::color::load_color_index;

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let dir = args.get(1).context("usage: color_stats <index_dir> [sample]")?;
    let sample: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(200_000);

    let idx = load_color_index(std::path::Path::new(dir))?;
    let n_unitigs = idx.num_unitigs();
    let n_genomes = idx.num_genomes();
    let step = (n_unitigs / sample).max(1);

    let mut cards: Vec<u64> = Vec::new();
    let mut u = 0u64;
    while u < n_unitigs {
        let bm = idx.get_colors(u as u32)?;
        cards.push(bm.len());
        u += step;
    }
    cards.sort_unstable();
    let n = cards.len() as f64;
    let sum: u64 = cards.iter().sum();
    let mean = sum as f64 / n;
    let pct = |p: f64| cards[((n - 1.0) * p) as usize];

    println!("index      : {dir}");
    println!("unitigs    : {n_unitigs}");
    println!("genomes    : {n_genomes}");
    println!("sampled    : {} (every {step})", cards.len());
    println!();
    println!("cardinality (genomes per unitig)");
    println!("  mean     : {mean:.0}  ({:.1}% of genomes)", mean / n_genomes as f64 * 100.0);
    for p in [0.01, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99] {
        println!("  p{:<3.0}     : {}", p * 100.0, pct(p));
    }
    println!();

    // Cost per set under each candidate encoding, in bytes.
    let dense = (n_genomes as f64 / 8.0).ceil();
    let mut roaring_like = 0f64;   // 2 bytes per element (u16 array container)
    let mut best = 0f64;           // min(sparse varint, dense, complement varint)
    for &c in &cards {
        let c = c as f64;
        roaring_like += 2.0 * c;
        // delta-varint over a sorted set: ~1 byte per element while the mean
        // gap stays under 128, which holds for these universes
        let sparse = c.max(1.0);
        let comp = (n_genomes as f64 - c).max(1.0);
        best += sparse.min(dense).min(comp);
    }
    let cur = roaring_like / n;
    let opt = best / n;
    println!("bytes per unitig");
    println!("  u16 array (what Roaring uses here) : {cur:8.0}");
    println!("  dense bitmap                       : {dense:8.0}");
    println!("  adaptive sparse/dense/complement   : {opt:8.0}");
    println!();
    println!("projected colours file over {n_unitigs} unitigs");
    println!("  current  : {:8.2} GB", cur * n_unitigs as f64 / 1e9);
    println!("  adaptive : {:8.2} GB   ({:.1}x smaller)", opt * n_unitigs as f64 / 1e9, cur / opt);
    Ok(())
}
