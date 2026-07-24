//! Measure the adaptive colour codec against the encoding currently on disk.
//!
//! Reads an index's colour sets, re-encodes each with `color_codec`, and
//! reports the size difference and the mix of forms chosen. Every set is
//! decoded back and compared, so a reported saving is only shown for data that
//! round-trips exactly.
//!
//! Usage: color_codec_bench <index_dir> [sample_step]

use anyhow::{Context, Result};
use dragon::index::color::load_color_index;
use dragon::index::color_codec;

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let dir = args.get(1).context("usage: color_codec_bench <index_dir> [step]")?;
    let step: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);

    let idx = load_color_index(std::path::Path::new(dir))?;
    let n_unitigs = idx.num_unitigs();
    let n_genomes = idx.num_genomes();

    let mut n = 0u64;
    let mut roaring_bytes = 0u64;
    let mut codec_bytes = 0u64;
    let mut tags = [0u64; 4];
    let mut card_sum = 0u64;

    let mut u = 0u64;
    while u < n_unitigs {
        let bm = idx.get_colors(u as u32)?;
        card_sum += bm.len();

        // What the current format spends: Roaring's own serialised length.
        let mut ser = Vec::new();
        bm.serialize_into(&mut ser)?;
        roaring_bytes += ser.len() as u64;

        let enc = color_codec::encode(&bm, n_genomes)?;
        let back = color_codec::decode(&enc, n_genomes)?;
        if back != bm {
            anyhow::bail!("round-trip mismatch at unitig {u}");
        }
        codec_bytes += enc.len() as u64;
        tags[enc[0] as usize] += 1;

        n += 1;
        u += step;
    }

    let names = ["empty", "sparse", "dense", "complement"];
    println!("index    : {dir}");
    println!("genomes  : {n_genomes}");
    println!("unitigs  : {n_unitigs} (sampled {n}, every {step})");
    println!("mean card: {:.0} genomes/unitig", card_sum as f64 / n as f64);
    println!();
    println!("encoding chosen");
    for (i, name) in names.iter().enumerate() {
        if tags[i] > 0 {
            println!("  {name:11}: {:>9} ({:.1}%)", tags[i], tags[i] as f64 / n as f64 * 100.0);
        }
    }
    println!();
    println!("bytes per set");
    println!("  roaring  : {:8.0}", roaring_bytes as f64 / n as f64);
    println!("  codec    : {:8.0}", codec_bytes as f64 / n as f64);
    println!("  ratio    : {:8.2}x", roaring_bytes as f64 / codec_bytes.max(1) as f64);
    println!();
    let scale = n_unitigs as f64 / n as f64;
    println!("projected colours file");
    println!("  current  : {:8.2} GB", roaring_bytes as f64 * scale / 1e9);
    println!("  codec    : {:8.2} GB", codec_bytes as f64 * scale / 1e9);
    Ok(())
}
