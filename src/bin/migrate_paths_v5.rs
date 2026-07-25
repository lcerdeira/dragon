//! Convert a v4 paths.bin to v5 (block-compressed) and report the ratio.
//! Usage: migrate_paths_v5 [--block N] <v4_paths> <v5_out>
use anyhow::{Context, Result};
use std::path::PathBuf;
fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let mut block = dragon::index::paths_v5::DEFAULT_BLOCK_GENOMES;
    let mut pos = Vec::new();
    let mut i = 1;
    while i < a.len() {
        match a[i].as_str() {
            "--block" => { i += 1; block = a[i].parse().context("--block N")?; }
            x => pos.push(PathBuf::from(x)),
        }
        i += 1;
    }
    if pos.len() != 2 { eprintln!("usage: migrate_paths_v5 [--block N] <v4> <v5>"); std::process::exit(2); }
    let s = dragon::index::paths_v5::migrate_v4_to_v5(&pos[0], &pos[1], block)?;
    println!("genomes {} blocks {} block_genomes {}", s.num_genomes, s.num_blocks, s.block_genomes);
    println!("{:.2} MB -> {:.2} MB  ({:.2}x smaller)", s.old_size as f64/1e6, s.new_size as f64/1e6, s.old_size as f64/s.new_size.max(1) as f64);
    Ok(())
}
