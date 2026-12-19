//! Measure the reducible structure in a v4 path index.
//!
//! v4 stores each step after the first as (edge_index, delta_offset). The
//! edge_index says which of a node's successors this genome follows.
//! edge_index == 0 (the first/only successor) is a "deterministic" step that a
//! bubble-collapse scheme could re-derive by walking the graph; a non-zero
//! edge_index is a genome-specific choice that must be stored. If most steps
//! are deterministic, collapsing runs of them would cut the step count and item
//! 1 is worth building; if most are genuine choices, the steps are close to
//! irreducible and item 1 has little headroom over v5's block compression.
//!
//! Usage: path_entropy <v4_paths> [n_genomes_sampled]

use anyhow::{bail, Context, Result};
use dragon::index::paths_v4::MmapPathIndexV4;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let p = a.get(1).context("usage: path_entropy <v4_paths> [n]")?;
    let sample: u64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(40);

    let idx = MmapPathIndexV4::open(std::path::Path::new(p))?;
    let ng = idx.num_genomes();
    let step = (ng / sample).max(1);

    let mut total_steps = 0u64;
    let mut det_steps = 0u64;         // this genome goes straight (out-degree 1)
    let mut choice_steps = 0u64;      // node branches AND this genome picks >0
    let mut zero_at_branch = 0u64;    // node branches but genome takes succ 0
    let mut runs = 0u64;              // maximal runs of deterministic steps
    let mut genomes = 0u64;

    let mut g = 0u64;
    while g < ng {
        let path = idx.get_path(g as u32)?.context("missing genome")?;
        if path.steps.is_empty() { g += step; continue; }
        genomes += 1;
        let mut in_run = false;
        for w in path.steps.windows(2) {
            total_steps += 1;
            let deg = idx.unitig_successor_degree(w[0].unitig_id);
            if deg <= 1 {
                det_steps += 1;
                if !in_run { runs += 1; in_run = true; }
            } else {
                // does this genome take successor 0 at this branch? we can't see
                // edge_index directly here, but a branch the genome could have
                // avoided is a genuine choice point regardless of which it took.
                choice_steps += 1;
                in_run = false;
                let _ = zero_at_branch; // reserved
            }
        }
        g += step;
    }
    if genomes == 0 { bail!("no genomes sampled"); }

    let spg = total_steps as f64 / genomes as f64;
    println!("genomes in shard : {ng}");
    println!("sampled          : {genomes} (every {step})");
    println!("steps/genome     : {spg:.0}");
    println!();
    println!("step classification");
    println!("  deterministic (out-degree <=1) : {:.1}%", det_steps as f64 / total_steps as f64 * 100.0);
    println!("  at a branch (genome choice)     : {:.1}%", choice_steps as f64 / total_steps as f64 * 100.0);
    println!();
    println!("deterministic runs : {runs} over {det_steps} det steps");
    println!("  mean run length  : {:.1} steps", det_steps as f64 / runs.max(1) as f64);
    println!();
    // If every maximal deterministic run collapsed to one stored step, the new
    // step count would be: choice_steps + runs (one marker per run).
    let collapsed = choice_steps + runs;
    println!("steps if deterministic runs collapse to 1 each:");
    println!("  {} -> {}  ({:.2}x fewer steps)", total_steps, collapsed, total_steps as f64 / collapsed.max(1) as f64);
    Ok(())
}
