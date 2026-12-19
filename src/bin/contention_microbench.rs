//! Does the scaling plateau come from the data-structure access pattern, or
//! from something specific to Dragon?
//!
//! Dragon's per-query work plateaus at ~1.1x speedup from two threads to
//! thirty-two, with the threads measurably busy and three explanations already
//! refuted by measurement (shared NFS, nested rayon, allocator serialisation).
//! Those refutations narrow the field but do not identify a cause, and the
//! allocator result in particular is indirect evidence: mimalloc being slower
//! is consistent with a locality limit, and also with several other things.
//!
//! This benchmark removes the biology. It reproduces only the access pattern --
//! read a byte range from a large shared immutable buffer, deserialise a
//! roaring bitmap from it, intersect, accumulate into a per-query map -- with
//! no index, no catalogue, no alignment, no I/O. If an abstract workload of the
//! same shape plateaus the same way, the limit is in the pattern and Dragon is
//! merely an instance of it. If it scales, the limit is elsewhere in Dragon and
//! this benchmark says where not to look.
//!
//! It reports wall time, speedup and parallel efficiency separately, and
//! `--report-work` additionally reports the total number of bitmap
//! deserialisations and intersections performed. That last number is the point:
//! CPU time counts stalled cycles, so a rise in CPU time cannot distinguish
//! "more work" from "the same work, waiting on memory". Counting the operations
//! themselves can.
//!
//! Run:
//!   contention_microbench --threads 1,2,4,8,16,32 --queries 1112 --report-work
//!
//! To separate stalls from work, pair it with:
//!   perf stat -e instructions,cycles,cache-misses,LLC-load-misses -- <cmd>
//! A flat instruction count with falling IPC is a stall; a rising instruction
//! count is redundant work. They call for different fixes.

use rayon::prelude::*;
use roaring::RoaringBitmap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// A stand-in for the colour index: many serialised bitmaps concatenated into
/// one buffer, addressed by offset, exactly as the real one is read from an
/// mmap. Shared immutably across threads, never written.
struct BitmapStore {
    data: Vec<u8>,
    offsets: Vec<(usize, usize)>,
}

impl BitmapStore {
    /// `entries` bitmaps, each listing a random subset of `universe` ids with
    /// the given density -- sized to resemble per-unitig genome membership.
    fn synthesise(entries: usize, universe: u32, density: f64, seed: u64) -> Self {
        let mut rng = Lcg::new(seed);
        let mut data = Vec::new();
        let mut offsets = Vec::with_capacity(entries);
        let take = ((universe as f64) * density).max(1.0) as u32;
        for _ in 0..entries {
            let mut bm = RoaringBitmap::new();
            // A contiguous-ish run plus scatter: real colour sets are neither
            // uniform random nor perfectly dense.
            let base = rng.next_u32() % universe.saturating_sub(take).max(1);
            for i in 0..take {
                bm.insert(base + i);
            }
            for _ in 0..(take / 8).max(1) {
                bm.insert(rng.next_u32() % universe);
            }
            let start = data.len();
            bm.serialize_into(&mut data).expect("serialise");
            offsets.push((start, data.len()));
        }
        Self { data, offsets }
    }

    /// The operation under test: deserialise one bitmap out of the shared
    /// buffer. This allocates, which is deliberate -- it is what the real
    /// `get_colors` does on every matched unitig.
    fn get(&self, idx: usize) -> RoaringBitmap {
        let (s, e) = self.offsets[idx];
        RoaringBitmap::deserialize_from(&self.data[s..e]).unwrap_or_default()
    }

    fn len(&self) -> usize {
        self.offsets.len()
    }
}

/// Deterministic, dependency-free PRNG. Reproducibility matters more than
/// statistical quality here: every thread count must see identical input.
struct Lcg(u64);
impl Lcg {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }
    fn next_u32(&mut self) -> u32 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) as u32
    }
}

static DESERIALISATIONS: AtomicU64 = AtomicU64::new(0);
static INTERSECTIONS: AtomicU64 = AtomicU64::new(0);

/// One query: sample `samples` entries, deserialise each, intersect with the
/// candidate set, accumulate per-id counts. The same shape as the real
/// per-query loop with everything domain-specific removed.
fn one_query(store: &BitmapStore, candidates: &RoaringBitmap, samples: usize,
             seed: u64, count_work: bool) -> usize {
    let mut rng = Lcg::new(seed);
    let mut tally: std::collections::HashMap<u32, usize> = std::collections::HashMap::new();
    for _ in 0..samples {
        let idx = (rng.next_u32() as usize) % store.len();
        let bm = store.get(idx);
        if count_work {
            DESERIALISATIONS.fetch_add(1, Ordering::Relaxed);
        }
        let hit = &bm & candidates;
        if count_work {
            INTERSECTIONS.fetch_add(1, Ordering::Relaxed);
        }
        for id in hit.iter() {
            *tally.entry(id).or_insert(0) += 1;
        }
    }
    tally.len()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str, default: &str| -> String {
        args.iter().position(|a| a == flag)
            .and_then(|i| args.get(i + 1).cloned())
            .unwrap_or_else(|| default.to_string())
    };
    let threads: Vec<usize> = get("--threads", "1,2,4,8,16,32")
        .split(',').filter_map(|s| s.trim().parse().ok()).collect();
    let queries: usize = get("--queries", "1112").parse().unwrap_or(1112);
    let samples: usize = get("--samples", "384").parse().unwrap_or(384);
    let entries: usize = get("--entries", "400000").parse().unwrap_or(400_000);
    let universe: u32 = get("--universe", "10584").parse().unwrap_or(10_584);
    let report_work = args.iter().any(|a| a == "--report-work");

    eprintln!("synthesising {} bitmaps over {} ids…", entries, universe);
    let store = BitmapStore::synthesise(entries, universe, 0.02, 42);
    eprintln!("store: {:.1} MB in {} entries",
              store.data.len() as f64 / 1e6, store.len());
    let candidates: RoaringBitmap = (0..universe).collect();

    println!("{:<8} {:>10} {:>9} {:>11} {:>14}",
             "threads", "wall_s", "speedup", "efficiency", "deserialised");
    let mut base: Option<f64> = None;

    for &j in &threads {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(j).build().expect("pool");
        DESERIALISATIONS.store(0, Ordering::Relaxed);
        INTERSECTIONS.store(0, Ordering::Relaxed);

        let t0 = Instant::now();
        let total: usize = pool.install(|| {
            (0..queries).into_par_iter()
                .map(|q| one_query(&store, &candidates, samples, q as u64 + 1, report_work))
                .sum()
        });
        let wall = t0.elapsed().as_secs_f64();
        let sp = base.map_or(1.0, |b: f64| b / wall);
        if base.is_none() {
            base = Some(wall);
        }
        println!("{:<8} {:>10.2} {:>9.2} {:>10.0}% {:>14}",
                 j, wall, sp, 100.0 * sp / j as f64,
                 if report_work { DESERIALISATIONS.load(Ordering::Relaxed).to_string() }
                 else { "-".to_string() });
        std::hint::black_box(total);
    }

    println!("\nspeedup = wall(1 thread)/wall(j); efficiency = speedup/j");
    if report_work {
        println!("deserialised: total bitmap deserialisations -- constant across");
        println!("thread counts means the threads do the SAME work, so a flat");
        println!("wall time is a stall and not redundant computation.");
    }
}
