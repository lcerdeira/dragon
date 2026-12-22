//! Zarr-backed full alignment → BLAST output (path B).
//!
//! Reuses the binary-index aligner (`direct_align_candidates`, with its
//! seed-cap / contig-split / candidate fixes) but sources the reference from a
//! Zarr store. The store's `text`, `suffix_array`, `colors` and `paths` arrays
//! are loaded into the in-memory index types once, so seeding and alignment run
//! at binary-index speed (no per-k-mer Zarr chunk reads). Requires `/paths` in
//! the store (export after `migrate-paths`). Local store only for now; the
//! HTTP-lazy variant is future work (path A).

use anyhow::Result;
use std::path::Path;

use roaring::RoaringBitmap;

use crate::ds::elias_fano::CumulativeLengthIndex;
use crate::index::fm::DragonFmIndex;
use crate::index::paths::{GenomePath, PathIndex};
use crate::index::unitig::UnitigSet;
use crate::index::zarr_backend::{ZarrColorIndex, ZarrFmIndex, ZarrPathIndex};
use crate::io::paf::PafRecord;
use crate::query::containment::ColorSource;
use crate::query::direct_align::direct_align_candidates;

/// `ColorSource` over a store's colour bitmaps, already materialised in memory
/// by `load_zarr_ref` (via `load_all_colors`). Lets the Zarr path feed the
/// shared `containment_rank` without owning a binary `ColorIndex`.
struct ZarrColorSource<'a> {
    colors: &'a [RoaringBitmap],
    num_genomes: u64,
}

impl ColorSource for ZarrColorSource<'_> {
    fn get_colors(&self, unitig_id: u32) -> Result<RoaringBitmap> {
        Ok(self.colors.get(unitig_id as usize).cloned().unwrap_or_default())
    }
    fn num_genomes(&self) -> u64 {
        self.num_genomes
    }
}

/// In-memory reference structures materialised once from a Zarr store.
pub struct ZarrAlignRef {
    pub fm: DragonFmIndex,
    /// Colour bitmap per unitig (indexed by unitig id).
    pub colors: Vec<RoaringBitmap>,
    pub path_index: PathIndex,
    pub unitigs: UnitigSet,
    pub k: usize,
    /// Effective database size (text bytes) for BLAST E-values.
    pub db_size: u64,
}

/// Load a filesystem Zarr store into in-memory alignment structures.
/// Requires `/paths` in the store.
pub fn load_zarr_ref(zarr: &Path) -> Result<ZarrAlignRef> {
    let zfm = ZarrFmIndex::open(zarr)?;
    let zcolors = ZarrColorIndex::open(zarr)?;
    let zpaths = ZarrPathIndex::open(zarr)?;

    let k = zfm.kmer_size;
    let db_size = zfm.text_len;
    let lengths: Vec<u64> = zfm.cumulative_lengths.lengths().to_vec();
    let text = zfm.text_slice(0, zfm.text_len)?;
    let unitigs = UnitigSet::from_fm_text(&text, &lengths);
    let suffix_array = zfm.read_all_sa()?;

    let fm = DragonFmIndex {
        text,
        suffix_array,
        eytzinger_sa: Vec::new(),
        cumulative_lengths: CumulativeLengthIndex::from_lengths(&lengths),
    };

    // Materialise colours per unitig (one Roaring bitmap each) in a single
    // sequential pass. A per-unitig `get_colors` loop re-decompresses each
    // Zstd chunk once per unitig it contains, which dominated start-up on
    // large stores (>8 min just here on an 18k-genome store).
    let colors: Vec<RoaringBitmap> = zcolors.load_all_colors()?;

    // Materialise genome paths (index i == genome i).
    let mut gpaths: Vec<GenomePath> = Vec::with_capacity(zpaths.num_genomes as usize);
    for g in 0..zpaths.num_genomes as u32 {
        gpaths.push(zpaths.get_path(g)?.unwrap_or(GenomePath {
            genome_id: g,
            genome_name: String::new(),
            genome_length: 0,
            steps: Vec::new(),
        }));
    }
    let path_index = PathIndex::from_paths(gpaths);

    Ok(ZarrAlignRef {
        fm,
        colors,
        path_index,
        unitigs,
        k,
        db_size,
    })
}

/// Align one query against a Zarr-backed reference, returning PAF records.
/// `max_target_seqs == 0` means no cap.
/// Align one query against the Zarr-sourced reference.
///
/// `align_once` enables the align-once aligner: candidates sharing a
/// byte-identical reference window are aligned with a single WFA call and the
/// result is projected onto every genome that shares it. Output is identical to
/// the per-genome path; only the WFA count changes. This matters most for the
/// published cloud catalog, where a single gene query can match tens of
/// thousands of genomes.
#[allow(clippy::too_many_arguments)]
pub fn align_query(
    r: &ZarrAlignRef,
    query: &[u8],
    query_name: &str,
    max_target_seqs: usize,
    max_seed_freq: usize,
    min_identity: f64,
    min_query_coverage: f64,
    align_once: bool,
) -> Result<Vec<PafRecord>> {
    // Candidate selection + containment ranking is delegated to the ONE shared
    // implementation the binary index path uses (`containment_rank`), via a thin
    // `ColorSource` over the store's already-materialised colour bitmaps. This is
    // what stops the two paths from drifting: reverse-strand search, IDF-weighted
    // ranking, the correct containment denominator, Bayesian posterior tags, the
    // SPRT early-exit and the pigeonhole fallback all come from there — the Zarr
    // path no longer re-derives any of it. (Every one of those was, at some
    // point, a bug in the hand-rolled version this replaces.)
    let colors = ZarrColorSource {
        colors: &r.colors,
        num_genomes: r.path_index.num_genomes() as u64,
    };
    let hits = crate::query::containment::containment_rank(
        query,
        &r.fm,
        &colors,
        r.k,
        max_seed_freq,
        None,  // no prebuilt KmerCache: a single query against a single store
        false, // within-species; cross-species k-tuning is a `search()` concern
        None,  // default candidate cap: the Zarr path is not a typing run, where
               // every carrier of a marker has to be considered
        // a Zarr store is exported from an assembly-built index
        false,
    );
    if hits.is_empty() {
        return Ok(Vec::new());
    }

    let cap = if max_target_seqs == 0 {
        usize::MAX
    } else {
        max_target_seqs
    };
    let mut records =
        direct_align_candidates(query, query_name, &hits, &r.path_index, &r.unitigs, cap, align_once, None,
            // a Zarr store is exported from an assembly-built index
            false);
    // Same post-alignment filters as the binary `dragon search` pipeline.
    let ql = query.len() as f64;
    records.retain(|rec| {
        rec.identity() >= min_identity
            && ql > 0.0
            && (rec.query_end.saturating_sub(rec.query_start)) as f64 / ql >= min_query_coverage
    });
    Ok(records)
}
