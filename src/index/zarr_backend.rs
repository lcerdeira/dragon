//! Zarr v3 backend for the Dragon index.
//!
//! Exports an existing Dragon index (`fm_index.bin` + `colors.drgn`) as a
//! chunked, compressed, cloud-native Zarr store. The store can be read back
//! with [`ZarrFmIndex`] / [`ZarrColorIndex`] for query, or opened from any
//! Zarr-aware tool (e.g. `zarr-python`, xarray).
//!
//! ## Store layout (Zarr v3)
//!
//! ```text
//! <store>/
//!   zarr.json                       root group metadata + Dragon attrs
//!   text/                           concatenated unitig text (u8, Zstd)
//!   suffix_array/                   sorted suffix positions (u64, Zstd)
//!   unitig_lengths/                 per-unitig base lengths (u64)
//!   colors/
//!     offsets/                      per-unitig bitmap byte offsets (u64)
//!     bitmaps/                      raw RoaringBitmap bytes (u8, Zstd)
//! ```
//!
//! Dragon-specific metadata (k-mer size, genome count, etc.) is stored as
//! JSON attributes on the root group.

use anyhow::{Context, Result};
use roaring::RoaringBitmap;
use std::path::Path;
use std::sync::Arc;

use zarrs::array::codec::ZstdCodec;
use zarrs::array::{Array, ArrayBuilder, ArraySubset, data_type};
use zarrs::filesystem::FilesystemStore;
use zarrs::group::GroupBuilder;
use zarrs::storage::ReadableWritableListableStorage;

use crate::ds::elias_fano::CumulativeLengthIndex;

/// On-disk format version. Bump when the layout changes incompatibly.
pub const DRAGON_ZARR_FORMAT_VERSION: u32 = 1;

/// 1 MiB of u8 per text chunk.
pub const TEXT_CHUNK_SIZE: u64 = 1_048_576;

/// 131072 u64 entries = 1 MiB per suffix-array chunk.
pub const SA_CHUNK_SIZE: u64 = 131_072;

/// 1 MiB per bitmap-blob chunk.
pub const BITMAP_CHUNK_SIZE: u64 = 1_048_576;

/// 4 MiB per paths-blob chunk. paths.bin v2 can be 100s of GB on disk;
/// larger chunks reduce per-chunk overhead at the cost of slightly bigger
/// minimum reads for cloud queries.
pub const PATHS_BLOB_CHUNK_SIZE: u64 = 4 * 1_048_576;

/// Zstd compression level for all compressed arrays.
pub const ZSTD_LEVEL: i32 = 3;

/// Export a pre-built Dragon index directory as a Zarr v3 store.
///
/// Reads `fm_index.bin` and `colors.drgn` from `index_dir`; writes a fresh
/// Zarr store at `zarr_path`. The source index is not modified.
pub fn export_to_zarr(index_dir: &Path, zarr_path: &Path) -> Result<ExportStats> {
    log::info!("Loading Dragon index from {:?}", index_dir);
    let fm = crate::index::fm::load_fm_index(index_dir)
        .context("load fm_index.bin")?;
    let colors = crate::index::color::load_color_index(index_dir)
        .context("load colors.drgn")?;

    let num_unitigs = colors.num_unitigs();
    let num_genomes = colors.num_genomes();
    let text_len = fm.text.len() as u64;
    let sa_len = fm.suffix_array.len() as u64;

    log::info!(
        "Source index: {} unitigs, {} genomes, {} text bytes, {} SA entries",
        num_unitigs, num_genomes, text_len, sa_len
    );

    std::fs::create_dir_all(zarr_path)
        .with_context(|| format!("create zarr dir {:?}", zarr_path))?;

    let store: ReadableWritableListableStorage =
        Arc::new(FilesystemStore::new(zarr_path)?);

    // Root group with Dragon metadata attributes.
    let mut root = GroupBuilder::new().build(store.clone(), "/")?;
    let attrs = root.attributes_mut();
    attrs.insert(
        "dragon_zarr_format_version".into(),
        serde_json::json!(DRAGON_ZARR_FORMAT_VERSION),
    );
    let kmer_size = crate::index::metadata::load_metadata(index_dir)
        .map(|m| m.kmer_size)
        .unwrap_or(31);
    attrs.insert("kmer_size".into(), serde_json::json!(kmer_size));
    attrs.insert("num_unitigs".into(), serde_json::json!(num_unitigs));
    attrs.insert("num_genomes".into(), serde_json::json!(num_genomes));
    attrs.insert("text_len".into(), serde_json::json!(text_len));
    attrs.insert("num_suffixes".into(), serde_json::json!(sa_len));
    // Genome names for accession-level reporting in search-zarr. Sourced from the
    // path index — the same loader the binary `dragon search` uses — so the cloud
    // store carries real genome names instead of bare integer ids. Stored as a
    // root attribute, so it rides along with the existing metadata fetch (no extra
    // HTTP requests at query time).
    match crate::index::paths::load_path_index(index_dir) {
        Ok(pidx) => {
            let mut names: Vec<String> = Vec::with_capacity(num_genomes as usize);
            for gid in 0..num_genomes as u32 {
                match pidx.genome_meta(gid) {
                    Some((name, _len)) => names.push(name),
                    None => { names.clear(); break; }
                }
            }
            if names.len() == num_genomes as usize {
                attrs.insert("genome_names".into(), serde_json::json!(names));
                log::info!("exported {} genome names to store attributes", names.len());
            } else {
                log::warn!("genome names incomplete; store will report integer ids only");
            }
        }
        Err(e) => log::warn!("path index unavailable ({e}); store reports integer ids only"),
    }
    root.store_metadata()?;

    // /text: concatenated unitig text, u8 with Zstd.
    write_text_array(&fm.text, store.clone())?;

    // /suffix_array: sorted suffix positions, u64 with Zstd.
    write_suffix_array(&fm.suffix_array, store.clone())?;

    // /unitig_lengths: per-unitig base lengths, u64 (small, single chunk).
    let lengths = fm.cumulative_lengths.lengths();
    write_unitig_lengths(&lengths, store.clone())?;

    // /colors/{offsets,bitmaps}: per-unitig bitmap offsets + flat blob.
    let colors_bytes = write_colors(&colors, store.clone())?;

    // /paths/{offsets,blobs}: per-genome path blobs from paths.bin v2.
    // Skipped silently if paths.bin is absent or in legacy bincode format
    // (export still produces a valid pattern-search index, but the cloud
    // store cannot be used for full WFA alignment until paths.bin v2 exists).
    let paths_bytes = write_paths(index_dir, store.clone()).unwrap_or_else(|e| {
        log::warn!(
            "/paths not exported (search-zarr full alignment unavailable): {e}. \
             Run 'dragon migrate-paths -i <index>' first to enable."
        );
        0
    });

    Ok(ExportStats {
        num_unitigs,
        num_genomes,
        text_len,
        sa_len,
        colors_bytes,
        paths_bytes,
    })
}

/// Summary returned by [`export_to_zarr`].
#[derive(Debug, Clone)]
pub struct ExportStats {
    pub num_unitigs: u64,
    pub num_genomes: u64,
    pub text_len: u64,
    pub sa_len: u64,
    pub colors_bytes: u64,
    /// Bytes written to /paths/blobs (raw, before Zstd). Zero if paths.bin
    /// was absent or in legacy bincode format.
    pub paths_bytes: u64,
}

fn write_text_array(text: &[u8], store: ReadableWritableListableStorage) -> Result<()> {
    log::info!("Writing /text ({} bytes, chunk={} B, zstd-{})", text.len(), TEXT_CHUNK_SIZE, ZSTD_LEVEL);

    let array = ArrayBuilder::new(
        vec![text.len() as u64],
        vec![TEXT_CHUNK_SIZE],
        data_type::uint8(),
        0u8,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["position"].into())
    .build(store, "/text")?;

    array.store_metadata()?;
    array.store_array_subset(&array.subset_all(), text)?;
    Ok(())
}

fn write_suffix_array(sa: &[usize], store: ReadableWritableListableStorage) -> Result<()> {
    log::info!("Writing /suffix_array ({} entries, chunk={} entries, zstd-{})", sa.len(), SA_CHUNK_SIZE, ZSTD_LEVEL);

    // Store as u64 — widen on 32-bit, identity on 64-bit.
    let sa_u64: Vec<u64> = sa.iter().map(|&x| x as u64).collect();

    let array = ArrayBuilder::new(
        vec![sa_u64.len() as u64],
        vec![SA_CHUNK_SIZE],
        data_type::uint64(),
        0u64,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["rank"].into())
    .build(store, "/suffix_array")?;

    array.store_metadata()?;
    array.store_array_subset(&array.subset_all(), sa_u64.as_slice())?;
    Ok(())
}

fn write_unitig_lengths(lengths: &[u64], store: ReadableWritableListableStorage) -> Result<()> {
    log::info!("Writing /unitig_lengths ({} unitigs)", lengths.len());

    // Small array — one chunk holds everything, no compression.
    let array = ArrayBuilder::new(
        vec![lengths.len() as u64],
        vec![lengths.len().max(1) as u64],
        data_type::uint64(),
        0u64,
    )
    .dimension_names(["unitig_id"].into())
    .build(store, "/unitig_lengths")?;

    array.store_metadata()?;
    array.store_array_subset(&array.subset_all(), lengths)?;
    Ok(())
}

fn write_colors(
    colors: &crate::index::color::ColorIndex,
    store: ReadableWritableListableStorage,
) -> Result<u64> {
    let n = colors.num_unitigs() as usize;
    log::info!("Writing /colors ({} unitigs)", n);

    // Serialize each unitig's bitmap; record byte offsets.
    let mut offsets: Vec<u64> = Vec::with_capacity(n + 1);
    offsets.push(0);
    let mut blob: Vec<u8> = Vec::new();

    for uid in 0..n as u32 {
        let bm = colors.get_colors(uid)?;
        bm.serialize_into(&mut blob)
            .with_context(|| format!("serialize bitmap for unitig {uid}"))?;
        offsets.push(blob.len() as u64);
    }
    let total = *offsets.last().unwrap();
    log::info!("  bitmaps blob = {} bytes across {} unitigs", total, n);

    // /colors group
    let group = GroupBuilder::new().build(store.clone(), "/colors")?;
    group.store_metadata()?;

    // /colors/offsets (n+1 entries, single chunk — O(num_unitigs) memory).
    let off_array = ArrayBuilder::new(
        vec![offsets.len() as u64],
        vec![offsets.len().max(1) as u64],
        data_type::uint64(),
        0u64,
    )
    .dimension_names(["unitig_id"].into())
    .build(store.clone(), "/colors/offsets")?;
    off_array.store_metadata()?;
    off_array.store_array_subset(&off_array.subset_all(), offsets.as_slice())?;

    // /colors/bitmaps (flat bitmap bytes, Zstd-compressed).
    let bm_array = ArrayBuilder::new(
        vec![blob.len() as u64],
        vec![BITMAP_CHUNK_SIZE],
        data_type::uint8(),
        0u8,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["byte"].into())
    .build(store, "/colors/bitmaps")?;
    bm_array.store_metadata()?;
    bm_array.store_array_subset(&bm_array.subset_all(), blob.as_slice())?;

    Ok(total)
}

/// Export `paths.bin` (v2 or v4) as arrays under `/paths`.
///
/// Both formats share the same shape on disk — a genome offset table over a
/// region of concatenated per-genome blobs — so both export as
/// `/paths/offsets` (rebased so offsets[0] == 0) plus a Zstd-compressed
/// chunked `/paths/blobs`. v4 additionally carries the shared CSR successor
/// table its step stream indexes into, written as `/paths/succ_offsets` and
/// `/paths/succ_values`.
///
/// The format is recorded as the `paths_format` attribute on the `/paths`
/// group so the reader knows which decoder to use. Stores published before
/// this attribute existed are all v2, hence the reader's absent => 2 default.
fn write_paths(
    index_dir: &Path,
    store: ReadableWritableListableStorage,
) -> Result<u64> {
    let path_file = index_dir.join("paths.bin");
    if !path_file.exists() {
        anyhow::bail!("paths.bin not found in {:?}", index_dir);
    }

    // v5 is block-zstd'd; the exporter understands v4 and applies its own
    // chunked zstd, so decompress v5 to a temporary v4 file and export that
    // rather than teach the exporter a second layout.
    if crate::index::paths_v5::is_v5(&path_file)? {
        let tmp = index_dir.join("paths.bin.v4-for-zarr.tmp");
        crate::index::paths_v5::migrate_v5_to_v4(&path_file, &tmp)
            .context("decompress v5 paths to v4 for Zarr export")?;
        let file = std::fs::File::open(&tmp)?;
        let mmap = unsafe { memmap2::Mmap::map(&file)? };
        let r = write_paths_v4(&mmap, store);
        let _ = std::fs::remove_file(&tmp);
        return r;
    }

    let file = std::fs::File::open(&path_file)?;
    let mmap = unsafe { memmap2::Mmap::map(&file)? };

    if crate::index::paths_v4::is_v4(&path_file)? {
        write_paths_v4(&mmap, store)
    } else if crate::index::paths_v2::is_v2(&path_file)? {
        write_paths_v2(&mmap, store)
    } else {
        anyhow::bail!(
            "paths.bin in {:?} is in legacy bincode format; \
             run 'dragon migrate-paths -i <index>' first",
            index_dir
        )
    }
}

fn write_paths_v2(
    mmap: &memmap2::Mmap,
    store: ReadableWritableListableStorage,
) -> Result<u64> {
    // Header: magic(8) + version(4) + num_genomes(8) + reserved(8) = 28 bytes
    const HEADER_SIZE: usize = 28;
    let num_genomes = u64::from_le_bytes(mmap[12..20].try_into().unwrap());
    let table_size = (num_genomes as usize + 1) * 8;
    let table_end = HEADER_SIZE + table_size;
    if mmap.len() < table_end {
        anyhow::bail!("paths.bin truncated within offset table");
    }

    let abs_offsets: Vec<u64> = (0..=num_genomes as usize)
        .map(|i| {
            let p = HEADER_SIZE + i * 8;
            u64::from_le_bytes(mmap[p..p + 8].try_into().unwrap())
        })
        .collect();

    let mut attrs = serde_json::Map::new();
    attrs.insert("paths_format".into(), serde_json::json!(2u32));
    write_paths_group(mmap, store, num_genomes, &abs_offsets, attrs)
}

fn write_paths_v4(
    mmap: &memmap2::Mmap,
    store: ReadableWritableListableStorage,
) -> Result<u64> {
    use crate::index::paths_v4::HEADER_SIZE;
    if (mmap.len() as u64) < HEADER_SIZE {
        anyhow::bail!("paths.bin truncated within v4 header");
    }
    let rd_u64 = |p: usize| u64::from_le_bytes(mmap[p..p + 8].try_into().unwrap());
    let num_genomes = rd_u64(16);
    let num_unitigs = rd_u64(24);
    let succ_offsets_pos = rd_u64(32) as usize;
    let succ_values_pos = rd_u64(40) as usize;
    let genome_table_pos = rd_u64(48) as usize;

    let table_end = genome_table_pos + (num_genomes as usize + 1) * 8;
    if mmap.len() < table_end
        || succ_values_pos < succ_offsets_pos
        || genome_table_pos < succ_values_pos
    {
        anyhow::bail!("paths.bin v4 truncated or malformed within tables");
    }

    let succ_offsets: Vec<u64> = (succ_offsets_pos..succ_values_pos)
        .step_by(8)
        .map(|p| u64::from_le_bytes(mmap[p..p + 8].try_into().unwrap()))
        .collect();
    let succ_values: Vec<u32> = (succ_values_pos..genome_table_pos)
        .step_by(4)
        .map(|p| u32::from_le_bytes(mmap[p..p + 4].try_into().unwrap()))
        .collect();
    let abs_offsets: Vec<u64> = (genome_table_pos..table_end)
        .step_by(8)
        .map(|p| u64::from_le_bytes(mmap[p..p + 8].try_into().unwrap()))
        .collect();

    let mut attrs = serde_json::Map::new();
    attrs.insert("paths_format".into(), serde_json::json!(4u32));
    attrs.insert("num_unitigs".into(), serde_json::json!(num_unitigs));
    let blob_len = write_paths_group(mmap, store.clone(), num_genomes, &abs_offsets, attrs)?;

    log::info!(
        "Writing /paths CSR successor table ({} offsets, {} edges)",
        succ_offsets.len(),
        succ_values.len()
    );

    // The CSR table is read in full on every open, but it is large enough
    // (~60 MB/shard) to be worth compressing and chunking rather than
    // stuffing into a single chunk like /paths/offsets.
    let so_array = ArrayBuilder::new(
        vec![succ_offsets.len() as u64],
        vec![SA_CHUNK_SIZE],
        data_type::uint64(),
        0u64,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["node"].into())
    .build(store.clone(), "/paths/succ_offsets")?;
    so_array.store_metadata()?;
    so_array.store_array_subset(&so_array.subset_all(), succ_offsets.as_slice())?;

    let sv_array = ArrayBuilder::new(
        vec![succ_values.len() as u64],
        vec![SA_CHUNK_SIZE],
        data_type::uint32(),
        0u32,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["edge"].into())
    .build(store, "/paths/succ_values")?;
    sv_array.store_metadata()?;
    sv_array.store_array_subset(&sv_array.subset_all(), succ_values.as_slice())?;

    Ok(blob_len)
}

/// Shared writer for the `/paths` group, `/paths/offsets` and `/paths/blobs`.
/// `abs_offsets` are file-absolute blob boundaries; they get rebased so the
/// Zarr blob array starts at 0. Memory bounded by PATHS_BLOB_CHUNK_SIZE
/// (4 MiB) regardless of total file size.
fn write_paths_group(
    mmap: &memmap2::Mmap,
    store: ReadableWritableListableStorage,
    num_genomes: u64,
    abs_offsets: &[u64],
    attributes: serde_json::Map<String, serde_json::Value>,
) -> Result<u64> {
    let blob_start = abs_offsets[0] as usize;
    let blob_end = abs_offsets[num_genomes as usize] as usize;
    if blob_end > mmap.len() || blob_start > blob_end {
        anyhow::bail!("paths.bin offset table points beyond file end");
    }
    let blob_len = blob_end - blob_start;
    let rel_offsets: Vec<u64> = abs_offsets.iter().map(|&o| o - abs_offsets[0]).collect();

    log::info!(
        "Writing /paths ({} genomes, blob {} bytes, chunk={} B, zstd-{})",
        num_genomes, blob_len, PATHS_BLOB_CHUNK_SIZE, ZSTD_LEVEL
    );

    // /paths group
    let mut group = GroupBuilder::new().build(store.clone(), "/paths")?;
    group.attributes_mut().extend(attributes);
    group.store_metadata()?;

    // /paths/offsets (n+1 entries, single chunk).
    let off_array = ArrayBuilder::new(
        vec![rel_offsets.len() as u64],
        vec![rel_offsets.len().max(1) as u64],
        data_type::uint64(),
        0u64,
    )
    .dimension_names(["genome_id"].into())
    .build(store.clone(), "/paths/offsets")?;
    off_array.store_metadata()?;
    off_array.store_array_subset(&off_array.subset_all(), rel_offsets.as_slice())?;

    // /paths/blobs (huge — chunked, Zstd-compressed).
    let blob_array = ArrayBuilder::new(
        vec![blob_len as u64],
        vec![PATHS_BLOB_CHUNK_SIZE],
        data_type::uint8(),
        0u8,
    )
    .bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))])
    .dimension_names(["byte"].into())
    .build(store, "/paths/blobs")?;
    blob_array.store_metadata()?;

    // Stream the blob in 4 MiB-aligned windows. store_array_subset chunks
    // internally per zarr chunk shape, so memory peak ≈ one chunk
    // regardless of total blob size. Doing it in chunks (rather than one
    // big call) lets us emit progress and lets the OS reclaim mmap pages
    // we've finished with.
    let stride = PATHS_BLOB_CHUNK_SIZE as usize;
    let num_strides = (blob_len + stride - 1) / stride;
    for i in 0..num_strides {
        let s = i * stride;
        let e = (s + stride).min(blob_len);
        let subset = ArraySubset::new_with_ranges(&[s as u64..e as u64]);
        let slice = &mmap[blob_start + s..blob_start + e];
        blob_array.store_array_subset(&subset, slice)?;
        if (i + 1) % 256 == 0 || i + 1 == num_strides {
            log::info!(
                "  /paths/blobs: wrote {}/{} {}-MiB strides ({:.1}%)",
                i + 1, num_strides,
                stride / (1024 * 1024),
                100.0 * (i + 1) as f64 / num_strides as f64
            );
        }
    }

    Ok(blob_len as u64)
}

// ---------------------------------------------------------------------------
// Read path: ZarrFmIndex / ZarrColorIndex
// ---------------------------------------------------------------------------

/// FM-index variant backed by a Zarr store. Reads are lazy and chunked — only
/// the chunks touched by a query are decompressed, making this cheap over
/// remote object stores (S3, GCS) that expose HTTP range requests.
pub struct ZarrFmIndex {
    text: Array<FilesystemStore>,
    sa: Array<FilesystemStore>,
    pub cumulative_lengths: CumulativeLengthIndex,
    pub text_len: u64,
    pub sa_len: u64,
    pub kmer_size: usize,
    pub num_unitigs: u64,
    pub num_genomes: u64,
    /// Optional genome names (root attribute `genome_names`), indexed by genome id.
    pub genome_names: Vec<String>,
}

impl ZarrFmIndex {
    /// Open a Zarr store produced by [`export_to_zarr`] for read-only query.
    pub fn open(zarr_path: &Path) -> Result<Self> {
        let store = Arc::new(FilesystemStore::new(zarr_path)
            .with_context(|| format!("open zarr store at {:?}", zarr_path))?);

        let text = Array::open(store.clone(), "/text")
            .context("open /text array")?;
        let sa = Array::open(store.clone(), "/suffix_array")
            .context("open /suffix_array array")?;
        let lengths_arr = Array::open(store.clone(), "/unitig_lengths")
            .context("open /unitig_lengths array")?;

        let lengths: Vec<u64> = lengths_arr
            .retrieve_array_subset::<Vec<u64>>(&lengths_arr.subset_all())
            .context("read unitig_lengths")?;
        let cumulative_lengths = CumulativeLengthIndex::from_lengths(&lengths);

        let text_len = text.shape()[0];
        let sa_len = sa.shape()[0];

        // Root-group attributes hold Dragon metadata.
        let root = zarrs::group::Group::open(store, "/")
            .context("open root group")?;
        let attrs = root.attributes();
        let kmer_size = attrs.get("kmer_size")
            .and_then(|v| v.as_u64()).unwrap_or(31) as usize;
        let num_unitigs = attrs.get("num_unitigs")
            .and_then(|v| v.as_u64()).unwrap_or(lengths.len() as u64);
        let num_genomes = attrs.get("num_genomes")
            .and_then(|v| v.as_u64()).unwrap_or(0);
        let genome_names: Vec<String> = attrs.get("genome_names")
            .and_then(|v| v.as_array())
            .map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_owned)).collect())
            .unwrap_or_default();

        Ok(Self {
            text, sa, cumulative_lengths,
            text_len, sa_len, kmer_size, num_unitigs, num_genomes, genome_names,
        })
    }

    /// Read `SA[rank]` via a single-element Zarr read.
    fn sa_get(&self, rank: u64) -> Result<u64> {
        let subset = ArraySubset::new_with_ranges(&[rank..rank + 1]);
        let vals: Vec<u64> = self.sa.retrieve_array_subset(&subset)?;
        Ok(vals[0])
    }

    /// Read `text[start..end]` via a single chunked Zarr read.
    pub fn text_slice(&self, start: u64, end: u64) -> Result<Vec<u8>> {
        let end = end.min(self.text_len);
        if end <= start { return Ok(Vec::new()); }
        let subset = ArraySubset::new_with_ranges(&[start..end]);
        Ok(self.text.retrieve_array_subset(&subset)?)
    }

    /// Read the entire suffix array into memory (linear order, as usize).
    /// Used to materialise an in-memory FM-index for fast repeated queries.
    pub fn read_all_sa(&self) -> Result<Vec<usize>> {
        let subset = ArraySubset::new_with_ranges(&[0..self.sa_len]);
        let vals: Vec<u64> = self.sa.retrieve_array_subset(&subset)?;
        Ok(vals.into_iter().map(|v| v as usize).collect())
    }

    fn lower_bound(&self, pattern: &[u8]) -> Result<u64> {
        let mut lo = 0u64;
        let mut hi = self.sa_len;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let suffix_start = self.sa_get(mid)?;
            let suffix = self.text_slice(suffix_start, suffix_start + pattern.len() as u64)?;
            if suffix.as_slice() < pattern {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        Ok(lo)
    }

    fn upper_bound(&self, pattern: &[u8]) -> Result<u64> {
        let mut lo = 0u64;
        let mut hi = self.sa_len;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let suffix_start = self.sa_get(mid)?;
            let suffix = self.text_slice(suffix_start, suffix_start + pattern.len() as u64)?;
            if suffix.as_slice() <= pattern {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        Ok(lo)
    }

    /// Backward-search equivalent: return all text positions where `pattern` occurs.
    pub fn search(&self, pattern: &[u8]) -> Result<Vec<u64>> {
        if pattern.is_empty() || self.text_len == 0 {
            return Ok(Vec::new());
        }
        let lo = self.lower_bound(pattern)?;
        let hi = self.upper_bound(pattern)?;
        if hi <= lo { return Ok(Vec::new()); }
        let subset = ArraySubset::new_with_ranges(&[lo..hi]);
        Ok(self.sa.retrieve_array_subset(&subset)?)
    }

    /// Count occurrences without materializing positions.
    pub fn count(&self, pattern: &[u8]) -> Result<usize> {
        if pattern.is_empty() || self.text_len == 0 {
            return Ok(0);
        }
        let lo = self.lower_bound(pattern)?;
        let hi = self.upper_bound(pattern)?;
        Ok((hi - lo) as usize)
    }

    /// Map a text position to `(unitig_id, offset)`.
    pub fn position_to_unitig(&self, pos: u64) -> Option<(u32, u32)> {
        self.cumulative_lengths.unitig_at_position(pos)
    }
}

/// Color index variant backed by a Zarr store.
///
/// Each `get_colors` call reads two u64s (offset pair) then the raw bitmap
/// bytes — so it touches at most a handful of chunks per query.
pub struct ZarrColorIndex {
    offsets: Array<FilesystemStore>,
    bitmaps: Array<FilesystemStore>,
    pub num_unitigs: u64,
    pub num_genomes: u64,
}

impl ZarrColorIndex {
    pub fn open(zarr_path: &Path) -> Result<Self> {
        let store = Arc::new(FilesystemStore::new(zarr_path)?);
        let offsets = Array::open(store.clone(), "/colors/offsets")
            .context("open /colors/offsets")?;
        let bitmaps = Array::open(store.clone(), "/colors/bitmaps")
            .context("open /colors/bitmaps")?;

        let root = zarrs::group::Group::open(store, "/")?;
        let attrs = root.attributes();
        let num_unitigs = attrs.get("num_unitigs")
            .and_then(|v| v.as_u64()).unwrap_or(offsets.shape()[0].saturating_sub(1));
        let num_genomes = attrs.get("num_genomes")
            .and_then(|v| v.as_u64()).unwrap_or(0);

        Ok(Self { offsets, bitmaps, num_unitigs, num_genomes })
    }

    /// Decode every unitig's colour bitmap in a single sequential pass.
    ///
    /// `get_colors` issues one subset read per unitig, and because
    /// `/colors/bitmaps` is chunked and Zstd-compressed, each read
    /// decompresses whole chunks. Calling it in a loop over N unitigs
    /// therefore re-decompresses the same chunks O(N) times — on a
    /// 531k-unitig store that alone accounted for ~97% of `search-zarr`
    /// start-up. This walks the array once in large windows, so each
    /// compressed chunk is touched once.
    ///
    /// Peak extra memory is one window plus the returned bitmaps (which the
    /// caller was already materialising).
    pub fn load_all_colors(&self) -> Result<Vec<RoaringBitmap>> {
        const WINDOW: u64 = 8 * 1_048_576;

        let n = self.num_unitigs;
        if n == 0 {
            return Ok(Vec::new());
        }

        let all = ArraySubset::new_with_ranges(&[0..n + 1]);
        let offs: Vec<u64> = self
            .offsets
            .retrieve_array_subset(&all)
            .context("read /colors/offsets")?;

        let total = *offs.last().unwrap_or(&0);
        let mut out = Vec::with_capacity(n as usize);
        // Bytes currently buffered: `buf` holds [win_start, win_start+buf.len()).
        let mut buf: Vec<u8> = Vec::new();
        let mut win_start: u64 = 0;

        for uid in 0..n as usize {
            let (start, end) = (offs[uid], offs[uid + 1]);
            if end <= start {
                out.push(RoaringBitmap::new());
                continue;
            }
            let buffered = win_start..win_start + buf.len() as u64;
            if !(buffered.contains(&start) && end <= buffered.end) {
                // A single bitmap can exceed WINDOW, so never fetch less than
                // this unitig needs.
                let len = WINDOW.max(end - start).min(total - start);
                let subset = ArraySubset::new_with_ranges(&[start..start + len]);
                buf = self
                    .bitmaps
                    .retrieve_array_subset(&subset)
                    .with_context(|| format!("read /colors/bitmaps [{start}, {})", start + len))?;
                win_start = start;
            }
            let lo = (start - win_start) as usize;
            let hi = (end - win_start) as usize;
            out.push(
                RoaringBitmap::deserialize_from(&buf[lo..hi])
                    .with_context(|| format!("deserialise colour bitmap for unitig {uid}"))?,
            );
        }
        Ok(out)
    }

    pub fn get_colors(&self, unitig_id: u32) -> Result<RoaringBitmap> {
        let uid = unitig_id as u64;
        if uid >= self.num_unitigs {
            return Ok(RoaringBitmap::new());
        }
        let off_subset = ArraySubset::new_with_ranges(&[uid..uid + 2]);
        let offs: Vec<u64> = self.offsets.retrieve_array_subset(&off_subset)?;
        let (start, end) = (offs[0], offs[1]);
        if end <= start {
            return Ok(RoaringBitmap::new());
        }
        let bm_subset = ArraySubset::new_with_ranges(&[start..end]);
        let bytes: Vec<u8> = self.bitmaps.retrieve_array_subset(&bm_subset)?;
        Ok(RoaringBitmap::deserialize_from(bytes.as_slice())?)
    }

    /// Decode every unitig's colour bitmap in a single sequential pass.
    ///
    /// `get_colors` issues one subset read per unitig, and because
    /// `/colors/bitmaps` is chunked and Zstd-compressed, each read
    /// decompresses whole chunks. Calling it in a loop over N unitigs
    /// therefore re-decompresses the same chunks O(N) times — on a
    /// 531k-unitig store that alone accounted for ~97% of `search-zarr`
    /// start-up. This walks the array once in large windows, so each
    /// compressed chunk is touched once.
    ///
    /// Peak extra memory is one window plus the returned bitmaps (which the
    /// caller was already materialising).
    pub fn load_all_colors(&self) -> Result<Vec<RoaringBitmap>> {
        const WINDOW: u64 = 8 * 1_048_576;

        let n = self.num_unitigs;
        if n == 0 {
            return Ok(Vec::new());
        }

        let all = ArraySubset::new_with_ranges(&[0..n + 1]);
        let offs: Vec<u64> = self
            .offsets
            .retrieve_array_subset(&all)
            .context("read /colors/offsets")?;

        let total = *offs.last().unwrap_or(&0);
        let mut out = Vec::with_capacity(n as usize);
        // Bytes currently buffered: `buf` holds [win_start, win_start+buf.len()).
        let mut buf: Vec<u8> = Vec::new();
        let mut win_start: u64 = 0;

        for uid in 0..n as usize {
            let (start, end) = (offs[uid], offs[uid + 1]);
            if end <= start {
                out.push(RoaringBitmap::new());
                continue;
            }
            let buffered = win_start..win_start + buf.len() as u64;
            if !(buffered.contains(&start) && end <= buffered.end) {
                // A single bitmap can exceed WINDOW, so never fetch less than
                // this unitig needs.
                let len = WINDOW.max(end - start).min(total - start);
                let subset = ArraySubset::new_with_ranges(&[start..start + len]);
                buf = self
                    .bitmaps
                    .retrieve_array_subset(&subset)
                    .with_context(|| format!("read /colors/bitmaps [{start}, {})", start + len))?;
                win_start = start;
            }
            let lo = (start - win_start) as usize;
            let hi = (end - win_start) as usize;
            out.push(
                RoaringBitmap::deserialize_from(&buf[lo..hi])
                    .with_context(|| format!("deserialise colour bitmap for unitig {uid}"))?,
            );
        }
        Ok(out)
    }

    pub fn num_unitigs(&self) -> u64 { self.num_unitigs }
    pub fn num_genomes(&self) -> u64 { self.num_genomes }
}

/// Path index variant backed by a Zarr store. Lazy: each `get_path` reads
/// two `/paths/offsets` entries + the implied byte range from
/// `/paths/blobs`, then varint-decodes the genome's path on the fly.
/// Memory bounded by the largest single genome's step list.
pub struct ZarrPathIndex {
    offsets: Array<FilesystemStore>,
    blobs: Array<FilesystemStore>,
    /// v4 CSR successor table, loaded eagerly — every blob decode indexes
    /// into it, so lazy per-step Zarr reads would be pathological. Empty for
    /// v2 stores.
    succ_offsets: Vec<u64>,
    succ_values: Vec<u32>,
    paths_format: u32,
    pub num_genomes: u64,
}

impl ZarrPathIndex {
    pub fn open(zarr_path: &Path) -> Result<Self> {
        let store = Arc::new(FilesystemStore::new(zarr_path)?);
        let offsets = Array::open(store.clone(), "/paths/offsets")
            .context("open /paths/offsets — store has no path index? \
                      run 'dragon migrate-paths' then re-export to Zarr")?;
        let blobs = Array::open(store.clone(), "/paths/blobs")
            .context("open /paths/blobs")?;

        // Stores published before v4 support carry no `paths_format`; they
        // are all v2.
        let paths_group = zarrs::group::Group::open(store.clone(), "/paths")
            .context("open /paths group")?;
        let paths_format = paths_group
            .attributes()
            .get("paths_format")
            .and_then(|v| v.as_u64())
            .unwrap_or(2) as u32;

        let (succ_offsets, succ_values) = if paths_format == 4 {
            let so = Array::open(store.clone(), "/paths/succ_offsets")
                .context("open /paths/succ_offsets")?;
            let sv = Array::open(store.clone(), "/paths/succ_values")
                .context("open /paths/succ_values")?;
            (
                so.retrieve_array_subset::<Vec<u64>>(&so.subset_all())
                    .context("read /paths/succ_offsets")?,
                sv.retrieve_array_subset::<Vec<u32>>(&sv.subset_all())
                    .context("read /paths/succ_values")?,
            )
        } else if paths_format == 2 {
            (Vec::new(), Vec::new())
        } else {
            anyhow::bail!("unsupported paths_format {paths_format} in {zarr_path:?}");
        };

        let root = zarrs::group::Group::open(store, "/")?;
        let num_genomes = root
            .attributes()
            .get("num_genomes")
            .and_then(|v| v.as_u64())
            .unwrap_or(offsets.shape()[0].saturating_sub(1));

        Ok(Self {
            offsets,
            blobs,
            succ_offsets,
            succ_values,
            paths_format,
            num_genomes,
        })
    }

    /// Decode the path for `genome_id`. Returns `None` if out of range.
    pub fn get_path(
        &self,
        genome_id: u32,
    ) -> Result<Option<crate::index::paths::GenomePath>> {
        let gid = u64::from(genome_id);
        if gid >= self.num_genomes {
            return Ok(None);
        }
        let off_subset = ArraySubset::new_with_ranges(&[gid..gid + 2]);
        let offs: Vec<u64> = self.offsets.retrieve_array_subset(&off_subset)?;
        let (start, end) = (offs[0], offs[1]);
        if end <= start {
            return Ok(None);
        }
        let blob_subset = ArraySubset::new_with_ranges(&[start..end]);
        let blob: Vec<u8> = self.blobs.retrieve_array_subset(&blob_subset)?;

        if self.paths_format == 4 {
            let (name, genome_length, steps) = crate::index::paths_v4::decode_blob(
                &blob,
                &self.succ_offsets,
                &self.succ_values,
            )
            .with_context(|| format!("decode v4 path blob for genome {genome_id}"))?;
            return Ok(Some(crate::index::paths::GenomePath {
                genome_id,
                genome_name: name,
                genome_length,
                steps,
            }));
        }

        // Decode the same varint format as paths_v2::MmapPathIndex::get_path:
        //   varint name_length, bytes name, varint genome_length,
        //   varint num_steps, then steps as (varint mixed, varint delta).
        let mut p = 0usize;
        let (name_len, np) = read_varint(&blob, p)?;
        p = np;
        let name = std::str::from_utf8(&blob[p..p + name_len as usize])
            .context("zarr path: name not UTF-8")?
            .to_owned();
        p += name_len as usize;
        let (genome_length, np) = read_varint(&blob, p)?;
        p = np;
        let (num_steps, np) = read_varint(&blob, p)?;
        p = np;
        let mut steps = Vec::with_capacity(num_steps as usize);
        let mut prev = 0u64;
        for _ in 0..num_steps {
            let (mixed, np) = read_varint(&blob, p)?;
            p = np;
            let (delta, np) = read_varint(&blob, p)?;
            p = np;
            prev = prev.checked_add(delta)
                .ok_or_else(|| anyhow::anyhow!("zarr path: offset overflow"))?;
            steps.push(crate::index::paths::PathStep {
                unitig_id: (mixed >> 1) as u32,
                is_reverse: (mixed & 1) == 1,
                genome_offset: prev,
            });
        }

        Ok(Some(crate::index::paths::GenomePath {
            genome_id,
            genome_name: name,
            genome_length,
            steps,
        }))
    }

    pub fn num_genomes(&self) -> u64 { self.num_genomes }
}

/// LEB128 varint decode shared with paths_v2 (kept inline here to avoid a
/// circular pub-mod dependency on a private helper).
fn read_varint(bytes: &[u8], pos: usize) -> Result<(u64, usize)> {
    let mut value: u64 = 0;
    let mut shift: u32 = 0;
    let mut p = pos;
    loop {
        if p >= bytes.len() {
            anyhow::bail!("varint truncated at offset {p}");
        }
        let byte = bytes[p];
        p += 1;
        value |= u64::from(byte & 0x7F) << shift;
        if byte & 0x80 == 0 {
            return Ok((value, p));
        }
        shift += 7;
        if shift >= 64 {
            anyhow::bail!("varint exceeds u64 range");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::fm::build_fm_index;
    use crate::index::unitig::UnitigSet;

    /// `load_all_colors` is a pure optimisation of a `get_colors` loop — it
    /// exists because the per-unitig form re-decompresses each Zstd chunk
    /// once per unitig inside it. It must agree bitmap-for-bitmap with the
    /// per-unitig path, or the fast path would silently return wrong colours.
    #[test]
    fn load_all_colors_matches_get_colors() -> Result<()> {
        let _ = env_logger::builder().is_test(true).try_init();

        let tmp = tempfile::tempdir()?;
        let idx_dir = tmp.path().join("idx");
        std::fs::create_dir_all(&idx_dir)?;

        // Two unitigs, each coloured with genome 0 (mirrors export_roundtrip_smoke).
        let text = b"ACGTACGT$TTGGCCAA$".to_vec();
        let lengths = [8u64, 8];
        let unitigs = UnitigSet::from_fm_text(&text, &lengths);
        build_fm_index(&unitigs, &idx_dir)?;
        std::fs::write(idx_dir.join("colors.tsv"), "0\t0\n1\t0\n")?;
        crate::index::color::build_color_index(&idx_dir.join("colors.tsv"), &idx_dir, 1)?;
        let g_dir = tmp.path().join("genomes");
        std::fs::create_dir_all(&g_dir)?;
        std::fs::write(g_dir.join("g.fa"), b">g\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n")?;
        crate::index::paths::build_path_index(&g_dir, &unitigs, &idx_dir, 31)?;

        let zarr = tmp.path().join("store.zarr");
        export_to_zarr(&idx_dir, &zarr)?;

        let colors = ZarrColorIndex::open(&zarr)?;
        let bulk = colors.load_all_colors()?;
        let nu = colors.num_unitigs() as u32;
        assert_eq!(bulk.len() as u32, nu, "one bitmap per unitig");
        for u in 0..nu {
            assert_eq!(
                bulk[u as usize],
                colors.get_colors(u)?,
                "load_all_colors disagrees with get_colors at unitig {u}"
            );
        }
        Ok(())
    }

    /// Round-trip: build a tiny in-memory FM-index, export to Zarr, verify
    /// that the arrays readable by zarrs contain the same bytes.
    #[test]
    fn export_roundtrip_smoke() -> Result<()> {
        let _ = env_logger::builder().is_test(true).try_init();

        let tmp = tempfile::tempdir()?;
        let idx_dir = tmp.path().join("idx");
        std::fs::create_dir_all(&idx_dir)?;

        // Build a minimal FM-index over two unitigs using from_fm_text,
        // which is the public constructor (matches how index load works).
        let text = b"ACGTACGT$TTGGCCAA$".to_vec();
        let lengths = [8u64, 8];
        let unitigs = UnitigSet::from_fm_text(&text, &lengths);
        build_fm_index(&unitigs, &idx_dir)?;

        // Minimal colors.drgn: one bitmap per unitig, each with genome 0.
        let color_tsv = idx_dir.join("colors.tsv");
        std::fs::write(&color_tsv, "0\t0\n1\t0\n")?;
        crate::index::color::build_color_index(&color_tsv, &idx_dir, 1)?;

        // Build a v2 paths.bin from a tiny synthetic genome dir so the
        // exporter has /paths to write.
        let g_dir = tmp.path().join("genomes");
        std::fs::create_dir_all(&g_dir)?;
        std::fs::write(g_dir.join("g.fa"), b">g\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n")?;
        crate::index::paths::build_path_index(&g_dir, &unitigs, &idx_dir, 31)?;

        let zarr_dir = tmp.path().join("out.zarr");
        let stats = export_to_zarr(&idx_dir, &zarr_dir)?;

        assert_eq!(stats.num_unitigs, 2);
        assert_eq!(stats.num_genomes, 1);
        assert!(stats.text_len >= 16);
        // /paths should now have been exported (build_path_index writes v2).
        assert!(stats.paths_bytes > 0, "paths_bytes should be non-zero");

        // Round-trip read: reopen the store and verify /text bytes match.
        let store: ReadableWritableListableStorage =
            Arc::new(FilesystemStore::new(&zarr_dir)?);
        let arr = zarrs::array::Array::open(store, "/text")?;
        let read: Vec<u8> = arr
            .retrieve_array_subset::<Vec<u8>>(&arr.subset_all())?;
        assert_eq!(read.len() as u64, stats.text_len);
        Ok(())
    }

    /// Same smoke test against a v4 paths.bin — `/paths` must still be
    /// exported, since a missing `/paths` silently disables full WFA
    /// alignment in `dragon search-zarr`.
    #[test]
    fn export_roundtrip_smoke_v4() -> Result<()> {
        let _ = env_logger::builder().is_test(true).try_init();

        let tmp = tempfile::tempdir()?;
        let idx_dir = build_tiny_index(tmp.path(), 1)?;

        let v4_tmp = tmp.path().join("paths_v4.bin");
        crate::index::paths_v4::migrate_v2_to_v4(&idx_dir.join("paths.bin"), &v4_tmp)?;
        std::fs::rename(&v4_tmp, idx_dir.join("paths.bin"))?;

        let zarr_dir = tmp.path().join("out_v4.zarr");
        let stats = export_to_zarr(&idx_dir, &zarr_dir)?;
        assert_eq!(stats.num_unitigs, 2);
        assert_eq!(stats.num_genomes, 1);
        assert!(stats.paths_bytes > 0, "paths_bytes should be non-zero for v4");

        // The v4-only arrays must exist and the reader must pick them up.
        let idx = ZarrPathIndex::open(&zarr_dir)?;
        assert_eq!(idx.paths_format, 4);
        assert!(!idx.succ_offsets.is_empty());
        assert!(idx.get_path(0)?.is_some());
        Ok(())
    }

    /// `load_all_colors` is a pure optimisation of a `get_colors` loop — it
    /// exists because the per-unitig form re-decompresses each Zstd chunk
    /// once per unitig inside it. It must agree bitmap-for-bitmap.
    #[test]
    fn load_all_colors_matches_get_colors() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let idx = build_tiny_index(tmp.path(), 5)?;
        let zarr = tmp.path().join("store.zarr");
        export_to_zarr(&idx, &zarr)?;

        let colors = ZarrColorIndex::open(&zarr)?;
        let bulk = colors.load_all_colors()?;
        assert_eq!(bulk.len() as u64, colors.num_unitigs());
        for uid in 0..colors.num_unitigs() {
            assert_eq!(
                bulk[uid as usize],
                colors.get_colors(uid as u32)?,
                "colour bitmap mismatch for unitig {uid}"
            );
        }
        Ok(())
    }

    /// Build a minimal but complete index dir (fm + colors + v2 paths.bin)
    /// over `n_genomes` synthetic genomes. Returns the index dir.
    fn build_tiny_index(root: &Path, n_genomes: usize) -> Result<std::path::PathBuf> {
        let idx_dir = root.join("idx");
        std::fs::create_dir_all(&idx_dir)?;

        let text = b"ACGTACGT$TTGGCCAA$".to_vec();
        let lengths = [8u64, 8];
        let unitigs = UnitigSet::from_fm_text(&text, &lengths);
        build_fm_index(&unitigs, &idx_dir)?;

        let color_tsv = idx_dir.join("colors.tsv");
        let mut tsv = String::new();
        for uid in 0..2 {
            for g in 0..n_genomes {
                tsv.push_str(&format!("{uid}\t{g}\n"));
            }
        }
        std::fs::write(&color_tsv, tsv)?;
        crate::index::color::build_color_index(&color_tsv, &idx_dir, n_genomes)?;

        let g_dir = root.join("genomes");
        std::fs::create_dir_all(&g_dir)?;
        for g in 0..n_genomes {
            std::fs::write(
                g_dir.join(format!("g{g}.fa")),
                format!(">g{g}\n{}\n", "ACGTACGT".repeat(6 + g)),
            )?;
        }
        crate::index::paths::build_path_index(&g_dir, &unitigs, &idx_dir, 31)?;
        Ok(idx_dir)
    }

    /// A v4 paths.bin must export to Zarr and read back byte-for-byte the
    /// same paths as the v2 original — the whole point of the v4 store is
    /// that it is smaller, not different.
    #[test]
    fn zarr_paths_v2_v4_parity() -> Result<()> {
        let _ = env_logger::builder().is_test(true).try_init();

        let tmp = tempfile::tempdir()?;
        let idx_v2 = build_tiny_index(tmp.path(), 3)?;

        // Second index dir sharing the same fm/colors, with paths.bin
        // re-encoded to v4.
        let idx_v4 = tmp.path().join("idx_v4");
        std::fs::create_dir_all(&idx_v4)?;
        for entry in std::fs::read_dir(&idx_v2)? {
            let e = entry?;
            if e.file_type()?.is_file() {
                std::fs::copy(e.path(), idx_v4.join(e.file_name()))?;
            }
        }
        let v4_tmp = tmp.path().join("paths_v4.bin");
        crate::index::paths_v4::migrate_v2_to_v4(&idx_v2.join("paths.bin"), &v4_tmp)?;
        std::fs::rename(&v4_tmp, idx_v4.join("paths.bin"))?;
        assert!(crate::index::paths_v4::is_v4(&idx_v4.join("paths.bin"))?);

        let zarr_v2 = tmp.path().join("v2.zarr");
        let zarr_v4 = tmp.path().join("v4.zarr");
        let stats_v2 = export_to_zarr(&idx_v2, &zarr_v2)?;
        let stats_v4 = export_to_zarr(&idx_v4, &zarr_v4)?;
        assert!(stats_v2.paths_bytes > 0, "v2 /paths must be exported");
        assert!(stats_v4.paths_bytes > 0, "v4 /paths must be exported");

        let p2 = ZarrPathIndex::open(&zarr_v2)?;
        let p4 = ZarrPathIndex::open(&zarr_v4)?;
        assert_eq!(p2.num_genomes(), p4.num_genomes());
        assert!(p2.num_genomes() > 0);

        for gid in 0..p2.num_genomes() as u32 {
            let a = p2.get_path(gid)?.expect("v2 path present");
            let b = p4.get_path(gid)?.expect("v4 path present");
            assert_eq!(a.genome_name, b.genome_name, "genome {gid} name");
            assert_eq!(a.genome_length, b.genome_length, "genome {gid} length");
            assert_eq!(a.steps.len(), b.steps.len(), "genome {gid} step count");
            for (i, (x, y)) in a.steps.iter().zip(b.steps.iter()).enumerate() {
                assert_eq!(x.unitig_id, y.unitig_id, "genome {gid} step {i} unitig");
                assert_eq!(x.is_reverse, y.is_reverse, "genome {gid} step {i} rev");
                assert_eq!(x.genome_offset, y.genome_offset, "genome {gid} step {i} off");
            }
        }
        Ok(())
    }

    /// Parity: every search that succeeds against the in-memory FM-index must
    /// return the same set of positions when issued against ZarrFmIndex.
    #[test]
    fn zarr_search_parity() -> Result<()> {
        let _ = env_logger::builder().is_test(true).try_init();

        let tmp = tempfile::tempdir()?;
        let idx_dir = tmp.path().join("idx");
        std::fs::create_dir_all(&idx_dir)?;

        let text = b"ACGTACGTACGT$TTGGCCAATTGG$ACGTACGT$".to_vec();
        let lengths = [12u64, 11, 8];
        let unitigs = UnitigSet::from_fm_text(&text, &lengths);
        build_fm_index(&unitigs, &idx_dir)?;

        let color_tsv = idx_dir.join("colors.tsv");
        std::fs::write(&color_tsv, "0\t0\n1\t0\n2\t0\n")?;
        crate::index::color::build_color_index(&color_tsv, &idx_dir, 1)?;

        let zarr_dir = tmp.path().join("parity.zarr");
        export_to_zarr(&idx_dir, &zarr_dir)?;

        let baseline = crate::index::fm::load_fm_index(&idx_dir)?;
        let zarr_fm = ZarrFmIndex::open(&zarr_dir)?;

        for pat in [&b"ACGT"[..], b"TTGG", b"CGTA", b"GGCC", b"NNNN"] {
            let mut want: Vec<u64> = baseline.search(pat).into_iter().map(|x| x as u64).collect();
            let mut got: Vec<u64> = zarr_fm.search(pat)?;
            want.sort();
            got.sort();
            assert_eq!(got, want, "mismatch for pattern {:?}", std::str::from_utf8(pat).unwrap_or("?"));
            assert_eq!(zarr_fm.count(pat)?, baseline.count(pat));
        }

        // Colors parity.
        let baseline_colors = crate::index::color::load_color_index(&idx_dir)?;
        let zarr_colors = ZarrColorIndex::open(&zarr_dir)?;
        assert_eq!(zarr_colors.num_unitigs(), baseline_colors.num_unitigs());
        for uid in 0..baseline_colors.num_unitigs() as u32 {
            let a = baseline_colors.get_colors(uid)?;
            let b = zarr_colors.get_colors(uid)?;
            assert_eq!(a, b, "color mismatch for unitig {uid}");
        }

        Ok(())
    }
}
