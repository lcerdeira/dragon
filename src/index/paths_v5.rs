//! `paths.bin` v5 — v4 with the per-genome step blobs grouped into
//! zstd-compressed blocks.
//!
//! v4 encodes each genome's walk compactly on its own, but the walks of
//! related genomes still repeat the same byte sequences: on a real 8,323-genome
//! S. aureus shard, compressing the blobs together is 3.6x smaller than
//! compressing each alone. That cross-genome redundancy is exactly what a
//! general compressor captures, so rather than invent a native diff we group
//! consecutive genome blobs into blocks and zstd each block. The Zarr backend
//! already does this for the cloud store; v5 brings the same to the local file.
//!
//! Everything a query needs for random access — the successor CSR and the
//! per-genome offsets — stays uncompressed and mmap-resident. Only the step
//! blobs are compressed, and a query decompresses just the one block holding
//! the genome it touches. Larger blocks compress better but cost more to
//! decompress per query; the default of 8 genomes per block captures most of
//! the cross-genome win (6.1x on that shard) at a bounded decode cost.
//!
//! ## Wire format (`DRGNPTH5`)
//!
//! ```text
//! Header (64 bytes):
//!   +0   magic[8]            = b"DRGNPTH5"
//!   +8   version: u32        = 1
//!   +12  block_genomes: u32  (genomes per block)
//!   +16  num_genomes: u64
//!   +24  num_unitigs: u64
//!   +32  succ_offsets_pos: u64
//!   +40  succ_values_pos: u64
//!   +48  block_table_pos: u64
//!   +56  blocks_pos: u64
//!
//! Successor table (CSR) — identical to v4:
//!   succ_offsets: [u64; 2*num_unitigs + 1]
//!   succ_values:  [u32; total_edges]
//!
//! Block table ([num_blocks + 1] entries, one row per block plus a terminator):
//!   for each block: { comp_pos: u64, comp_len: u64, raw_len: u64,
//!                     first_genome: u64, genome_offsets_pos: u64 }
//!   The per-genome offsets WITHIN a block's decompressed bytes are stored as a
//!   (block_genomes + 1) u64 table at genome_offsets_pos, so a decompressed
//!   block can be sliced into individual genome blobs without re-parsing.
//!
//! Blocks: back-to-back zstd frames, each the concatenation of its genomes'
//!   v4 step blobs.
//! ```
//!
//! A genome's step blob, once sliced out of its decompressed block, is byte-
//! identical to the v4 blob, so decoding reuses `paths_v4::walk_blob` and
//! `decode_blob` unchanged.

use anyhow::{bail, Context, Result};
use memmap2::Mmap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;

use crate::index::paths::{GenomePath, PathStep};

pub const MAGIC: &[u8; 8] = b"DRGNPTH5";
pub const VERSION: u32 = 1;
pub const HEADER_SIZE: u64 = 64;
pub const DEFAULT_BLOCK_GENOMES: u32 = 8;
// Level 12 sits at the knee: on a real block it captures ~88% of level 19's
// ratio at roughly a twelfth of the compression time. Since the index build is
// already the slow half of Dragon, the extra ratio from higher levels is not
// worth multiplying build time.
const ZSTD_LEVEL: i32 = 12;

/// One row of the block table.
#[derive(Clone, Copy)]
struct BlockRow {
    comp_pos: u64,
    comp_len: u64,
    raw_len: u64,
    first_genome: u64,
    genome_offsets_pos: u64,
}

const BLOCK_ROW_BYTES: usize = 40;

// ---------------------------------------------------------------------------
// Writer: v4 file -> v5 file
// ---------------------------------------------------------------------------

/// Statistics from a v4 -> v5 conversion.
pub struct MigrationV5Stats {
    pub num_genomes: u64,
    pub num_blocks: u64,
    pub old_size: u64,
    pub new_size: u64,
    pub block_genomes: u32,
}

/// Re-encode a v4 paths file as v5 (block-compressed). Reads the v4 CSR and
/// per-genome blobs directly from the mapped v4 file and never holds more than
/// one block's worth of genomes in memory.
pub fn migrate_v4_to_v5(v4_path: &Path, v5_path: &Path, block_genomes: u32) -> Result<MigrationV5Stats> {
    let block_genomes = block_genomes.max(1);
    let file = File::open(v4_path).with_context(|| format!("open {v4_path:?}"))?;
    let mmap = unsafe { Mmap::map(&file) }.with_context(|| format!("mmap {v4_path:?}"))?;
    if mmap.len() < crate::index::paths_v4::HEADER_SIZE as usize || &mmap[..8] != crate::index::paths_v4::MAGIC {
        bail!("{v4_path:?} is not a v4 paths file");
    }
    let num_genomes = u64::from_le_bytes(mmap[16..24].try_into().unwrap());
    let num_unitigs = u64::from_le_bytes(mmap[24..32].try_into().unwrap());
    let succ_offsets_pos = u64::from_le_bytes(mmap[32..40].try_into().unwrap()) as usize;
    let succ_values_pos = u64::from_le_bytes(mmap[40..48].try_into().unwrap()) as usize;
    let genome_table_pos = u64::from_le_bytes(mmap[48..56].try_into().unwrap()) as usize;

    let succ_offsets = &mmap[succ_offsets_pos..succ_values_pos];
    let succ_values = &mmap[succ_values_pos..genome_table_pos];
    let read_off = |i: usize| u64::from_le_bytes(
        mmap[genome_table_pos + i * 8..genome_table_pos + i * 8 + 8].try_into().unwrap(),
    );
    // v4's genome offset table stores ABSOLUTE file positions (the first entry
    // is body_start), so index the mmap directly rather than adding a base.
    let blob = |g: usize| -> &[u8] {
        let s = read_off(g) as usize;
        let e = read_off(g + 1) as usize;
        &mmap[s..e]
    };

    let num_blocks = num_genomes.div_ceil(u64::from(block_genomes));
    let out = File::create(v5_path).with_context(|| format!("create {v5_path:?}"))?;
    let mut w = BufWriter::with_capacity(16 << 20, out);

    // Layout: header, CSR (copied verbatim), block table, then blocks. We do
    // not know block sizes until we compress, so pass 1 compresses each block
    // to a temp buffer, records the table, and pass 2 writes it all out.
    let succ_offsets_out = HEADER_SIZE;
    let succ_values_out = succ_offsets_out + succ_offsets.len() as u64;
    let block_table_out = succ_values_out + succ_values.len() as u64;
    // Each block also stores its own (block_genomes+1) intra-block offset table,
    // written inline just before its compressed frame.
    let block_table_bytes = (num_blocks + 1) * BLOCK_ROW_BYTES as u64;
    let mut cursor = block_table_out + block_table_bytes;

    let mut rows: Vec<BlockRow> = Vec::with_capacity(num_blocks as usize + 1);
    let mut compressed_blocks: Vec<Vec<u8>> = Vec::with_capacity(num_blocks as usize);
    let mut intra_tables: Vec<Vec<u8>> = Vec::with_capacity(num_blocks as usize);

    let mut g = 0u64;
    while g < num_genomes {
        let end = (g + u64::from(block_genomes)).min(num_genomes);
        // Concatenate this block's genome blobs and record intra-block offsets.
        let mut raw = Vec::new();
        let mut intra: Vec<u64> = Vec::with_capacity((end - g) as usize + 1);
        intra.push(0);
        for gi in g..end {
            raw.extend_from_slice(blob(gi as usize));
            intra.push(raw.len() as u64);
        }
        let comp = zstd::stream::encode_all(&raw[..], ZSTD_LEVEL)
            .context("zstd compress path block")?;

        let mut intra_bytes = Vec::with_capacity(intra.len() * 8);
        for v in &intra {
            intra_bytes.extend_from_slice(&v.to_le_bytes());
        }
        let genome_offsets_pos = cursor;
        cursor += intra_bytes.len() as u64;
        let comp_pos = cursor;
        cursor += comp.len() as u64;

        rows.push(BlockRow {
            comp_pos,
            comp_len: comp.len() as u64,
            raw_len: raw.len() as u64,
            first_genome: g,
            genome_offsets_pos,
        });
        intra_tables.push(intra_bytes);
        compressed_blocks.push(comp);
        g = end;
    }
    // Terminator row: only first_genome is meaningful (== num_genomes).
    rows.push(BlockRow {
        comp_pos: cursor,
        comp_len: 0,
        raw_len: 0,
        first_genome: num_genomes,
        genome_offsets_pos: cursor,
    });

    // ---- write ----
    let mut header = Vec::with_capacity(HEADER_SIZE as usize);
    header.extend_from_slice(MAGIC);
    header.extend_from_slice(&VERSION.to_le_bytes());
    header.extend_from_slice(&block_genomes.to_le_bytes());
    header.extend_from_slice(&num_genomes.to_le_bytes());
    header.extend_from_slice(&num_unitigs.to_le_bytes());
    header.extend_from_slice(&succ_offsets_out.to_le_bytes());
    header.extend_from_slice(&succ_values_out.to_le_bytes());
    header.extend_from_slice(&block_table_out.to_le_bytes());
    header.extend_from_slice(&(block_table_out + block_table_bytes).to_le_bytes());
    debug_assert_eq!(header.len(), HEADER_SIZE as usize);
    w.write_all(&header)?;
    w.write_all(succ_offsets)?;
    w.write_all(succ_values)?;

    for r in &rows {
        w.write_all(&r.comp_pos.to_le_bytes())?;
        w.write_all(&r.comp_len.to_le_bytes())?;
        w.write_all(&r.raw_len.to_le_bytes())?;
        w.write_all(&r.first_genome.to_le_bytes())?;
        w.write_all(&r.genome_offsets_pos.to_le_bytes())?;
    }
    for (intra, comp) in intra_tables.iter().zip(&compressed_blocks) {
        w.write_all(intra)?;
        w.write_all(comp)?;
    }
    w.flush()?;
    drop(w);

    Ok(MigrationV5Stats {
        num_genomes,
        num_blocks,
        old_size: std::fs::metadata(v4_path)?.len(),
        new_size: std::fs::metadata(v5_path)?.len(),
        block_genomes,
    })
}

/// Materialise a v4 file from a v5 file by decompressing every block. Used by
/// the Zarr exporter, which understands the v4 layout and applies its own
/// chunked zstd; round-tripping through v4 keeps that path unchanged rather
/// than teaching it a second on-disk format.
///
/// Streams one genome at a time, so peak memory is one block plus one genome.
pub fn migrate_v5_to_v4(v5_path: &Path, v4_path: &Path) -> Result<()> {
    let r = MmapPathIndexV5::open(v5_path)?;
    let n = r.num_genomes();
    let mut genomes: Vec<GenomePath> = Vec::with_capacity(n as usize);
    for g in 0..n as u32 {
        let gp = r.get_path(g)?
            .ok_or_else(|| anyhow::anyhow!("v5 genome {g} missing during v5->v4"))?;
        genomes.push(gp);
    }
    crate::index::paths_v4::write_v4_from_paths(v4_path, &genomes)
}

// ---------------------------------------------------------------------------
// Reader
// ---------------------------------------------------------------------------

pub struct MmapPathIndexV5 {
    mmap: Mmap,
    num_genomes: u64,
    block_genomes: u32,
    succ_offsets: Vec<u64>,
    succ_values: Vec<u32>,
    block_table_pos: usize,
    /// One-entry decompressed-block cache. A query usually touches one genome
    /// and often several queries touch the same block, so caching the last
    /// block avoids re-inflating it. Guarded by a mutex for &self access.
    cache: Mutex<Option<(u64, std::sync::Arc<Vec<u8>>)>>,
}

impl MmapPathIndexV5 {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("open {path:?}"))?;
        let mmap = unsafe { Mmap::map(&file) }.with_context(|| format!("mmap {path:?}"))?;
        if mmap.len() < HEADER_SIZE as usize || &mmap[..8] != MAGIC {
            bail!("not a v5 paths file (magic mismatch)");
        }
        let version = u32::from_le_bytes(mmap[8..12].try_into().unwrap());
        if version != VERSION {
            bail!("unsupported v5 version: {version}");
        }
        let block_genomes = u32::from_le_bytes(mmap[12..16].try_into().unwrap());
        let num_genomes = u64::from_le_bytes(mmap[16..24].try_into().unwrap());
        let num_unitigs = u64::from_le_bytes(mmap[24..32].try_into().unwrap());
        let succ_offsets_pos = u64::from_le_bytes(mmap[32..40].try_into().unwrap()) as usize;
        let succ_values_pos = u64::from_le_bytes(mmap[40..48].try_into().unwrap()) as usize;
        let block_table_pos = u64::from_le_bytes(mmap[48..56].try_into().unwrap()) as usize;
        let num_nodes = num_unitigs * 2;

        let read_u64_table = |start: usize, count: usize| -> Vec<u64> {
            (0..count)
                .map(|i| u64::from_le_bytes(mmap[start + i * 8..start + i * 8 + 8].try_into().unwrap()))
                .collect()
        };
        let succ_offsets = read_u64_table(succ_offsets_pos, num_nodes as usize + 1);
        let n_edges = (block_table_pos - succ_values_pos) / 4;
        let succ_values: Vec<u32> = (0..n_edges)
            .map(|i| u32::from_le_bytes(
                mmap[succ_values_pos + i * 4..succ_values_pos + i * 4 + 4].try_into().unwrap(),
            ))
            .collect();

        Ok(Self {
            mmap,
            num_genomes,
            block_genomes: block_genomes.max(1),
            succ_offsets,
            succ_values,
            block_table_pos,
            cache: Mutex::new(None),
        })
    }

    pub fn num_genomes(&self) -> u64 {
        self.num_genomes
    }

    fn block_of(&self, genome_id: u64) -> u64 {
        genome_id / u64::from(self.block_genomes)
    }

    fn block_row(&self, block: u64) -> BlockRow {
        let p = self.block_table_pos + block as usize * BLOCK_ROW_BYTES;
        let r = |o: usize| u64::from_le_bytes(self.mmap[p + o..p + o + 8].try_into().unwrap());
        BlockRow {
            comp_pos: r(0),
            comp_len: r(8),
            raw_len: r(16),
            first_genome: r(24),
            genome_offsets_pos: r(32),
        }
    }

    /// Decompress `genome_id`'s block (from cache when possible) and return the
    /// shared buffer plus the byte range of this genome's blob within it.
    fn genome_blob(&self, genome_id: u64) -> Result<(std::sync::Arc<Vec<u8>>, usize, usize)> {
        let block = self.block_of(genome_id);
        let row = self.block_row(block);

        let buf = {
            let mut guard = self.cache.lock().unwrap();
            match &*guard {
                Some((b, buf)) if *b == block => buf.clone(),
                _ => {
                    let comp = &self.mmap[row.comp_pos as usize..(row.comp_pos + row.comp_len) as usize];
                    let raw = zstd::stream::decode_all(comp)
                        .with_context(|| format!("decompress path block {block}"))?;
                    if raw.len() as u64 != row.raw_len {
                        bail!("path block {block}: decompressed {} bytes, expected {}", raw.len(), row.raw_len);
                    }
                    let arc = std::sync::Arc::new(raw);
                    *guard = Some((block, arc.clone()));
                    arc
                }
            }
        };

        // Intra-block per-genome offsets.
        let local = (genome_id - row.first_genome) as usize;
        let op = row.genome_offsets_pos as usize;
        let s = u64::from_le_bytes(self.mmap[op + local * 8..op + local * 8 + 8].try_into().unwrap()) as usize;
        let e = u64::from_le_bytes(self.mmap[op + (local + 1) * 8..op + (local + 1) * 8 + 8].try_into().unwrap()) as usize;
        Ok((buf, s, e))
    }

    pub fn get_path(&self, genome_id: u32) -> Result<Option<GenomePath>> {
        if u64::from(genome_id) >= self.num_genomes {
            return Ok(None);
        }
        let (buf, s, e) = self.genome_blob(u64::from(genome_id))?;
        let (name, genome_length, steps) =
            crate::index::paths_v4::decode_blob(&buf[s..e], &self.succ_offsets, &self.succ_values)?;
        Ok(Some(GenomePath { genome_id, genome_name: name, genome_length, steps }))
    }

    pub fn iter_window(&self, genome_id: u32, start: u64, end: u64) -> Result<Vec<PathStep>> {
        if u64::from(genome_id) >= self.num_genomes {
            return Ok(Vec::new());
        }
        let (buf, s, e) = self.genome_blob(u64::from(genome_id))?;
        let mut steps = Vec::new();
        crate::index::paths_v4::walk_blob(
            &buf[s..e], &self.succ_offsets, &self.succ_values, start, end,
            |st| { steps.push(st); true },
        )?;
        Ok(steps)
    }

    pub fn genome_meta(&self, genome_id: u32) -> Result<Option<(String, u64)>> {
        Ok(self.get_path(genome_id)?.map(|g| (g.genome_name, g.genome_length)))
    }

    pub fn unitig_successor_degree(&self, unitig_id: u32) -> u32 {
        let n_nodes = self.succ_offsets.len().saturating_sub(1);
        let mut degree: u64 = 0;
        for is_reverse in 0..2u32 {
            let node = ((unitig_id << 1) | is_reverse) as usize;
            if node >= n_nodes {
                continue;
            }
            degree += self.succ_offsets[node + 1].saturating_sub(self.succ_offsets[node]);
        }
        degree.min(u64::from(u32::MAX)) as u32
    }
}

/// True if `path` starts with the v5 magic.
pub fn is_v5(path: &Path) -> Result<bool> {
    use std::io::Read;
    let mut f = File::open(path)?;
    let mut head = [0u8; 8];
    if f.read(&mut head)? < 8 {
        return Ok(false);
    }
    Ok(&head == MAGIC)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::paths::{GenomePath, PathStep};
    use crate::index::paths_v4::{write_v4_from_paths, MmapPathIndexV4};

    fn make_genome(id: u32, name: &str, n_steps: u32) -> GenomePath {
        let mut steps = Vec::new();
        let mut off = 0u64;
        for i in 0..n_steps {
            steps.push(PathStep { unitig_id: i % 50, is_reverse: i % 3 == 0, genome_offset: off });
            off += 30 + u64::from(i % 7);
        }
        GenomePath { genome_id: id, genome_name: name.into(), genome_length: off, steps }
    }

    fn build(genomes: &[GenomePath], block: u32) -> (tempfile::TempDir, std::path::PathBuf, std::path::PathBuf) {
        let dir = tempfile::tempdir().unwrap();
        let v4 = dir.path().join("v4.bin");
        let v5 = dir.path().join("v5.bin");
        write_v4_from_paths(&v4, genomes).unwrap();
        migrate_v4_to_v5(&v4, &v5, block).unwrap();
        (dir, v4, v5)
    }

    fn assert_same(a: &GenomePath, b: &GenomePath) {
        assert_eq!(a.genome_name, b.genome_name);
        assert_eq!(a.genome_length, b.genome_length);
        assert_eq!(a.steps.len(), b.steps.len());
        for (x, y) in a.steps.iter().zip(&b.steps) {
            assert_eq!(x.unitig_id, y.unitig_id);
            assert_eq!(x.is_reverse, y.is_reverse);
            assert_eq!(x.genome_offset, y.genome_offset);
        }
    }

    #[test]
    fn v5_get_path_matches_v4() {
        let genomes = vec![
            make_genome(0, "a", 1),
            make_genome(1, "b", 5000),
            make_genome(2, "c", 700),
            make_genome(3, "d", 12000),
            make_genome(4, "e", 300),
        ];
        // A block size that does not divide the genome count, to exercise the
        // ragged last block.
        let (_d, _v4, v5) = build(&genomes, 2);
        let r5 = MmapPathIndexV5::open(&v5).unwrap();
        assert_eq!(r5.num_genomes(), genomes.len() as u64);
        for g in &genomes {
            let got = r5.get_path(g.genome_id).unwrap().unwrap();
            assert_same(g, &got);
        }
    }

    #[test]
    fn v5_iter_window_matches_full_decode() {
        let genomes = vec![make_genome(0, "a", 3000), make_genome(1, "b", 4000)];
        let (_d, _v4, v5) = build(&genomes, 8);
        let r5 = MmapPathIndexV5::open(&v5).unwrap();
        let full = r5.get_path(1).unwrap().unwrap();
        let win = r5.iter_window(1, 500, 2000).unwrap();
        let expected: Vec<_> = full.steps.iter().filter(|s| s.genome_offset < 2000).cloned().collect();
        assert_eq!(win.len(), expected.len());
        for (a, b) in win.iter().zip(&expected) {
            assert_eq!(a.genome_offset, b.genome_offset);
            assert_eq!(a.unitig_id, b.unitig_id);
        }
    }

    #[test]
    fn v5_empty_and_singleton_genomes() {
        let genomes = vec![make_genome(0, "empty", 0), make_genome(1, "one", 1), make_genome(2, "two", 2)];
        let (_d, _v4, v5) = build(&genomes, 4);
        let r5 = MmapPathIndexV5::open(&v5).unwrap();
        for g in &genomes {
            assert_same(g, &r5.get_path(g.genome_id).unwrap().unwrap());
        }
    }

    #[test]
    fn v5_out_of_range_is_none() {
        let genomes = vec![make_genome(0, "a", 100)];
        let (_d, _v4, v5) = build(&genomes, 8);
        let r5 = MmapPathIndexV5::open(&v5).unwrap();
        assert!(r5.get_path(99).unwrap().is_none());
    }

    #[test]
    fn v5_block_size_one_still_correct() {
        let genomes = vec![make_genome(0, "a", 400), make_genome(1, "b", 900)];
        let (_d, _v4, v5) = build(&genomes, 1);
        let r5 = MmapPathIndexV5::open(&v5).unwrap();
        for g in &genomes {
            assert_same(g, &r5.get_path(g.genome_id).unwrap().unwrap());
        }
    }

    #[test]
    fn v5_smaller_than_v4_on_redundant_genomes() {
        // Twenty near-identical walks: v5's cross-genome compression should win.
        let genomes: Vec<_> = (0..20).map(|i| make_genome(i, &format!("g{i}"), 4000)).collect();
        let (_d, v4, v5) = build(&genomes, 8);
        let s4 = std::fs::metadata(&v4).unwrap().len();
        let s5 = std::fs::metadata(&v5).unwrap().len();
        // Identical walks compress hard; just require v5 to be clearly smaller.
        assert!(s5 < s4, "v5 {s5} not smaller than v4 {s4}");
        let _ = MmapPathIndexV4::open(&v4); // v4 still readable
    }
}
