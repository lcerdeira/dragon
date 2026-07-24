//! Adaptive encoding for a set of genome ids drawn from a small universe.
//!
//! Roaring is tuned for a 32-bit universe: it holds values in 65,536-wide
//! blocks and switches a block from a 16-bit array to a dense bitmap once the
//! block holds more than 4,096 values. A colour set is drawn from the genomes
//! of one index — a few thousand — so every value lands in block zero and the
//! switch never fires: a set of 1,500 genomes out of 8,323 is stored as 1,500
//! 16-bit entries, 3,000 bytes, where the dense form of the whole universe is
//! 1,041 bytes.
//!
//! The right crossover for a universe of N is N/16, not 4,096. This module
//! encodes each set with whichever of three forms is actually smallest, so the
//! crossover is exact rather than assumed:
//!
//!   sparse      delta-varint over the members            ~1 byte per member
//!               while gaps stay under 128
//!   dense       one bit per genome                        ceil(N/8) bytes
//!   complement  delta-varint over the NON-members         ~1 byte per absent
//!               genome; wins for core-genome unitigs that
//!               nearly every genome carries
//!
//! Both ends of the cardinality range are cheap and the dense form caps the
//! middle, so cost per set is bounded by ceil(N/8) + 2 regardless of content.

use anyhow::{bail, Result};
use roaring::RoaringBitmap;

/// Encoding tag, stored as the first byte of each encoded set.
const TAG_EMPTY: u8 = 0;
const TAG_SPARSE: u8 = 1;
const TAG_DENSE: u8 = 2;
const TAG_COMPLEMENT: u8 = 3;

fn write_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn read_varint(bytes: &[u8], pos: &mut usize) -> Result<u64> {
    let mut value: u64 = 0;
    let mut shift: u32 = 0;
    loop {
        if *pos >= bytes.len() {
            bail!("colour codec: varint truncated at {}", *pos);
        }
        let byte = bytes[*pos];
        *pos += 1;
        value |= u64::from(byte & 0x7F) << shift;
        if byte & 0x80 == 0 {
            return Ok(value);
        }
        shift += 7;
        if shift >= 64 {
            bail!("colour codec: varint exceeds u64");
        }
    }
}

/// Delta-varint a strictly increasing sequence. The first value is written as
/// itself and each later value as its gap from the previous one, so a dense
/// run costs one byte per element.
fn encode_gaps(values: impl Iterator<Item = u32>, out: &mut Vec<u8>) -> u64 {
    let mut n = 0u64;
    let mut prev: Option<u32> = None;
    for v in values {
        match prev {
            None => write_varint(out, u64::from(v)),
            Some(p) => write_varint(out, u64::from(v - p)),
        }
        prev = Some(v);
        n += 1;
    }
    n
}

fn decode_gaps(bytes: &[u8], pos: &mut usize, count: u64, out: &mut Vec<u32>) -> Result<()> {
    let mut cur: u64 = 0;
    for i in 0..count {
        let d = read_varint(bytes, pos)?;
        cur = if i == 0 { d } else { cur + d };
        if cur > u64::from(u32::MAX) {
            bail!("colour codec: genome id {cur} out of range");
        }
        out.push(cur as u32);
    }
    Ok(())
}

/// Encode `set` over a universe of `num_genomes`, choosing the smallest of the
/// three forms. Every genome id must be below `num_genomes`.
pub fn encode(set: &RoaringBitmap, num_genomes: u64) -> Result<Vec<u8>> {
    if set.is_empty() {
        return Ok(vec![TAG_EMPTY]);
    }
    if let Some(max) = set.max() {
        if u64::from(max) >= num_genomes {
            bail!("colour codec: genome id {max} >= universe {num_genomes}");
        }
    }

    // Sparse: the members themselves.
    let mut sparse = vec![TAG_SPARSE];
    let card = set.len();
    write_varint(&mut sparse, card);
    encode_gaps(set.iter(), &mut sparse);

    // Dense: one bit per genome. Fixed cost, so it bounds the middle of the
    // cardinality range where neither list is short.
    let dense_bytes = num_genomes.div_ceil(8) as usize;
    let mut dense = vec![TAG_DENSE];
    dense.resize(1 + dense_bytes, 0u8);
    for v in set.iter() {
        let i = v as usize;
        dense[1 + i / 8] |= 1 << (i % 8);
    }

    // Complement: the genomes that are absent. Cheapest for the core genome,
    // where a unitig is present in all but a handful of assemblies.
    let n_absent = num_genomes - card;
    let mut complement = vec![TAG_COMPLEMENT];
    write_varint(&mut complement, n_absent);
    let absent = (0..num_genomes as u32).filter(|g| !set.contains(*g));
    encode_gaps(absent, &mut complement);

    let best = [sparse, dense, complement]
        .into_iter()
        .min_by_key(|b| b.len())
        .expect("three candidates");
    Ok(best)
}

/// Decode a set produced by [`encode`].
pub fn decode(bytes: &[u8], num_genomes: u64) -> Result<RoaringBitmap> {
    if bytes.is_empty() {
        bail!("colour codec: empty payload");
    }
    let mut pos = 1usize;
    let mut bm = RoaringBitmap::new();
    match bytes[0] {
        TAG_EMPTY => {}
        TAG_SPARSE => {
            let count = read_varint(bytes, &mut pos)?;
            let mut vals = Vec::with_capacity(count as usize);
            decode_gaps(bytes, &mut pos, count, &mut vals)?;
            for v in vals {
                bm.insert(v);
            }
        }
        TAG_DENSE => {
            let n = num_genomes.div_ceil(8) as usize;
            if bytes.len() < 1 + n {
                bail!("colour codec: dense payload truncated");
            }
            for (byte_i, byte) in bytes[1..1 + n].iter().enumerate() {
                if *byte == 0 {
                    continue;
                }
                for bit in 0..8u32 {
                    if byte & (1 << bit) != 0 {
                        let g = (byte_i as u64) * 8 + u64::from(bit);
                        if g < num_genomes {
                            bm.insert(g as u32);
                        }
                    }
                }
            }
        }
        TAG_COMPLEMENT => {
            let n_absent = read_varint(bytes, &mut pos)?;
            let mut absent = Vec::with_capacity(n_absent as usize);
            decode_gaps(bytes, &mut pos, n_absent, &mut absent)?;
            let mut it = absent.into_iter().peekable();
            for g in 0..num_genomes as u32 {
                match it.peek() {
                    Some(&a) if a == g => {
                        it.next();
                    }
                    _ => {
                        bm.insert(g);
                    }
                }
            }
        }
        t => bail!("colour codec: unknown tag {t}"),
    }
    Ok(bm)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn roundtrip(vals: &[u32], n: u64) -> Vec<u8> {
        let mut bm = RoaringBitmap::new();
        for v in vals {
            bm.insert(*v);
        }
        let enc = encode(&bm, n).expect("encode");
        let dec = decode(&enc, n).expect("decode");
        assert_eq!(bm, dec, "roundtrip failed for {vals:?}");
        enc
    }

    #[test]
    fn empty_set() {
        let enc = roundtrip(&[], 8323);
        assert_eq!(enc, vec![TAG_EMPTY]);
    }

    #[test]
    fn singleton_uses_sparse() {
        let enc = roundtrip(&[42], 8323);
        assert_eq!(enc[0], TAG_SPARSE);
    }

    #[test]
    fn all_genomes_uses_complement() {
        let all: Vec<u32> = (0..8323).collect();
        let enc = roundtrip(&all, 8323);
        assert_eq!(enc[0], TAG_COMPLEMENT, "a full set should cost almost nothing");
        assert!(enc.len() < 8, "full set encoded in {} bytes", enc.len());
    }

    /// The case the format exists for: a set in the middle of the range, where
    /// Roaring would use a 16-bit array costing 2 bytes per member.
    #[test]
    fn mid_cardinality_beats_a_u16_array() {
        let n = 8323u64;
        let vals: Vec<u32> = (0..1500).map(|i| i * 5).collect(); // 1,500 of 8,323
        let enc = roundtrip(&vals, n);
        let u16_array_cost = vals.len() * 2;
        assert!(
            enc.len() < u16_array_cost,
            "encoded {} bytes, u16 array would be {u16_array_cost}",
            enc.len()
        );
    }

    /// Cost is capped by the dense form no matter how adversarial the gaps.
    #[test]
    fn cost_is_bounded_by_the_dense_form() {
        let n = 8323u64;
        let cap = 1 + n.div_ceil(8) as usize;
        for step in [1u32, 2, 3, 7, 13, 97] {
            let vals: Vec<u32> = (0..n as u32).step_by(step as usize).collect();
            let enc = roundtrip(&vals, n);
            assert!(enc.len() <= cap, "step {step}: {} > cap {cap}", enc.len());
        }
    }

    #[test]
    fn dense_and_sparse_and_complement_are_all_reachable() {
        let n = 1000u64;
        let sparse = roundtrip(&[1, 2, 3], n);
        let dense: Vec<u32> = (0..n as u32).filter(|v| v % 3 == 0).collect();
        let dense_enc = roundtrip(&dense, n);
        let nearly_all: Vec<u32> = (0..n as u32).filter(|v| *v != 7).collect();
        let comp = roundtrip(&nearly_all, n);
        assert_eq!(sparse[0], TAG_SPARSE);
        assert_eq!(dense_enc[0], TAG_DENSE);
        assert_eq!(comp[0], TAG_COMPLEMENT);
    }

    #[test]
    fn rejects_ids_outside_the_universe() {
        let mut bm = RoaringBitmap::new();
        bm.insert(9000);
        assert!(encode(&bm, 8323).is_err());
    }

    #[test]
    fn boundary_universes() {
        for n in [1u64, 7, 8, 9, 63, 64, 65] {
            let all: Vec<u32> = (0..n as u32).collect();
            roundtrip(&all, n);
            roundtrip(&[0], n);
            roundtrip(&[], n);
        }
    }
}
