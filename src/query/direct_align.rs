//! Direct alignment against candidate genome sequences.
//!
//! After containment-based ranking identifies the top candidate genomes, this
//! module extracts the actual genome sequence around seed anchors and runs
//! Wavefront Alignment (WFA, Marcus & Marco-Rivas 2021) to produce real
//! base-level alignments with CIGAR strings.
//!
//! Output PAF rows include:
//!   * `cg:Z:` — CIGAR with `=` (match) and `X` (mismatch) operations.
//!   * `NM:i:` — edit distance (mismatches + indel bases).
//!   * `AS:i:` — total matched bases (length-normalised score).
//!   * `de:f:` — gap-compressed divergence (1 - identity).

// The `rust_wfa` crate exposes its library under the `lib::` namespace
// because its upstream Cargo.toml sets `[lib] name = "lib"`.
use lib::alignment_lib::{Alignment, Penalties};
use lib::wavefront_alignment::wavefront_align;

use std::collections::{HashMap, HashSet};

use crate::index::paths::{PathIndex, PathStep};
use crate::index::unitig::UnitigSet;
use crate::io::paf::PafRecord;
use crate::query::containment::ContainmentHit;

/// Padding (bp) added to either side of the seed-defined reference region
/// before WFA alignment, so the aligner can find the true endpoints.
/// Kept small because rust_wfa does GLOBAL alignment — every byte of
/// reference padding past the actual match becomes a gap operation.
const ALIGN_PAD: usize = 20;

/// WFA gap-affine penalties (mismatch=4, gap-open=6, gap-extend=2). These
/// match minimap2's `asm5` profile and are reasonable for divergent
/// prokaryotic homologs (≤10% divergence).
fn default_penalties() -> Penalties {
    Penalties {
        mismatch_pen: 4,
        open_pen: 6,
        extd_pen: 2,
    }
}

fn rss_mb() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in s.lines() {
        if let Some(rest) = line.strip_prefix("VmRSS:") {
            let kb: u64 = rest.trim().split_whitespace().next()?.parse().ok()?;
            return Some(kb / 1024);
        }
    }
    None
}

/// Align a query directly against top candidate genomes.
///
/// When `align_once` is true, candidates that trace an identical reference
/// window (byte-identical `ref_seq` on the same strand) are aligned with a
/// single WFA call and the alignment is projected onto every member — so WFA
/// cost scales with sequence *diversity*, not genome *count*. The default
/// (false) path aligns every candidate independently and is left untouched.
#[allow(clippy::too_many_arguments)]
pub fn direct_align_candidates(
    query: &[u8],
    query_name: &str,
    candidates: &[ContainmentHit],
    path_index: &PathIndex,
    unitigs: &UnitigSet,
    max_candidates: usize,
    align_once: bool,
    typing: Option<&crate::typing::TypingContext>,
) -> Vec<PafRecord> {
    if align_once {
        return direct_align_once(
            query, query_name, candidates, path_index, unitigs, max_candidates, typing,
        );
    }

    let mut records = Vec::new();
    let to_process = candidates.len().min(max_candidates);
    log::info!("[direct_align] entering with {} candidates ({} considered)",
               candidates.len(), to_process);
    if let Some(mb) = rss_mb() { log::info!("[direct_align] RSS={} MB", mb); }

    for (i, hit) in candidates.iter().take(max_candidates).enumerate() {
        if i % 10 == 0 {
            if let Some(mb) = rss_mb() {
                log::info!("[direct_align] candidate {}/{} RSS={} MB", i, to_process, mb);
            }
        }
        // Lazy path access (v4): pull just the genome's metadata, then ask
        // the path index for *only* the steps matching this candidate's
        // seed unitigs. The old code did a full get_path here (~100 ms on
        // v3's 60 MB successor table); v4's find_unitig_steps early-exits
        // once all seeds are located — typically a few ms.
        let (genome_name, genome_len) = match path_index.genome_meta(hit.genome_id) {
            Some(m) => m,
            None => continue,
        };
        if genome_len == 0 {
            continue;
        }

        if hit.seeds.is_empty() {
            // No seed anchors — fall back to a containment-only summary row.
            // No CIGAR is emitted (we have no aligned region).
            let identity = hit.containment;
            if identity < 0.01 {
                continue;
            }
            records.push(PafRecord {
                query_name: query_name.to_string(),
                query_len: query.len(),
                query_start: 0,
                query_end: query.len(),
                strand: '+',
                target_name: genome_name,
                target_len: genome_len as usize,
                target_start: 0,
                target_end: query.len().min(genome_len as usize),
                num_matches: (query.len() as f64 * identity) as usize,
                alignment_len: query.len(),
                mapq: estimate_mapq(hit, candidates),
                tags: containment_tags(hit, query.len()),
            });
            continue;
        }

        let wanted: HashSet<u32> = hit.seeds.iter().map(|s| s.unitig_id).collect();
        let unitig_step: HashMap<u32, PathStep> =
            path_index.find_unitig_steps(hit.genome_id, &wanted);

        let (fwd_seeds, rev_seeds) = partition_seeds(&hit.seeds, &unitig_step);

        if let Some(record) = align_with_seeds(
            query, query_name, &fwd_seeds, hit, path_index, hit.genome_id,
            &genome_name, genome_len, &unitig_step, unitigs, candidates, false,
        ) {
            records.push(record);
        }
        if let Some(record) = align_with_seeds(
            query, query_name, &rev_seeds, hit, path_index, hit.genome_id,
            &genome_name, genome_len, &unitig_step, unitigs, candidates, true,
        ) {
            records.push(record);
        }
    }

    records.sort_by(sort_records);
    records
}

/// Partition a candidate's seeds by EFFECTIVE strand of the query→genome
/// match, not by `seed.is_reverse` alone. The effective strand is the XOR of
/// `seed.is_reverse` (was the QUERY RC'd when searching the FM-index?) and
/// `step.is_reverse` (is the GENOME reading the unitig in RC?). Seeds whose
/// XOR is false anchor a forward-strand alignment; the others anchor a
/// reverse-strand alignment and need the query RC'd before WFA.
fn partition_seeds<'a>(
    seeds: &'a [crate::index::fm::SeedHit],
    unitig_step: &HashMap<u32, PathStep>,
) -> (
    Vec<&'a crate::index::fm::SeedHit>,
    Vec<&'a crate::index::fm::SeedHit>,
) {
    let mut fwd_seeds: Vec<&crate::index::fm::SeedHit> = Vec::new();
    let mut rev_seeds: Vec<&crate::index::fm::SeedHit> = Vec::new();
    for s in seeds {
        let step_rev = unitig_step
            .get(&s.unitig_id)
            .map(|st| st.is_reverse)
            .unwrap_or(false);
        if s.is_reverse == step_rev {
            fwd_seeds.push(s);
        } else {
            rev_seeds.push(s);
        }
    }
    (fwd_seeds, rev_seeds)
}

/// Genome-coordinate extraction window derived from seed anchors. This is the
/// cheap, per-genome part of alignment (path walk only, no WFA). Two genomes
/// tracing the same unitig walk over the window yield byte-identical
/// `ref_seq`, which is what `align_once` exploits to share the WFA call.
struct WindowSpec {
    extract_start: u64,
    extract_end: u64,
    ref_min: u64,
}

/// Compute the reference extraction window for a set of same-strand seeds.
/// Returns `None` when the seeds produce no usable anchor cluster (matching
/// the early-return points of the original monolithic aligner).
fn compute_window(
    query: &[u8],
    seeds: &[&crate::index::fm::SeedHit],
    unitig_step: &HashMap<u32, PathStep>,
    unitigs: &UnitigSet,
    is_reverse: bool,
    genome_len: u64,
) -> Option<WindowSpec> {
    // Map seeds to genome coordinates via the path index. The genome
    // position of the seed match depends ONLY on step.is_reverse:
    //   * step.is_reverse=false: genome reads the unitig forward, so
    //     a seed at unitig offset O lands at genome step.genome_offset + O.
    //   * step.is_reverse=true: genome reads RC(unitig), so a seed at
    //     unitig offset O lands at genome step.genome_offset +
    //     unitig_len - (O + match_len).
    // The query orientation (seed.is_reverse) governs the alignment
    // strand — but that's already taken care of by the caller, who has
    // partitioned seeds into fwd_seeds / rev_seeds by EFFECTIVE strand
    // (seed.is_reverse XOR step.is_reverse). At this point all anchors
    // we accept share the same effective strand; we just need the
    // correct genome anchor coordinates.
    let mut anchors: Vec<(u64, usize, usize)> = Vec::new();
    for seed in seeds {
        if let Some(step) = unitig_step.get(&seed.unitig_id) {
            let unitig_len = unitigs
                .unitigs
                .get(seed.unitig_id as usize)
                .map(|u| u.sequence.len as u64)
                .unwrap_or(0);
            let pos_in_genome = if step.is_reverse {
                let off = seed.offset as u64 + seed.match_len as u64;
                step.genome_offset + unitig_len.saturating_sub(off)
            } else {
                step.genome_offset + seed.offset as u64
            };
            anchors.push((pos_in_genome, seed.query_pos, seed.match_len));
        }
    }
    if anchors.is_empty() {
        return None;
    }

    // Partition anchors into co-linear fragments and keep the dominant one.
    //
    // A gene split across two contigs (common in fragmented draft assemblies)
    // produces two anchor groups on different diagonals (genome_pos −
    // query_pos). The old single median±span window then spanned both
    // fragments plus the unrelated sequence between them, so WFA aligned the
    // query against a chimeric reference — it matched one fragment then
    // produced garbage (e.g. clbB: 1018 bp perfect, then 58 % overall). We
    // group anchors by diagonal and align the fragment that covers the most
    // query, recovering the dominant gene portion. BLAST reports the same via
    // its best HSP.
    //
    // Sparse seeds on a single contiguous gene share one diagonal (genome and
    // query advance together), so they remain one group — preserving the
    // full-query alignment behaviour for that case. This also bounds the
    // window (one fragment ≈ one query length), avoiding the megabase windows
    // that a rogue duplicated-region seed would otherwise create.
    anchors.sort_by_key(|a| (a.0 as i64 - a.1 as i64, a.1)); // by diagonal, then query
    let diag_tol: i64 = (query.len() as i64 / 10).max(200);
    let qspan = |g: &[(u64, usize, usize)]| -> usize {
        if g.is_empty() {
            return 0;
        }
        let lo = g.iter().map(|a| a.1).min().unwrap();
        let hi = g.iter().map(|(_, q, ml)| q + ml).max().unwrap();
        hi.saturating_sub(lo)
    };
    let mut best_frag: Vec<(u64, usize, usize)> = Vec::new();
    let mut cur_frag: Vec<(u64, usize, usize)> = Vec::new();
    let mut last_diag: Option<i64> = None;
    for a in &anchors {
        let d = a.0 as i64 - a.1 as i64;
        if let Some(ld) = last_diag {
            if (d - ld).abs() > diag_tol {
                if qspan(&cur_frag) > qspan(&best_frag) {
                    best_frag = cur_frag.clone();
                }
                cur_frag.clear();
            }
        }
        cur_frag.push(*a);
        last_diag = Some(d);
    }
    if qspan(&cur_frag) > qspan(&best_frag) {
        best_frag = cur_frag;
    }
    anchors = best_frag;
    if anchors.is_empty() {
        return None;
    }
    anchors.sort_by_key(|a| a.0);

    let ref_min = anchors.iter().map(|a| a.0).min().unwrap();
    let ref_max = anchors
        .iter()
        .map(|(p, _, ml)| *p + *ml as u64)
        .max()
        .unwrap_or(ref_min);
    let query_min = anchors.iter().map(|a| a.1).min().unwrap();
    let query_max = anchors
        .iter()
        .map(|(_, q, ml)| *q + *ml)
        .max()
        .unwrap_or(query_min);

    if query_max <= query_min || ref_max <= ref_min {
        return None;
    }

    // Project the reference window to span the FULL query.
    //
    // For FORWARD alignment, anchors map original query[X..X+M] → genome
    // [pos_in_genome..pos_in_genome+M]. So query[0] → ref_min - query_min,
    // and the window is [ref_min - query_min .. ref_min - query_min + L].
    //
    // For REVERSE alignment we align RC(query) (length L) against genome
    // forward. An anchor with original query_pos = X and match_len = M
    // corresponds to RC(query) positions [L-X-M .. L-X]. So RC(query)[0]
    // lands at pos_in_genome - (L - X - M), and the smallest such value
    // across seeds is ref_min - (L - max(X + M)) = ref_min - (L - query_max).
    // Using `query_min` here (the original-query-coord min) shifts the
    // window left by an arbitrary amount and was the source of the
    // saureus 0.74 identity ceiling on reverse-strand hits.
    let l = query.len() as u64;
    let est_ref_start_for_query = if is_reverse {
        ref_min.saturating_sub(l.saturating_sub(query_max as u64))
    } else {
        ref_min.saturating_sub(query_min as u64)
    };
    let est_ref_end_for_query = est_ref_start_for_query + l;
    let extract_start = est_ref_start_for_query.saturating_sub(ALIGN_PAD as u64);
    let extract_end = (est_ref_end_for_query + ALIGN_PAD as u64).min(genome_len);

    log::debug!(
        "[compute_window] q_len={} anchors={} ref_min={} ref_max={} extract=[{}, {}) win={}",
        query.len(),
        anchors.len(),
        ref_min,
        ref_max,
        extract_start,
        extract_end,
        extract_end.saturating_sub(extract_start),
    );

    Some(WindowSpec {
        extract_start,
        extract_end,
        ref_min,
    })
}

/// Everything a WFA call needs, plus the per-genome offset used to project
/// alignment-window coordinates back into genome coordinates. `query_oriented`
/// and `t` fully determine the WFA result; `extract_window_start` is the only
/// field that varies between genomes sharing an identical `t`.
struct AlignPrep {
    query_oriented: Vec<u8>,
    t: Vec<u8>,
    extract_window_start: u64,
}

/// Extract and size the reference text for WFA (per-genome; walk only, no
/// WFA). Reproduces the reference-extraction, trimming, query-orientation and
/// window-growth logic of the original aligner. Returns `None` if no reference
/// could be extracted or the query is genuinely longer than the genome region.
fn wfa_prepare(
    query: &[u8],
    path_index: &PathIndex,
    genome_id: u32,
    genome_len: u64,
    unitigs: &UnitigSet,
    win: &WindowSpec,
    is_reverse: bool,
) -> Option<AlignPrep> {
    let extract_start = win.extract_start;
    let extract_end = win.extract_end;
    let ref_min = win.ref_min;

    let ref_seq = path_index.extract_sequence_window(
        genome_id,
        extract_start,
        extract_end,
        unitigs,
    );
    if ref_seq.is_empty() {
        return None;
    }
    log::debug!(
        "[wfa_prepare] genome={} ref_seq.len()={}",
        genome_id, ref_seq.len()
    );

    // Hard cap on the alignment text size: never feed WFA more than
    // 4 · query.len() of reference. If extract_sequence_static produced
    // more than that (e.g. because path steps overlap or expanded
    // unexpectedly), trim the reference to a window centred on the
    // anchor cluster's median in target-window coordinates.
    let max_ref_len = (query.len() * 4).max(400);
    let ref_seq = if ref_seq.len() > max_ref_len {
        let median_in_window = (ref_min - extract_start) as usize;
        let half = max_ref_len / 2;
        let lo = median_in_window.saturating_sub(half);
        let hi = (lo + max_ref_len).min(ref_seq.len());
        log::debug!(
            "[wfa_prepare] trimmed ref_seq from {} -> {} bp (window {}..{})",
            ref_seq.len(),
            hi - lo,
            lo,
            hi
        );
        ref_seq[lo..hi].to_vec()
    } else {
        ref_seq
    };

    // Align the FULL query (not just the seed-covered portion). WFA does
    // global alignment, so giving it the whole query against a tightly-sized
    // reference window produces meaningful identity numbers.
    let mut query_oriented: Vec<u8> = query.to_vec();
    if is_reverse {
        query_oriented = reverse_complement(&query_oriented);
    }

    // WFA constraint: query.len() <= text.len(). If padding wasn't enough,
    // grow the reference window symmetrically.
    let q_len = query_oriented.len();
    let mut t = ref_seq;
    if q_len > t.len() {
        let need = q_len - t.len() + 16;
        let extra_left = (need / 2) as u64;
        let extra_right = (need - extra_left as usize) as u64;
        let new_start = extract_start.saturating_sub(extra_left);
        let new_end = (extract_end + extra_right).min(genome_len);
        t = path_index.extract_sequence_window(genome_id, new_start, new_end, unitigs);
        if q_len > t.len() {
            // Cannot align — query truly longer than the genome region.
            return None;
        }
    }

    let extract_window_start = if q_len > t.len() {
        // Re-derived window already used above; recompute conservatively.
        let pad_lhs = ALIGN_PAD as u64;
        ref_min.saturating_sub(pad_lhs)
    } else {
        extract_start
    };

    Some(AlignPrep {
        query_oriented,
        t,
        extract_window_start,
    })
}

/// The expensive step: a pure function of `(query_oriented, t)`. Every genome
/// in an `align_once` group shares this result.
fn wfa_run(prep: &AlignPrep) -> Option<Alignment> {
    let q_str = std::str::from_utf8(&prep.query_oriented).ok()?;
    let t_str = std::str::from_utf8(&prep.t).ok()?;
    wavefront_align(q_str, t_str, &default_penalties()).ok()
}

/// Project a shared WFA alignment onto a specific genome, producing its PAF
/// record. CIGAR / identity / matches / query-coords come from the shared
/// alignment; `target_start`/`target_end` use this genome's
/// `extract_window_start`; tags and MAPQ use this genome's containment hit.
#[allow(clippy::too_many_arguments)]
fn wfa_project(
    alignment: &Alignment,
    prep: &AlignPrep,
    query: &[u8],
    query_name: &str,
    hit: &ContainmentHit,
    genome_name: &str,
    genome_len: u64,
    all_candidates: &[ContainmentHit],
    is_reverse: bool,
) -> PafRecord {
    // Translate the WFA aligned strings into CIGAR + counts.
    let stats = AlignmentStats::from_wfa(alignment);

    // Compute genome-coordinate target span from the leading/trailing
    // text-side gaps so target_start/target_end describe only the aligned
    // portion (not the padded extraction window).
    let text_lead_in_ref =
        leading_gap_consumed(&alignment.query_aligned, &alignment.text_aligned);
    let aligned_target_len = stats.target_consumed;
    let target_start_in_window = text_lead_in_ref;
    let target_end_in_window = target_start_in_window + aligned_target_len;

    let extract_window_start = prep.extract_window_start;
    let target_start = extract_window_start as usize + target_start_in_window;
    let target_end = extract_window_start as usize + target_end_in_window;

    // Query span on the original (un-RC'd) coordinates. We align the full
    // query, so coordinate mapping just needs to undo the reverse-complement
    // when applicable. Clamp to [0, L] so a reverse-strand alignment with a
    // leading text-side gap cannot underflow or push query_end past L.
    let q_lead_gap =
        leading_gap_consumed(&alignment.text_aligned, &alignment.query_aligned);
    let q_aligned_len = stats.query_consumed;
    let l = prep.query_oriented.len();
    let (final_q_start, final_q_end) = if is_reverse {
        // We aligned RC(query) against t.
        // Map back: a RC slice's [a, b) corresponds to original [L-b, L-a).
        let a = q_lead_gap.min(l);
        let b = (a + q_aligned_len).min(l);
        (l - b, l - a)
    } else {
        let a = q_lead_gap.min(l);
        (a, (a + q_aligned_len).min(l))
    };

    let alignment_len = stats.alignment_len;
    let num_matches = stats.matches;

    let identity = if alignment_len == 0 {
        0.0
    } else {
        num_matches as f64 / alignment_len as f64
    };

    let mut tags = containment_tags(hit, query.len());
    tags.push(format!("NM:i:{}", stats.edits));
    tags.push(format!("de:f:{:.4}", 1.0 - identity));
    tags.push(format!("cg:Z:{}", stats.cigar));

    PafRecord {
        query_name: query_name.to_string(),
        query_len: query.len(),
        query_start: final_q_start,
        query_end: final_q_end,
        strand: if is_reverse { '-' } else { '+' },
        target_name: genome_name.to_string(),
        target_len: genome_len as usize,
        target_start,
        target_end,
        num_matches,
        alignment_len,
        mapq: estimate_mapq(hit, all_candidates),
        tags,
    }
}

/// Build a PAF record by running WFA on the seed-anchored region.
#[allow(clippy::too_many_arguments)]
fn align_with_seeds(
    query: &[u8],
    query_name: &str,
    seeds: &[&crate::index::fm::SeedHit],
    hit: &ContainmentHit,
    path_index: &PathIndex,
    genome_id: u32,
    genome_name: &str,
    genome_len: u64,
    unitig_step: &HashMap<u32, PathStep>,
    unitigs: &UnitigSet,
    all_candidates: &[ContainmentHit],
    is_reverse: bool,
) -> Option<PafRecord> {
    if seeds.is_empty() {
        return None;
    }

    let win = compute_window(query, seeds, unitig_step, unitigs, is_reverse, genome_len)?;

    // ── Graph-aware alignment (v4 PathIndex only) ────────────────────────────
    // For v4 indices, attempt a graph-anchored DP alignment before falling
    // through to WFA.  This uses the subgraph structure (anchor unitigs →
    // graph positions) to drive extraction rather than raw coordinate math.
    if crate::query::graph_align::should_use_graph_align(path_index) {
        let anchor_ids: Vec<u32> = seeds.iter().map(|s| s.unitig_id).collect();
        if let Some(subgraph) = crate::query::graph_align::extract_query_subgraph(
            path_index,
            unitigs,
            genome_id,
            genome_len,
            &anchor_ids,
            query.len(),
        ) {
            // Orient the query the same way as WFA would.
            let query_oriented: Vec<u8> = if is_reverse {
                reverse_complement(query)
            } else {
                query.to_vec()
            };

            let max_edit = (query.len() as f64 * 0.15) as usize + 5;
            if let Some(ga) = crate::query::graph_align::graph_dp_align(
                &query_oriented,
                &subgraph,
                max_edit,
            ) {
                // ── Build PafRecord from GraphAlignment ──────────────────────
                let identity = if ga.alignment_len == 0 {
                    0.0
                } else {
                    ga.num_matches as f64 / ga.alignment_len as f64
                };

                let target_start = subgraph.window_start as usize;
                let target_end = target_start + ga.ref_consumed;

                // Map query consumed back to original (un-RC'd) coordinates.
                let (final_q_start, final_q_end) = if is_reverse {
                    let l = query_oriented.len();
                    // Traceback starts from (q_len, best_j) so query_consumed
                    // counts from position 0 of the oriented query.
                    let a = 0usize;
                    let b = ga.query_consumed;
                    let rc_start = l.saturating_sub(b);
                    let rc_end = l.saturating_sub(a);
                    (rc_start, rc_end)
                } else {
                    (0, ga.query_consumed)
                };

                let mut tags = containment_tags(hit, query.len());
                tags.push(format!("NM:i:{}", ga.edit_distance));
                tags.push(format!("de:f:{:.4}", 1.0 - identity));
                tags.push(format!("cg:Z:{}", ga.cigar));
                tags.push("tp:A:G".to_string()); // tag: aligned via graph DP

                log::debug!(
                    "[graph_align] genome={} edit={} identity={:.4} cigar={}",
                    genome_id, ga.edit_distance, identity, &ga.cigar,
                );

                return Some(PafRecord {
                    query_name: query_name.to_string(),
                    query_len: query.len(),
                    query_start: final_q_start,
                    query_end: final_q_end,
                    strand: if is_reverse { '-' } else { '+' },
                    target_name: genome_name.to_string(),
                    target_len: genome_len as usize,
                    target_start,
                    target_end,
                    num_matches: ga.num_matches,
                    alignment_len: ga.alignment_len,
                    mapq: estimate_mapq(hit, all_candidates),
                    tags,
                });
            }
            // Graph DP failed or exceeded max_edit — fall through to WFA.
            log::debug!(
                "[graph_align] genome={} graph DP failed (max_edit={}), falling through to WFA",
                genome_id, max_edit,
            );
        }
    }
    // ── End graph-aware alignment ────────────────────────────────────────────

    // WFA fallback: prepare the reference text (cheap walk), run WFA
    // (expensive), and project onto this genome. The same three steps power
    // `direct_align_once`, which shares one `wfa_run` across all genomes with
    // an identical reference window.
    let prep = wfa_prepare(query, path_index, genome_id, genome_len, unitigs, &win, is_reverse)?;
    let alignment = wfa_run(&prep)?;
    Some(wfa_project(
        &alignment, &prep, query, query_name, hit, genome_name, genome_len,
        all_candidates, is_reverse,
    ))
}

/// Align-once: align each distinct reference window exactly once and project
/// the result onto every genome that shares it.
///
/// BLAST/LexicMap do alignment work proportional to the number of matching
/// genomes. Because Dragon's compacted de Bruijn graph guarantees that genomes
/// tracing the same unitig walk over a window are byte-identical there, all
/// such genomes yield an identical WFA alignment. We therefore group candidates
/// by `(strand, ref_seq)`, run WFA once per group, and project (a cheap,
/// per-genome coordinate remap) onto each member. WFA calls then scale with
/// sequence *diversity*, not genome *count* — the information-theoretic minimum.
///
/// This path always uses WFA (the pure function of `ref_seq`); the graph-DP
/// aligner, which handles structural variation, remains the separate default
/// mode. Projected records are identical, field-for-field, to what the default
/// per-genome WFA path would emit for the same candidate.
fn direct_align_once(
    query: &[u8],
    query_name: &str,
    candidates: &[ContainmentHit],
    path_index: &PathIndex,
    unitigs: &UnitigSet,
    max_candidates: usize,
    typing: Option<&crate::typing::TypingContext>,
) -> Vec<PafRecord> {
    let to_process = candidates.len().min(max_candidates);
    log::info!(
        "[align-once] entering with {} candidates ({} considered)",
        candidates.len(), to_process
    );
    if let Some(mb) = rss_mb() { log::info!("[align-once] RSS={} MB", mb); }

    // A per-genome preparation, ready to be projected once its WFA group runs.
    struct PrepTask<'a> {
        prep: AlignPrep,
        hit: &'a ContainmentHit,
        genome_name: String,
        genome_len: u64,
        is_reverse: bool,
    }

    let mut records = Vec::new();
    let mut tasks: Vec<PrepTask> = Vec::new();

    for hit in candidates.iter().take(max_candidates) {
        let (genome_name, genome_len) = match path_index.genome_meta(hit.genome_id) {
            Some(m) => m,
            None => continue,
        };
        if genome_len == 0 {
            continue;
        }

        if hit.seeds.is_empty() {
            // No seed anchors — containment-only summary row (no WFA, no CIGAR).
            // Identical to the default path's fallback.
            let identity = hit.containment;
            if identity < 0.01 {
                continue;
            }
            records.push(PafRecord {
                query_name: query_name.to_string(),
                query_len: query.len(),
                query_start: 0,
                query_end: query.len(),
                strand: '+',
                target_name: genome_name,
                target_len: genome_len as usize,
                target_start: 0,
                target_end: query.len().min(genome_len as usize),
                num_matches: (query.len() as f64 * identity) as usize,
                alignment_len: query.len(),
                mapq: estimate_mapq(hit, candidates),
                tags: containment_tags(hit, query.len()),
            });
            continue;
        }

        let wanted: HashSet<u32> = hit.seeds.iter().map(|s| s.unitig_id).collect();
        let unitig_step: HashMap<u32, PathStep> =
            path_index.find_unitig_steps(hit.genome_id, &wanted);
        let (fwd_seeds, rev_seeds) = partition_seeds(&hit.seeds, &unitig_step);

        for (seeds, is_reverse) in [(&fwd_seeds, false), (&rev_seeds, true)] {
            if seeds.is_empty() {
                continue;
            }
            let win = match compute_window(
                query, seeds, &unitig_step, unitigs, is_reverse, genome_len,
            ) {
                Some(w) => w,
                None => continue,
            };
            let prep = match wfa_prepare(
                query, path_index, hit.genome_id, genome_len, unitigs, &win, is_reverse,
            ) {
                Some(p) => p,
                None => continue,
            };
            tasks.push(PrepTask {
                prep,
                hit,
                genome_name: genome_name.clone(),
                genome_len,
                is_reverse,
            });
        }
    }

    // Group prep tasks by (strand, reference text). The reference bytes fully
    // determine the WFA result for a given oriented query, so one WFA call per
    // group suffices. Using the actual bytes as the key (not a hash) avoids any
    // collision merging distinct references into one alignment.
    let mut groups: HashMap<(bool, Vec<u8>), Vec<usize>> = HashMap::new();
    for (i, task) in tasks.iter().enumerate() {
        groups
            .entry((task.is_reverse, task.prep.t.clone()))
            .or_default()
            .push(i);
    }
    log::info!(
        "[align-once] {} genome alignments collapsed to {} distinct WFA calls ({:.1}× fewer)",
        tasks.len(),
        groups.len(),
        if groups.is_empty() { 0.0 } else { tasks.len() as f64 / groups.len() as f64 },
    );

    // A marker is typed once per align-once group (the aligned strings are
    // identical across members) and the compact result is attached to every
    // member's PAF record as a `tp:Z:` tag. This is "align-once, report-
    // everywhere typing": one codon-level call, projected across the corpus.
    let marker = typing.and_then(|ctx| ctx.marker_for(query_name));

    for members in groups.values() {
        // All members share (query_oriented, t), so run WFA on the first.
        let representative = &tasks[members[0]];
        let alignment = match wfa_run(&representative.prep) {
            Some(a) => a,
            None => continue,
        };

        // Compute the typing tag once for this group (if typing is active and
        // this query is a catalogue marker).
        let typing_tag: Option<String> = marker.map(|m| {
            let qa: Vec<u8> = alignment.query_aligned.bytes().collect();
            let ta: Vec<u8> = alignment.text_aligned.bytes().collect();
            let bpos = typing
                .map(|ctx| ctx.barcode_positions(&m.name))
                .unwrap_or(&[]);
            let t = crate::typing::type_marker_oriented(
                m, bpos, &qa, &ta, representative.is_reverse,
            );
            crate::typing::TypingWire::from_typing(&t).to_tag()
        });

        for &idx in members {
            let task = &tasks[idx];
            let mut record = wfa_project(
                &alignment,
                &task.prep,
                query,
                query_name,
                task.hit,
                &task.genome_name,
                task.genome_len,
                candidates,
                task.is_reverse,
            );
            if let Some(tag) = &typing_tag {
                record.tags.push(tag.clone());
            }
            records.push(record);
        }
    }

    records.sort_by(sort_records);
    records
}

/// Per-alignment statistics derived from the aligned strings emitted by WFA.
#[derive(Debug, Default, Clone)]
struct AlignmentStats {
    cigar: String,
    matches: usize,
    mismatches: usize,
    insertions: usize, // gaps in target → bases added from query
    deletions: usize,  // gaps in query → bases consumed from target only
    /// Bases consumed from the query (excluding leading/trailing gaps in query_aligned).
    query_consumed: usize,
    /// Bases consumed from the target (excluding leading/trailing gaps in text_aligned).
    target_consumed: usize,
    /// Total CIGAR length.
    alignment_len: usize,
    /// NM-equivalent edit distance.
    edits: usize,
}

impl AlignmentStats {
    fn from_wfa(a: &Alignment) -> Self {
        let q: Vec<u8> = a.query_aligned.bytes().collect();
        let t: Vec<u8> = a.text_aligned.bytes().collect();
        debug_assert_eq!(q.len(), t.len(), "WFA aligned strings must be equal length");

        // Trim leading and trailing positions where BOTH strings are gaps —
        // shouldn't happen with WFA but be defensive.
        // We separately handle leading/trailing single-sided gaps as soft
        // clips at the alignment endpoints.

        // Find first/last index where at least one side is a non-gap base —
        // this is the body of the alignment. Any single-sided gap region at
        // the ends is treated as part of the alignment (insertion/deletion).
        let n = q.len();
        let mut s = Self::default();
        if n == 0 {
            return s;
        }

        let mut cigar = String::with_capacity(n / 4);
        let mut run_op: Option<u8> = None;
        let mut run_len: usize = 0;

        let push_run = |cigar: &mut String, op: u8, len: usize| {
            if len > 0 {
                cigar.push_str(&len.to_string());
                cigar.push(op as char);
            }
        };

        for i in 0..n {
            let qb = q[i];
            let tb = t[i];
            let op: u8;
            if qb == b'-' && tb != b'-' {
                op = b'D';
                s.deletions += 1;
                s.target_consumed += 1;
            } else if tb == b'-' && qb != b'-' {
                op = b'I';
                s.insertions += 1;
                s.query_consumed += 1;
            } else if qb.eq_ignore_ascii_case(&tb) {
                op = b'=';
                s.matches += 1;
                s.query_consumed += 1;
                s.target_consumed += 1;
            } else {
                op = b'X';
                s.mismatches += 1;
                s.query_consumed += 1;
                s.target_consumed += 1;
            }

            if Some(op) == run_op {
                run_len += 1;
            } else {
                if let Some(prev) = run_op {
                    push_run(&mut cigar, prev, run_len);
                }
                run_op = Some(op);
                run_len = 1;
            }
        }
        if let Some(op) = run_op {
            push_run(&mut cigar, op, run_len);
        }

        s.cigar = cigar;
        s.alignment_len = n;
        s.edits = s.mismatches + s.insertions + s.deletions;
        s
    }
}

/// Number of bases consumed from `consumed` while `gapped` is leading-gap.
/// E.g. consumed = "ACGT...", gapped = "----..." → returns 4.
fn leading_gap_consumed(gapped: &str, consumed: &str) -> usize {
    gapped
        .bytes()
        .zip(consumed.bytes())
        .take_while(|&(g, _)| g == b'-')
        .filter(|&(_, c)| c != b'-')
        .count()
}

fn reverse_complement(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    for &b in s.iter().rev() {
        out.push(match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => b'N',
        });
    }
    out
}

fn estimate_mapq(hit: &ContainmentHit, all_candidates: &[ContainmentHit]) -> u8 {
    if all_candidates.len() <= 1 {
        return 60;
    }
    let best = all_candidates[0].containment;
    let second = all_candidates.get(1).map(|c| c.containment).unwrap_or(0.0);
    let gap = if best > 0.0 { (best - second) / best } else { 0.0 };
    let containment_component = (hit.containment * 30.0) as u8;
    let gap_component = (gap * 30.0) as u8;
    containment_component.saturating_add(gap_component).min(60)
}

fn containment_tags(hit: &ContainmentHit, query_len: usize) -> Vec<String> {
    let as_score = (hit.containment * query_len as f64) as usize;
    let mut tags = vec![
        format!("AS:i:{}", as_score),
        format!("ct:f:{:.4}", hit.containment),
        format!("ic:f:{:.1}", hit.info_score),
    ];
    // Bayesian posterior probability tags — statistically calibrated scores.
    // bp: P(true containment ≥ 0.5 | observed hits, N sampled)
    // bq: P(true containment ≥ 0.9 | observed hits, N sampled) — high-conf
    // ba: Bayesian ANI estimate (Laplace-smoothed posterior mean)
    if let Some(bp) = hit.bayes_prob {
        tags.push(format!("bp:f:{:.4}", bp));
    }
    if let Some(bq) = hit.bayes_prob_hc {
        tags.push(format!("bq:f:{:.4}", bq));
    }
    if let Some(ba) = hit.bayes_ani {
        tags.push(format!("ba:f:{:.4}", ba));
    }
    tags.push(format!("n_eff:i:{}", hit.total_query_kmers));
    tags
}

/// Total order over output records: descending alignment score, then
/// `(target_name, target_start, strand)` as tiebreakers.
///
/// The tiebreakers are what make the output *deterministic*: sorting by score
/// alone leaves tied records (e.g. several genomes carrying an identical gene)
/// in whatever order they were produced, which differs between the per-genome
/// and align-once paths because align-once emits records grouped by shared
/// reference window. With the tiebreakers, both paths emit byte-identical
/// files, and downstream `max_target_seqs` truncation picks the same records.
fn sort_records(a: &PafRecord, b: &PafRecord) -> std::cmp::Ordering {
    let a_score = extract_as_tag(a);
    let b_score = extract_as_tag(b);
    b_score
        .partial_cmp(&a_score)
        .unwrap_or(std::cmp::Ordering::Equal)
        .then_with(|| a.target_name.cmp(&b.target_name))
        .then_with(|| a.target_start.cmp(&b.target_start))
        .then_with(|| a.strand.cmp(&b.strand))
}

fn extract_as_tag(record: &PafRecord) -> f64 {
    record
        .tags
        .iter()
        .find_map(|t| t.strip_prefix("AS:i:").and_then(|v| v.parse::<f64>().ok()))
        .unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alignment_stats_perfect_match() {
        // Both strings identical → 4 matches, no edits.
        let a = Alignment {
            score: 0,
            query_aligned: "ACGT".to_string(),
            text_aligned: "ACGT".to_string(),
        };
        let s = AlignmentStats::from_wfa(&a);
        assert_eq!(s.matches, 4);
        assert_eq!(s.mismatches, 0);
        assert_eq!(s.insertions, 0);
        assert_eq!(s.deletions, 0);
        assert_eq!(s.cigar, "4=");
        assert_eq!(s.edits, 0);
        assert_eq!(s.alignment_len, 4);
    }

    #[test]
    fn alignment_stats_mismatch_in_middle() {
        // Single substitution.
        let a = Alignment {
            score: 4,
            query_aligned: "ACGT".to_string(),
            text_aligned: "ACAT".to_string(),
        };
        let s = AlignmentStats::from_wfa(&a);
        assert_eq!(s.matches, 3);
        assert_eq!(s.mismatches, 1);
        assert_eq!(s.cigar, "2=1X1=");
        assert_eq!(s.edits, 1);
    }

    #[test]
    fn alignment_stats_with_indels() {
        // Insertion in query (gap in text) + deletion (gap in query).
        let a = Alignment {
            score: 0,
            query_aligned: "AC-GT".to_string(),
            text_aligned: "ACAGT".to_string(),
        };
        let s = AlignmentStats::from_wfa(&a);
        assert_eq!(s.matches, 4);
        assert_eq!(s.deletions, 1);
        assert_eq!(s.insertions, 0);
        assert_eq!(s.cigar, "2=1D2=");
        assert_eq!(s.edits, 1);
    }

    #[test]
    fn wfa_end_to_end_smoke() {
        // Drives the rust_wfa crate end-to-end, then inspects the CIGAR.
        let q = "ACGTACGTACGT";
        let t = "ACGTACGTACGTAA"; // exact match in prefix, two extra bases
        let aln = wavefront_align(q, t, &default_penalties()).unwrap();
        let s = AlignmentStats::from_wfa(&aln);
        // The first 12 bases match exactly. WFA aligns to score=0 with all
        // matches. (Trailing bases of t are not consumed because alignment
        // can stop where the score is best.)
        assert!(s.matches >= 12);
        assert_eq!(s.mismatches, 0);
        assert!(s.cigar.contains('='));
    }

    #[test]
    fn reverse_complement_basic() {
        assert_eq!(reverse_complement(b"ACGT"), b"ACGT");
        assert_eq!(reverse_complement(b"AAAA"), b"TTTT");
        assert_eq!(reverse_complement(b"AGCN"), b"NGCT");
    }
}
