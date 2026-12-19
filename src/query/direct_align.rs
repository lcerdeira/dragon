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
//!   * `AS:i:` — alignment score, matched bases minus edit columns (hits are
//!     ranked on it); for a containment-only row, the k-mer estimate of the
//!     matched bases.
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
    // True when the index was NOT built from assemblies. The genome path is
    // then a walk over the input file's contents in file order, which for
    // reads is a concatenation of read-paths and not a genome — so the
    // reference must be assembled from the unitigs the seeds hit instead.
    // See `unitig_local_reference`.
    path_is_not_a_genome: bool,
) -> Vec<PafRecord> {
    if align_once {
        return direct_align_once(
            query, query_name, candidates, path_index, unitigs, max_candidates, typing,
            path_is_not_a_genome,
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

        if path_is_not_a_genome {
            let seeds: Vec<&crate::index::fm::SeedHit> = hit.seeds.iter().collect();
            if let Some(prep) = reads_prep(query, &seeds, unitigs) {
                if let Some(alignment) = wfa_run(&prep) {
                    records.push(wfa_project(
                        &alignment, &prep, query, query_name, hit, &genome_name,
                        genome_len, candidates, false,
                    ));
                }
            }
            continue;
        }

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
    let pen = default_penalties();
    // Counted here, at the function's own entry, and not at any of its three
    // call sites: a counter on one call site reads exactly like work that
    // never happens, which is how the first two counter runs were wasted.
    crate::instrument::alignment(prep.query_oriented.len(), prep.t.len());
    let mut alignment = wavefront_align(q_str, t_str, &pen).ok()?;
    if pad_gap_fix_enabled() {
        let mut q = std::mem::take(&mut alignment.query_aligned).into_bytes();
        let mut t = std::mem::take(&mut alignment.text_aligned).into_bytes();
        realign_ends_free(&mut q, &mut t, &pen);
        alignment.query_aligned = String::from_utf8(q).ok()?;
        alignment.text_aligned = String::from_utf8(t).ok()?;
    }
    Some(alignment)
}

/// Runtime switch for the reference-padding clean-up (on by default):
/// `DRAGON_PAD_GAP_FIX=0` restores the previous reporting, in which the
/// `ALIGN_PAD` flanks are counted as deletions. For A/B measurement only.
fn pad_gap_fix_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("DRAGON_PAD_GAP_FIX").as_deref(),
            Ok("0") | Ok("off") | Ok("false")
        )
    })
}

/// How much of the query, at each end, is re-aligned with the reference end
/// free. The flank is `ALIGN_PAD` long, so a gap that absorbs it sits within
/// a few tens of bases of the end.
const END_REALIGN_QUERY: usize = 64;
/// The re-aligned stretch starts right after this many exact-match columns,
/// so that fixing its first column to the global alignment costs nothing.
const END_ANCHOR_RUN: usize = 8;

/// Make both ends of a GLOBAL alignment behave as if the reference ends were
/// free.
///
/// The reference window is the estimated locus plus `ALIGN_PAD` on each side
/// and WFA aligns globally, so each flank must be paid for as a gap in the
/// query. That gap belongs at the very end, where it is trimmed from the
/// report. But a global aligner is indifferent to where it goes, and puts it
/// *inside* the alignment whenever the bases beyond it can be matched to the
/// far end of the flank instead:
///
/// ```text
/// query  ...ACGTAC--------------------GT        ...ACGTACGT--------------------
/// ref    ...ACGTACGTTGCA............AAGT   =>   ...ACGTACGTTGCA............AAGT
/// ```
///
/// For an exact match that is a tie (one time in four for one base). For a
/// divergent read it is a strict improvement of the global score: a mismatch
/// in the last few bases is "repaired" by borrowing a matching base from the
/// flank. Either way the report gains a ~20 bp deletion — an exact 1 kb match
/// came out as 98.04% (29% of exact hits on 127,016 S. aureus genomes), and
/// 150 bp reads at 5% divergence as ~84% (one read in six).
///
/// Under ends-free scoring the terminal gap costs nothing, so an internal gap
/// has to pay for itself with the matches it buys. This function applies that
/// scoring to the last (and first) `END_REALIGN_QUERY` query bases with a
/// small affine-gap DP, using the same penalties as WFA, and leaves the rest
/// of the alignment exactly as WFA produced it. It only runs when the end
/// region holds a gap in the query, i.e. when there may be something to fix;
/// a real deletion there survives whenever it pays for itself (a 2 bp
/// deletion needs about four matching bases after it, a 20 bp one sixteen).
///
/// `q` is the gapped query, `t` the gapped reference, column for column.
fn realign_ends_free(q: &mut Vec<u8>, t: &mut Vec<u8>, pen: &Penalties) {
    if q.is_empty() || q.len() != t.len() {
        return;
    }
    realign_trailing_end_free(q, t, pen);
    // The leading end is the trailing end of the reversed alignment.
    q.reverse();
    t.reverse();
    realign_trailing_end_free(q, t, pen);
    q.reverse();
    t.reverse();
}

fn realign_trailing_end_free(q: &mut Vec<u8>, t: &mut Vec<u8>, pen: &Penalties) {
    let n = q.len();
    let pad_col = |i: usize| q[i] == b'-' && t[i] != b'-';
    let lead = (0..n).take_while(|&i| pad_col(i)).count();
    let trail = (0..n).rev().take_while(|&i| pad_col(i)).count();
    if lead + trail >= n {
        return;
    }
    let body_end = n - trail;

    // The end region: the last END_REALIGN_QUERY query bases before the
    // terminal gap. Nothing to do unless it holds a gap in the query.
    let mut c = body_end;
    let mut q_bases = 0usize;
    let mut gap_cols = 0usize;
    while c > lead && q_bases < END_REALIGN_QUERY {
        c -= 1;
        if q[c] == b'-' {
            gap_cols += 1;
        } else {
            q_bases += 1;
        }
    }
    if gap_cols == 0 {
        return;
    }

    // Move the cut left until it follows a run of exact matches, so the DP
    // starts from a column that is certainly right. If the alignment start is
    // reached first, that start is not trustworthy either (the leading flank
    // may have been absorbed too): re-align the whole query with both
    // reference ends free. Only short queries get that far.
    let is_match = |i: usize| q[i] != b'-' && q[i].eq_ignore_ascii_case(&t[i]);
    let mut anchored = false;
    while c > lead {
        if c - lead >= END_ANCHOR_RUN && (c - END_ANCHOR_RUN..c).all(|i| is_match(i)) {
            anchored = true;
            break;
        }
        c -= 1;
        if q[c] != b'-' {
            q_bases += 1;
        }
        if q_bases > 4 * END_REALIGN_QUERY {
            return; // no anchor in reach: leave WFA's alignment alone
        }
    }
    if !anchored {
        c = 0;
    }

    let qs: Vec<u8> = q[c..n].iter().copied().filter(|&b| b != b'-').collect();
    let ts: Vec<u8> = t[c..n].iter().copied().filter(|&b| b != b'-').collect();
    let Some((qa, ta)) = align_reference_end_free(&qs, &ts, pen, !anchored) else {
        return;
    };
    q.truncate(c);
    t.truncate(c);
    q.extend_from_slice(&qa);
    t.extend_from_slice(&ta);
}

/// Affine-gap alignment of all of `qs` against part of `ts`. The end of `ts`
/// is always free; its start is fixed to the start of `qs` unless
/// `free_start`, in which case it is free too (semi-global). Returns the two
/// gapped strings, the unaligned ends of `ts` included as terminal gaps in the
/// query (which `AlignmentStats::from_wfa` drops from the report).
///
/// Costs follow WFA's gap-affine model: a mismatch costs `mismatch_pen`, a gap
/// of length L costs `open_pen + L * extd_pen`, a match costs nothing.
fn align_reference_end_free(
    qs: &[u8],
    ts: &[u8],
    pen: &Penalties,
    free_start: bool,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let (m, r) = (qs.len(), ts.len());
    if m == 0 {
        return None;
    }
    const INF: i64 = i64::MAX / 4;
    // Costs are scaled so that one unit is left over to count gap columns:
    // among alignments of equal WFA cost the one with the fewest gap columns
    // wins (six mismatches rather than a nine-base insertion that costs the
    // same), everywhere in the matrix and at the free end.
    const SCALE: i64 = 1 << 16;
    let x = pen.mismatch_pen as i64 * SCALE;
    let o = pen.open_pen as i64 * SCALE;
    let e = pen.extd_pen as i64 * SCALE + 1;
    let w = r + 1;
    let at = |i: usize, j: usize| i * w + j;
    // mm: last column pairs two bases; ins: query base against a gap in the
    // reference; del: reference base against a gap in the query.
    let mut mm = vec![INF; (m + 1) * w];
    let mut ins = vec![INF; (m + 1) * w];
    let mut del = vec![INF; (m + 1) * w];
    mm[at(0, 0)] = 0;
    for j in 1..=r {
        if free_start {
            mm[at(0, j)] = 0; // skipping reference bases before the query is free
        } else {
            del[at(0, j)] = o + e * j as i64;
        }
    }
    for i in 1..=m {
        ins[at(i, 0)] = o + e * i as i64;
        for j in 1..=r {
            let sub = if qs[i - 1].eq_ignore_ascii_case(&ts[j - 1]) { 0 } else { x };
            let d = at(i - 1, j - 1);
            mm[at(i, j)] = mm[d].min(ins[d]).min(del[d]) + sub;
            // With a free start, a query base may not hang over reference
            // that is still available before it: the query is aligned end
            // to end, only the reference ends are free.
            let u = at(i - 1, j);
            if !(free_start && i == 1) {
                ins[at(i, j)] = (mm[u] + o + e).min(ins[u] + e).min(del[u] + o + e);
            }
            let l = at(i, j - 1);
            del[at(i, j)] = (mm[l] + o + e).min(del[l] + e).min(ins[l] + o + e);
        }
    }

    // Free end in the reference: the best cell of the last row. The query
    // itself is aligned end to end, so it may only finish in an insertion
    // (query overhang) where the reference is exhausted; and a trailing
    // deletion can never be optimal. Remaining ties go to the shortest
    // reference prefix.
    #[derive(Clone, Copy, PartialEq)]
    enum St {
        Mm,
        Ins,
        Del,
    }
    let (mut best, mut j, mut st) = (INF, 0usize, St::Mm);
    for jj in 0..=r {
        if mm[at(m, jj)] < best {
            (best, j, st) = (mm[at(m, jj)], jj, St::Mm);
        }
    }
    if ins[at(m, r)] < best {
        (best, j, st) = (ins[at(m, r)], r, St::Ins);
    }
    if best >= INF {
        return None;
    }

    let mut qa: Vec<u8> = Vec::with_capacity(m + r);
    let mut ta: Vec<u8> = Vec::with_capacity(m + r);
    // Unaligned remainder of the reference: the terminal gap.
    for &b in ts[j..].iter().rev() {
        qa.push(b'-');
        ta.push(b);
    }
    let mut i = m;
    while i > 0 || (j > 0 && !free_start) {
        match st {
            St::Mm => {
                let sub = if qs[i - 1].eq_ignore_ascii_case(&ts[j - 1]) { 0 } else { x };
                let here = mm[at(i, j)] - sub;
                qa.push(qs[i - 1]);
                ta.push(ts[j - 1]);
                i -= 1;
                j -= 1;
                let d = at(i, j);
                st = if mm[d] == here {
                    St::Mm
                } else if del[d] == here {
                    St::Del
                } else {
                    St::Ins
                };
            }
            St::Ins => {
                let here = ins[at(i, j)];
                qa.push(qs[i - 1]);
                ta.push(b'-');
                i -= 1;
                let u = at(i, j);
                st = if mm[u] + o + e == here {
                    St::Mm
                } else if ins[u] + e == here {
                    St::Ins
                } else {
                    St::Del
                };
            }
            St::Del => {
                let here = del[at(i, j)];
                qa.push(b'-');
                ta.push(ts[j - 1]);
                j -= 1;
                let l = at(i, j);
                st = if mm[l] + o + e == here {
                    St::Mm
                } else if del[l] + e == here {
                    St::Del
                } else {
                    St::Ins
                };
            }
        }
        // On the first row / column only one move exists (the origin itself
        // ends the walk), so the walk cannot leave the matrix.
        if i == 0 {
            st = St::Del;
        } else if j == 0 {
            st = St::Ins;
        }
    }
    // Free start: the reference bases before the query are the leading gap.
    for &b in ts[..j].iter().rev() {
        qa.push(b'-');
        ta.push(b);
    }
    qa.reverse();
    ta.reverse();
    Some((qa, ta))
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
    score_by_alignment(&mut tags, num_matches, stats.edits);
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
                score_by_alignment(&mut tags, ga.num_matches, ga.edit_distance);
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
    path_is_not_a_genome: bool,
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

        // Typing rides this path, so the reads route has to exist here too —
        // not only on the default one. An index built from reads has no genome
        // to walk, so the reference comes from the unitig layout.
        if path_is_not_a_genome {
            let seeds: Vec<&crate::index::fm::SeedHit> = hit.seeds.iter().collect();
            if let Some(prep) = reads_prep(query, &seeds, unitigs) {
                tasks.push(PrepTask {
                    prep,
                    hit,
                    genome_name: genome_name.clone(),
                    genome_len,
                    is_reverse: false,
                });
            }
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

        // Terminal runs of gaps in the QUERY are the `ALIGN_PAD` reference
        // flanks that a global alignment has to pay for. They are not part of
        // the alignment: counting them made an exact match report 40 extra
        // columns, 40 edits and a subject end 40 bp too far. They are skipped
        // here, so CIGAR, alignment length, edit distance and the reference
        // span all describe the aligned region only. (Terminal gaps in the
        // reference — query overhanging the window — are still reported.)
        let n = q.len();
        let mut s = Self::default();
        if n == 0 {
            return s;
        }
        let (lead, trail) = if pad_gap_fix_enabled() {
            let lead = q
                .iter()
                .zip(t.iter())
                .take_while(|&(&qb, &tb)| qb == b'-' && tb != b'-')
                .count();
            let trail = q
                .iter()
                .zip(t.iter())
                .rev()
                .take_while(|&(&qb, &tb)| qb == b'-' && tb != b'-')
                .count();
            (lead, trail)
        } else {
            (0, 0)
        };
        if lead + trail >= n {
            return s;
        }
        let (q, t) = (&q[lead..n - trail], &t[lead..n - trail]);
        let n = q.len();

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

/// Replace the `AS:i:` tag of an aligned hit by the score of its alignment:
/// matched bases minus edit columns (mismatches and gap bases).
///
/// Hits are sorted, de-duplicated per genome and cut to `max_target_seqs` on
/// this tag, within a shard and again when shards are merged, so it decides
/// which hits are reported. The k-mer estimate that selected the candidate
/// (it stays in `ct:f:`) cannot do that job: several genomes tie at
/// containment 1.0 and the cut then falls by name, so of the 80 alignments
/// computed for a read (10 per shard) the 10 kept were not the 10 best.
///
/// Matched bases alone are not enough either. A genome carrying a 4 bp
/// insertion inside the query still matches every query base, so it ties with
/// the exact copies; subtracting the edit columns puts the exact copies first.
fn score_by_alignment(tags: &mut [String], num_matches: usize, edits: usize) {
    if !crate::query::containment::position_credit_enabled() {
        return;
    }
    if let Some(as_tag) = tags.iter_mut().find(|t| t.starts_with("AS:i:")) {
        *as_tag = format!("AS:i:{}", num_matches as i64 - edits as i64);
    }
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

    // ---- reference-padding gaps ----

    const GENE: &str = "TTGACCATGCAGGCTAAC"; // 18 bp
    const LEFT: &str = "GGGGCCCCAAAATTTTGGCC"; // 20 bp flank
    const RIGHT: &str = "CAGTCAGTCAGTCAGTCAGT"; // 20 bp flank

    fn stats_after_realign(q: &str, t: &str) -> (String, AlignmentStats) {
        let mut qb = q.as_bytes().to_vec();
        let mut tb = t.as_bytes().to_vec();
        realign_ends_free(&mut qb, &mut tb, &default_penalties());
        let a = Alignment {
            score: 0,
            query_aligned: String::from_utf8(qb).unwrap(),
            text_aligned: String::from_utf8(tb).unwrap(),
        };
        let s = AlignmentStats::from_wfa(&a);
        (a.query_aligned, s)
    }

    #[test]
    #[test]
    fn the_aligner_is_counted_where_the_work_happens() {
        // Three counter sweeps on the cluster were wasted because the counter
        // sat on one call site of an entry point with three, and a counter in
        // the wrong place reads exactly like work that never happens. This
        // test fails if the alignment counter ever leaves `wfa_run` again.
        let _ = crate::instrument::take();
        let prep = AlignPrep {
            query_oriented: b"ACGTACGTACGTACGTACGT".to_vec(),
            t: b"ACGTACGTACGTACGTACGT".to_vec(),
            extract_window_start: 0,
        };
        wfa_run(&prep).expect("alignment");
        let (_, _, alignments, cells) = crate::instrument::take();
        assert_eq!(alignments, 1, "wfa_run ran but was not counted");
        assert_eq!(cells, 400, "cells should be query_len x ref_len");
    }

    fn terminal_pad_gaps_are_not_part_of_the_alignment() {
        // Exact match inside a window padded by 20 bp on each side.
        let t = format!("{LEFT}{GENE}{RIGHT}");
        let q = format!("{}{GENE}{}", "-".repeat(20), "-".repeat(20));
        let (_, s) = stats_after_realign(&q, &t);
        assert_eq!(s.cigar, "18=");
        assert_eq!(s.alignment_len, 18);
        assert_eq!(s.target_consumed, 18, "reference span must exclude the flanks");
        assert_eq!((s.deletions, s.edits), (0, 0));
    }

    #[test]
    fn pad_gap_left_inside_the_trailing_end_is_moved_out() {
        // The right flank happens to end with the gene's last two bases, so
        // WFA may leave them beyond the 20 bp gap. Same cost, wrong report.
        let right = format!("{}AC", &RIGHT[..18]);
        let t = format!("{LEFT}{GENE}{right}");
        let q = format!("{}{}{}{}", "-".repeat(20), &GENE[..16], "-".repeat(20), &GENE[16..]);
        assert_eq!(q.len(), t.len());
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(q_fixed, format!("{}{GENE}{}", "-".repeat(20), "-".repeat(20)));
        assert_eq!(s.cigar, "18=", "an exact match must not carry an internal gap");
        assert_eq!((s.alignment_len, s.target_consumed, s.edits), (18, 18, 0));
    }

    #[test]
    fn pad_gap_left_inside_the_leading_end_is_moved_out() {
        let left = format!("TTG{}", &LEFT[3..]);
        let t = format!("{left}{GENE}{RIGHT}");
        let q = format!("{}{}{}{}", &GENE[..3], "-".repeat(20), &GENE[3..], "-".repeat(20));
        assert_eq!(q.len(), t.len());
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(q_fixed, format!("{}{GENE}{}", "-".repeat(20), "-".repeat(20)));
        assert_eq!(s.cigar, "18=");
        assert_eq!((s.alignment_len, s.target_consumed, s.edits), (18, 18, 0));
    }

    #[test]
    fn pad_gap_bought_with_a_borrowed_match_is_removed() {
        // A divergent read: its last base differs from the reference, and the
        // flank happens to end in that base. Globally, a 20 bp gap plus one
        // match (46) beats one mismatch plus the terminal gap (50), so WFA
        // reports a 20 bp deletion. With the reference end free the mismatch
        // costs 4 and the gap 46.
        let body = "ACGTTGCA".repeat(6); // 48 bp, read = body + "T"
        let t = format!("{LEFT}{body}G{}T", &RIGHT[..19]);
        let q = format!("{}{body}{}T", "-".repeat(20), "-".repeat(20));
        assert_eq!(q.len(), t.len());
        let before = AlignmentStats::from_wfa(&Alignment {
            score: 0,
            query_aligned: q.clone(),
            text_aligned: t.clone(),
        });
        assert_eq!((before.deletions, before.alignment_len), (20, 69));
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(q_fixed, format!("{}{body}T{}", "-".repeat(20), "-".repeat(20)));
        assert_eq!(s.cigar, "48=1X");
        assert_eq!((s.alignment_len, s.target_consumed, s.deletions), (49, 49, 0));

        // The same at the leading end, with the flank split into two gaps.
        let t = format!("A{}C{}G{body}{RIGHT}", &LEFT[..9], &LEFT[..9]);
        let q = format!("A{}C{}T{body}{}", "-".repeat(9), "-".repeat(9), "-".repeat(20));
        assert_eq!(q.len(), t.len());
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(s.deletions, 0, "{q_fixed}");
        assert_eq!(s.alignment_len, 51);
        assert!(s.matches >= 48);
    }

    #[test]
    fn real_indels_are_left_alone() {
        // (a) a deletion in the middle of the query: nowhere near an end.
        let body = "ACGTTGCA".repeat(20); // 160 bp
        let t = format!("{}TTTTT{}", &body[..80], &body[80..]);
        let q = format!("{}-----{}", &body[..80], &body[80..]);
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(q_fixed, q, "an internal deletion must not move");
        assert_eq!(s.cigar, "80=5D80=");

        // (b) a 2 bp deletion ten bases from the end pays for itself.
        let t = "ACGTACGTACGTACGTTTGATTCCAGAC";
        let q = "ACGTACGTACGTACGT--GATTCCAGAC";
        let (q_fixed, s) = stats_after_realign(q, t);
        assert_eq!(q_fixed, q);
        assert_eq!(s.cigar, "16=2D10=");

        // (c) a deletion near the end that pays for itself: 6 bp missing from
        // the read, followed by 14 bases that match only after the gap.
        let head = "GATTACAGGCTTAACCGTGA"; // 20 bp
        let tail = "CCATGGTTCAAGTC"; // 14 bp
        let t = format!("{LEFT}{head}TTTTTT{tail}{RIGHT}");
        let q = format!("{}{head}------{tail}{}", "-".repeat(20), "-".repeat(20));
        let (q_fixed, s) = stats_after_realign(&q, &t);
        assert_eq!(q_fixed, q, "a real deletion must stay where it is");
        assert_eq!(s.cigar, "20=6D14=");
    }

    #[test]
    fn divergent_short_reads_carry_no_flank_deletion() {
        // End to end through the real aligner: reads of 40–150 bp with 5% or
        // 15% random substitutions (no indels), aligned against the true locus
        // padded by random 20 bp flanks. No read has an indel, so no report
        // may claim a flank-sized deletion, and none may score worse than the
        // gapless truth once the flanks are free.
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 33) as u32
        };
        let mut checked = 0usize;
        for round in 0..1200u32 {
            let len = [40usize, 75, 150][(round % 3) as usize];
            let rate = if round % 2 == 0 { 5 } else { 15 };
            let mut dna = |n: usize| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(next() & 3) as usize]).collect() };
            let locus = dna(len);
            let (left, right) = (dna(20), dna(20));
            let mut read = locus.clone();
            let mut true_matches = len;
            for b in read.iter_mut() {
                if next() % 100 < rate {
                    let shift = 1 + (next() % 3) as usize;
                    let i = b"ACGT".iter().position(|x| x == b).unwrap();
                    *b = b"ACGT"[(i + shift) % 4];
                    true_matches -= 1;
                }
            }
            let prep = AlignPrep {
                query_oriented: read,
                t: [left, locus, right].concat(),
                extract_window_start: 0,
            };
            let aln = wfa_run(&prep).expect("alignment");
            let s = AlignmentStats::from_wfa(&aln);
            assert!(
                s.deletions < 4,
                "len {len} rate {rate}%: {} deleted bases reported\n{}\n{}",
                s.deletions, aln.query_aligned, aln.text_aligned
            );
            assert_eq!(s.query_consumed, len);
            // Never worse, under ends-free scoring, than the gapless truth.
            let mut cost = 4 * s.mismatches;
            let mut run = 0usize;
            for (qb, tb) in aln.query_aligned.bytes().zip(aln.text_aligned.bytes()) {
                if (qb == b'-') != (tb == b'-') {
                    run += 1;
                } else if run > 0 {
                    cost += 6 + 2 * run;
                    run = 0;
                }
            }
            let lead = aln.query_aligned.bytes().take_while(|&b| b == b'-').count();
            if lead > 0 {
                cost -= 6 + 2 * lead; // the leading flank is free
            }
            assert!(
                cost <= 4 * (len - true_matches),
                "len {len} rate {rate}%: cost {cost}, the gapless alignment costs {}\n{}\n{}",
                4 * (len - true_matches), aln.query_aligned, aln.text_aligned
            );
            checked += 1;
        }
        assert_eq!(checked, 1200);
    }

    #[test]
    fn exact_match_in_padded_window_reports_clean_alignment() {
        // End to end through the real aligner, for flanks that create the tie
        // at the trailing end, at the leading end, and at neither.
        let gene: String = (0..300)
            .map(|i: u32| b"ACGT"[((i.wrapping_mul(2654435761) >> 13) & 3) as usize] as char)
            .collect();
        let (g0, gn) = (&gene[..2], &gene[gene.len() - 2..]);
        for (left, right) in [
            (LEFT.to_string(), format!("{}{gn}", &RIGHT[..18])),
            (format!("{g0}{}", &LEFT[2..]), RIGHT.to_string()),
            (LEFT.to_string(), RIGHT.to_string()),
        ] {
            let prep = AlignPrep {
                query_oriented: gene.as_bytes().to_vec(),
                t: format!("{left}{gene}{right}").into_bytes(),
                extract_window_start: 0,
            };
            let aln = wfa_run(&prep).expect("alignment");
            let s = AlignmentStats::from_wfa(&aln);
            assert_eq!(s.cigar, "300=", "flanks {left} / {right}");
            assert_eq!((s.alignment_len, s.target_consumed, s.edits), (300, 300, 0));
            assert_eq!(leading_gap_consumed(&aln.query_aligned, &aln.text_aligned), 20);
        }
    }

    #[test]
    fn reverse_complement_basic() {
        assert_eq!(reverse_complement(b"ACGT"), b"ACGT");
        assert_eq!(reverse_complement(b"AAAA"), b"TTTT");
        assert_eq!(reverse_complement(b"AGCN"), b"NGCT");
    }
}

// ---------------------------------------------------------------------------
// Query-guided reference assembly from unitigs
// ---------------------------------------------------------------------------

/// Build a local reference for `query` by laying out the unitigs its seeds hit,
/// in the coordinate frame of the query itself.
///
/// This exists because reconstructing a reference by walking a GENOME PATH is
/// only meaningful when the input had a genome. Dragon stores one path per
/// input file: for an assembly that path reconstructs the genome, but for a
/// FASTQ it is a concatenation of thousands of read-paths in *read order*, so
/// the extracted window is a chimera of unrelated fragments. Measured on real
/// CRyPTIC reads, katG spanned the query at coverage 1.000 and only 58%
/// identity, and cleaning the graph did not help: raising `--min-abundance`
/// lifted unitig N50 from 49 bp to 5,169 bp and moved identity by nothing
/// (`docs/design/reads-mode-architecture.md`).
///
/// The seeds already carry the answer. A seed says "query position q matches
/// unitig u at offset o", which places the whole of unitig u at query-space
/// position `q - o`. Laying every hit unitig at its implied position
/// reconstructs the region the query actually came from, using no path at all.
///
/// That makes it correct for both kinds of input rather than a reads-only
/// special case: on an assembly the seeds visit unitigs in genome order and the
/// layout agrees with the genome; on reads they visit them in the order the
/// query implies, which is the biologically right one.
///
/// Positions no unitig covers are left as `b'N'`. That is deliberate — it says
/// "no evidence here" and costs a mismatch, rather than silently splicing in
/// whatever sequence happened to be adjacent in the file.
pub fn unitig_local_reference(
    query_len: usize,
    seeds: &[&crate::index::fm::SeedHit],
    unitigs: &UnitigSet,
    pad: usize,
) -> Option<(Vec<u8>, usize)> {
    if seeds.is_empty() || query_len == 0 {
        return None;
    }

    // Each seed implies where its whole unitig sits in query space, and how
    // strongly the query supports it. The support is the number of query bases
    // that matched exactly: a unitig anchored by long exact matches is far more
    // likely to be the one the query came from than one sharing a single k-mer.
    struct Placement {
        start: i64,
        is_reverse: bool,
        support: u32,
    }
    let mut placed: HashMap<u32, Placement> = HashMap::new();
    for s in seeds {
        let ulen = match unitigs.unitigs.get(s.unitig_id as usize) {
            Some(u) => u.sequence.len as i64,
            None => continue,
        };
        // Forward: query q aligns to unitig offset o, so the unitig starts at
        // q - o. Reverse: the query matches the reverse complement, where the
        // same seed sits at RC offset (ulen - o - match_len).
        let start = if s.is_reverse {
            s.query_pos as i64 - (ulen - s.offset as i64 - s.match_len as i64)
        } else {
            s.query_pos as i64 - s.offset as i64
        };
        placed
            .entry(s.unitig_id)
            .and_modify(|p| p.support = p.support.saturating_add(s.match_len as u32))
            .or_insert(Placement {
                start,
                is_reverse: s.is_reverse,
                support: s.match_len as u32,
            });
    }
    if placed.is_empty() {
        return None;
    }

    let pad = pad as i64;
    let span = (query_len as i64 + 2 * pad) as usize;

    // Positions are decided by a weighted vote, not by whichever unitig was
    // written first.
    //
    // Several unitigs routinely cover the same position -- measured at 153% of
    // query length on a lineage barcode marker, where the query is short enough
    // that repeats and near-paralogues all place themselves across it. Letting
    // the first writer win made that position depend on unitig numbering, which
    // on a barcode SNP is a coin flip: it called resistance correctly (long
    // genes, few collisions) while getting the lineage wrong on every sample.
    //
    // A tie is left as N rather than broken arbitrarily. An N-containing codon
    // translates to X, which matches no catalogue rule, so genuine ambiguity
    // becomes an honest no-call instead of a guess.
    let mut votes: Vec<[u32; 4]> = vec![[0; 4]; span];
    // One allocation per placed unitig, not two: a reverse-strand unitig is
    // read backwards with its bases complemented in place of building its
    // reverse complement as a second Vec. With the per-position seed budget a
    // marker places far fewer unitigs than it did unbounded, but this is the
    // inner loop of every marker of every sample, and the earlier unbounded
    // version spent over an hour on one sample largely here.
    for (uid, p) in placed.iter() {
        let seq = unitigs.get_sequence(*uid);
        let n = seq.len();
        for i in 0..n {
            let b = if p.is_reverse {
                complement(seq[n - 1 - i])
            } else {
                seq[i]
            };
            let pos = p.start + pad + i as i64;
            if pos < 0 || pos >= span as i64 {
                continue;
            }
            if let Some(bi) = base_index(b) {
                votes[pos as usize][bi] = votes[pos as usize][bi].saturating_add(p.support);
            }
        }
    }

    let mut reference = vec![b'N'; span];
    let mut covered = 0usize;
    for (pos, v) in votes.iter().enumerate() {
        let best = v.iter().copied().max().unwrap_or(0);
        if best == 0 {
            continue; // no unitig covers this position
        }
        if v.iter().filter(|&&c| c == best).count() > 1 {
            continue; // genuinely ambiguous -- leave it as a no-call
        }
        let bi = v.iter().position(|&c| c == best).unwrap();
        reference[pos] = b"ACGT"[bi];
        covered += 1;
    }

    if covered == 0 {
        return None;
    }
    Some((reference, covered))
}

/// Index of a base in the ACGT vote table; `None` for anything else.
fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Build the WFA preparation for a read-derived index: one layout from all of
/// the candidate's seeds, with no strand partitioning.
///
/// `partition_seeds` splits seeds by *effective* strand, which it derives from
/// the genome path's orientation for each unitig (`PathStep::is_reverse`). On a
/// read-derived index that path is a walk over the FASTQ, so its orientations
/// carry no genomic meaning and the partition is noise. The layout does not
/// need it: it places each unitig in whichever orientation the seed found it,
/// so a query matching some unitigs forward and others reverse — routine, since
/// the graph stores unitigs canonically — is assembled correctly from one pass.
fn reads_prep(
    query: &[u8],
    seeds: &[&crate::index::fm::SeedHit],
    unitigs: &UnitigSet,
) -> Option<AlignPrep> {
    let (reference, covered) = unitig_local_reference(query.len(), seeds, unitigs, UNITIG_REF_PAD)?;
    log::debug!(
        "[unitig_ref] {} bp layout, {} bases with unitig evidence ({:.1}% of query)",
        reference.len(), covered, 100.0 * covered as f64 / query.len() as f64,
    );
    Some(AlignPrep {
        query_oriented: query.to_vec(),
        t: reference,
        extract_window_start: 0,
    })
}

/// Padding on each side of the query-space layout, so an alignment that runs
/// slightly past the query's own span still has reference to land on.
pub const UNITIG_REF_PAD: usize = 32;

/// Complement of one base; anything that is not ACGT becomes `N`.
fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        _ => b'N',
    }
}

/// Reverse complement, preserving anything that is not ACGT as `N`.
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => b'N',
        })
        .collect()
}

#[cfg(test)]
mod unitig_reference_tests {
    use super::*;
    use crate::index::fm::SeedHit;
    use crate::index::unitig::UnitigSet;

    fn seed(unitig_id: u32, offset: u32, query_pos: usize, match_len: usize,
            is_reverse: bool) -> SeedHit {
        SeedHit { unitig_id, offset, query_pos, match_len, is_reverse, sa_count: 1 }
    }

    /// Build a UnitigSet from literal sequences, the way the index would.
    fn unitig_set(seqs: &[&str]) -> UnitigSet {
        let joined: Vec<Vec<u8>> = seqs.iter().map(|s| s.as_bytes().to_vec()).collect();
        let lengths: Vec<u64> = joined.iter().map(|s| s.len() as u64).collect();
        let mut text = Vec::new();
        for s in &joined {
            text.extend_from_slice(s);
            text.push(b'$');
        }
        UnitigSet::from_fm_text(&text, &lengths)
    }

    #[test]
    fn single_unitig_is_laid_out_at_its_implied_query_position() {
        // A seed says query position 10 matches unitig offset 3, so the unitig
        // begins 7 bases before the query starts.
        let us = unitig_set(&["ACGTACGTACGTACGTACGT"]);
        let s = seed(0, 3, 10, 8, false);
        let (r, covered) = unitig_local_reference(40, &[&s], &us, 5).expect("a reference");
        assert_eq!(r.len(), 50, "query 40 + 2x5 padding");
        assert!(covered > 0);
        // query pos 10 -> buffer index 10 + pad; the unitig's offset-3 base
        // must land there.
        assert_eq!(r[10 + 5], b'T', "unitig offset 3 should sit at query 10");
    }

    /// The case the genome path gets wrong. Two unitigs whose order in the
    /// INPUT FILE is the reverse of the order the query implies: a read-order
    /// walk would splice them backwards, while a query-guided layout puts them
    /// where the query says they go.
    #[test]
    fn unitigs_are_ordered_by_the_query_not_by_their_index() {
        let us = unitig_set(&["GGGGGGGGGG", "AAAAAAAAAA"]);
        // unitig 1 (A-run) matches the START of the query, unitig 0 (G-run) the end.
        let s_a = seed(1, 0, 0, 10, false);
        let s_g = seed(0, 0, 10, 10, false);
        let (r, _) = unitig_local_reference(20, &[&s_a, &s_g], &us, 0).expect("a reference");
        assert_eq!(
            String::from_utf8_lossy(&r),
            "AAAAAAAAAAGGGGGGGGGG",
            "layout must follow the query, not the unitig numbering"
        );
    }

    /// Uncovered stretches stay N rather than being filled with whatever was
    /// adjacent. The aligner should pay a mismatch for absent evidence, not be
    /// handed a plausible-looking splice.
    #[test]
    fn gaps_between_unitigs_are_marked_as_absent_evidence() {
        let us = unitig_set(&["AAAAA", "GGGGG"]);
        let s_a = seed(0, 0, 0, 5, false);
        let s_g = seed(1, 0, 15, 5, false);
        let (r, covered) = unitig_local_reference(20, &[&s_a, &s_g], &us, 0).expect("a reference");
        assert_eq!(covered, 10, "only the two 5 bp unitigs are evidence");
        assert_eq!(&r[0..5], b"AAAAA");
        assert_eq!(&r[5..15], b"NNNNNNNNNN", "no evidence between them");
        assert_eq!(&r[15..20], b"GGGGG");
    }

    /// A seed found on the reverse strand places the reverse complement of its
    /// unitig, not the unitig as stored.
    #[test]
    fn a_reverse_seed_places_the_reverse_complement() {
        // Asymmetric on purpose: a palindrome would pass whether or not the
        // reverse complement was actually taken.
        let us = unitig_set(&["AAAAGGGG"]);
        let s = seed(0, 0, 0, 8, true);
        let (r, _) = unitig_local_reference(8, &[&s], &us, 0).expect("a reference");
        assert_eq!(
            String::from_utf8_lossy(&r),
            "CCCCTTTT",
            "a reverse-strand hit must place RC(unitig)"
        );
    }

    /// The regression that lineage calling exposed. Two unitigs disagree at one
    /// position; the better-supported one must win, regardless of unitig id.
    #[test]
    fn a_contested_position_goes_to_the_better_supported_unitig() {
        //            pos 2 differs:  A vs G
        let us = unitig_set(&["TTGTT", "TTATT"]);
        // unitig 0 (G) is anchored by 3 matched bases, unitig 1 (A) by 30.
        let weak = seed(0, 0, 0, 3, false);
        let strong = seed(1, 0, 0, 30, false);
        let (r, _) = unitig_local_reference(5, &[&weak, &strong], &us, 0).expect("a reference");
        assert_eq!(
            String::from_utf8_lossy(&r), "TTATT",
            "the position must follow the evidence, not the lower unitig id"
        );
        // And the reverse argument order must not change the answer.
        let (r2, _) = unitig_local_reference(5, &[&strong, &weak], &us, 0).expect("a reference");
        assert_eq!(r, r2, "the vote must not depend on seed order");
    }

    /// Equal support is genuine ambiguity, and is reported as such. An N codon
    /// translates to X, which matches no catalogue rule, so this is a no-call
    /// rather than a guess.
    #[test]
    fn an_evenly_contested_position_stays_a_no_call() {
        let us = unitig_set(&["TTGTT", "TTATT"]);
        let a = seed(0, 0, 0, 10, false);
        let b = seed(1, 0, 0, 10, false);
        let (r, covered) = unitig_local_reference(5, &[&a, &b], &us, 0).expect("a reference");
        assert_eq!(String::from_utf8_lossy(&r), "TTNTT", "a tie is a no-call");
        assert_eq!(covered, 4, "the contested position is not counted as evidence");
    }

    #[test]
    fn no_seeds_yields_no_reference() {
        let us = unitig_set(&["ACGT"]);
        assert!(unitig_local_reference(10, &[], &us, 0).is_none());
    }
}
