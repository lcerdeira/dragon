//! Codon-aware variant calling from a WFA aligned pair.
//!
//! Dragon aligns a **query** against a genome **target**. In the typing module
//! the query is a catalogue *reference CDS*, so the aligned columns are, by
//! construction, expressed in the gene's own coordinate frame:
//!
//! * `ref_aln`    — the reference allele (Dragon's `query_aligned`)
//! * `sample_aln` — the sampled genome     (Dragon's `text_aligned`)
//!
//! A mismatch column is therefore a *sample* variant, and its codon number is
//! `ref_pos / 3 + 1`, independent of any genome coordinate. This is what makes
//! a call like `gyrA S83L` a property of the alignment group rather than of an
//! individual genome (see `docs/design/typing-and-genotyping.md`).
//!
//! Scope: SNV → codon substitution is fully modelled. Indels are detected and
//! surfaced at nucleotide level with an in-frame / frameshift flag; downstream
//! protein renumbering across an indel is intentionally out of scope here.

use super::genetic_code::{aa1_to_aa3, translate_codon, translate_codon_with, TransTable};

/// The kind of a single nucleotide-level difference of the sample relative to
/// the reference CDS.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NucDiffKind {
    /// Substitution: reference base `ref_base` replaced by `alt_base`.
    Sub,
    /// Deletion in the sample (reference base present, sample gap).
    Del,
    /// Insertion in the sample (reference gap, sample base present).
    Ins,
}

/// One nucleotide-level difference, positioned in the ungapped reference CDS.
///
/// For `Ins`, `ref_pos` is the reference position immediately *preceding* the
/// inserted base(s) (or `0` if the insertion is at the very start), and
/// `ref_base` is `b'-'`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NucDiff {
    pub ref_pos: usize,
    pub ref_base: u8,
    pub alt_base: u8,
    pub kind: NucDiffKind,
}

/// A protein-level amino-acid change, numbered against the reference CDS.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AaChange {
    /// 1-based codon number.
    pub codon: usize,
    pub ref_aa: char,
    pub alt_aa: char,
}

impl AaChange {
    /// Short surveillance form, e.g. `S83F`. Synonymous changes never reach
    /// here (they are filtered out during calling).
    pub fn short(&self) -> String {
        format!("{}{}{}", self.ref_aa, self.codon, self.alt_aa)
    }

    /// HGVS protein form, e.g. `p.Ser83Phe`.
    pub fn hgvs_p(&self) -> String {
        format!(
            "p.{}{}{}",
            aa1_to_aa3(self.ref_aa),
            self.codon,
            aa1_to_aa3(self.alt_aa)
        )
    }

    /// True if this change introduces a premature stop codon.
    pub fn is_nonsense(&self) -> bool {
        self.alt_aa == '*'
    }
}

/// Walk a WFA aligned pair and emit nucleotide-level differences of the sample
/// relative to the reference CDS. Both strings must be equal length and use
/// `b'-'` for gaps (WFA's convention). Terminal reference-padding gaps — where
/// the reference side is a gap because the query window extended past the CDS —
/// are naturally represented as `Ins` and can be ignored by callers that only
/// care about substitutions.
pub fn diff_aligned(ref_aln: &[u8], sample_aln: &[u8]) -> Vec<NucDiff> {
    debug_assert_eq!(
        ref_aln.len(),
        sample_aln.len(),
        "aligned strings must be equal length"
    );
    let n = ref_aln.len().min(sample_aln.len());
    let mut diffs = Vec::new();
    let mut ref_pos = 0usize; // ungapped position in the reference CDS
    for i in 0..n {
        let r = ref_aln[i];
        let s = sample_aln[i];
        match (r == b'-', s == b'-') {
            (false, false) => {
                if !r.eq_ignore_ascii_case(&s) {
                    diffs.push(NucDiff {
                        ref_pos,
                        ref_base: r.to_ascii_uppercase(),
                        alt_base: s.to_ascii_uppercase(),
                        kind: NucDiffKind::Sub,
                    });
                }
                ref_pos += 1;
            }
            (false, true) => {
                // reference base, sample gap → deletion in sample
                diffs.push(NucDiff {
                    ref_pos,
                    ref_base: r.to_ascii_uppercase(),
                    alt_base: b'-',
                    kind: NucDiffKind::Del,
                });
                ref_pos += 1;
            }
            (true, false) => {
                // reference gap, sample base → insertion in sample.
                // Anchor to the last consumed reference position.
                diffs.push(NucDiff {
                    ref_pos: ref_pos.saturating_sub(1),
                    ref_base: b'-',
                    alt_base: s.to_ascii_uppercase(),
                    kind: NucDiffKind::Ins,
                });
                // reference position does not advance
            }
            (true, true) => { /* both gap — ignore */ }
        }
    }
    diffs
}

/// Net insertion/deletion balance of a difference set. A non-multiple-of-three
/// balance means a frameshift; zero balance with indels present means an
/// in-frame indel.
pub fn indel_frame_effect(diffs: &[NucDiff]) -> IndelEffect {
    let ins = diffs.iter().filter(|d| d.kind == NucDiffKind::Ins).count() as i64;
    let del = diffs.iter().filter(|d| d.kind == NucDiffKind::Del).count() as i64;
    if ins == 0 && del == 0 {
        IndelEffect::None
    } else if (ins - del).rem_euclid(3) != 0 {
        IndelEffect::Frameshift
    } else {
        IndelEffect::InFrame
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IndelEffect {
    #[default]
    None,
    InFrame,
    Frameshift,
}

/// A contiguous structural indel event (a run of `Del` or `Ins` columns),
/// positioned in the reference CDS. This is Dragon's assembly-/graph-based
/// answer to a read-based SV caller (e.g. Delly): large intragenic deletions —
/// such as a partial `katG` deletion conferring isoniazid resistance — surface
/// directly as long `Del` runs in the marker alignment, no BAM required.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IndelEvent {
    /// 0-based start position in the reference CDS.
    pub start_ref_pos: usize,
    /// Length of the run in bases.
    pub len: usize,
    pub kind: NucDiffKind,
}

impl IndelEvent {
    /// Nucleotide HGVS-style range, e.g. `c.100_150del` / `c.100_101ins`.
    /// `coord_start` is the c. coordinate of reference position 0.
    pub fn hgvs_c(&self, coord_start: i64) -> String {
        let a = coord_start + self.start_ref_pos as i64;
        match self.kind {
            NucDiffKind::Del => {
                let b = a + self.len as i64 - 1;
                if self.len == 1 {
                    format!("c.{}del", a)
                } else {
                    format!("c.{}_{}del", a, b)
                }
            }
            NucDiffKind::Ins => format!("c.{}_{}ins{}", a, a + 1, self.len),
            NucDiffKind::Sub => String::new(),
        }
    }
}

/// Collapse per-base `Del`/`Ins` differences into contiguous runs (events) at
/// least `min_len` bases long. Substitutions are ignored. Consecutive `Del`
/// columns with increasing `ref_pos` form one deletion; consecutive `Ins`
/// columns sharing an anchor `ref_pos` form one insertion.
pub fn indel_events(diffs: &[NucDiff], min_len: usize) -> Vec<IndelEvent> {
    let mut events = Vec::new();
    let mut run: Option<IndelEvent> = None;

    let flush = |run: &mut Option<IndelEvent>, out: &mut Vec<IndelEvent>, min_len: usize| {
        if let Some(ev) = run.take() {
            if ev.len >= min_len {
                out.push(ev);
            }
        }
    };

    for d in diffs {
        match d.kind {
            NucDiffKind::Del => match run.as_mut() {
                Some(ev)
                    if ev.kind == NucDiffKind::Del
                        && d.ref_pos == ev.start_ref_pos + ev.len =>
                {
                    ev.len += 1;
                }
                _ => {
                    flush(&mut run, &mut events, min_len);
                    run = Some(IndelEvent {
                        start_ref_pos: d.ref_pos,
                        len: 1,
                        kind: NucDiffKind::Del,
                    });
                }
            },
            NucDiffKind::Ins => match run.as_mut() {
                Some(ev) if ev.kind == NucDiffKind::Ins && d.ref_pos == ev.start_ref_pos => {
                    ev.len += 1;
                }
                _ => {
                    flush(&mut run, &mut events, min_len);
                    run = Some(IndelEvent {
                        start_ref_pos: d.ref_pos,
                        len: 1,
                        kind: NucDiffKind::Ins,
                    });
                }
            },
            NucDiffKind::Sub => {
                flush(&mut run, &mut events, min_len);
            }
        }
    }
    flush(&mut run, &mut events, min_len);
    events
}

/// A single nucleotide-level change formatted in HGVS `c.` nomenclature, for
/// non-coding markers (promoters: `inhA` c.-15C>T, `pncA`, `eis`) and reported
/// synonymous coding changes. `coord_start` is the c. coordinate of reference
/// position 0 (e.g. a promoter region numbered from -30 sets `coord_start=-30`).
///
/// Note: this uses a plain linear numbering. Strict HGVS has no position 0
/// (it runs …-1, +1…); catalogues that need that convention should choose a
/// `coord_start` that skips 0. This simplification is documented in the design
/// note and is adequate for catalogue-keyed matching.
pub fn hgvs_c_sub(coord_start: i64, sub: &NucDiff) -> String {
    let pos = coord_start + sub.ref_pos as i64;
    format!(
        "c.{}{}>{}",
        pos, sub.ref_base as char, sub.alt_base as char
    )
}

/// Observed sample base at each requested reference position.
///
/// Lineage barcodes cannot be read off a substitution list: a genotype-defining
/// (derived) allele is often the SAME as the reference allele, so a genome
/// carrying it produces no substitution at all. We therefore look the position
/// up directly and report whatever base the sample has there — matching or not.
/// Positions not covered by the alignment are omitted (absence ≠ reference).
pub fn sample_bases_at(
    ref_aln: &[u8],
    sample_aln: &[u8],
    positions: &[usize],
) -> Vec<(usize, u8)> {
    if positions.is_empty() {
        return Vec::new();
    }
    let wanted: std::collections::HashSet<usize> = positions.iter().copied().collect();
    let n = ref_aln.len().min(sample_aln.len());
    let mut out = Vec::new();
    let mut ref_pos = 0usize;
    for i in 0..n {
        let r = ref_aln[i];
        if r == b'-' {
            continue; // insertion in sample: no reference coordinate
        }
        if wanted.contains(&ref_pos) {
            let s = sample_aln[i];
            if s != b'-' {
                out.push((ref_pos, s.to_ascii_uppercase()));
            }
        }
        ref_pos += 1;
    }
    out
}

/// Reference position at which the reading frame is first broken by a net
/// indel imbalance, if any. Downstream of this point the codon numbering (and
/// therefore every amino-acid call) is meaningless, so callers must not report
/// substitutions past it.
///
/// Walks the differences in reference order accumulating `insertions -
/// deletions`; the frame is broken at the first position where that running
/// balance is not a multiple of three.
/// **Must be computed from the aligned strings, not from a `NucDiff` list.**
/// Dragon's WFA runs a GLOBAL alignment of the marker against a *padded*
/// reference window, so the alignment opens and closes with runs of gaps that
/// are extraction padding, not biology. Counting those as indels reports a
/// frameshift at codon 1 and silently suppresses every call in the gene.
/// We therefore only consider indels strictly inside the aligned core (between
/// the first and last column where both sides carry a base).
pub fn frameshift_start_aligned(ref_aln: &[u8], sample_aln: &[u8]) -> Option<usize> {
    let mut balance: i64 = 0;
    for run in indel_runs(ref_aln, sample_aln) {
        if !run.biological {
            continue;
        }
        balance += if run.is_del { -(run.len as i64) } else { run.len as i64 };
        if balance.rem_euclid(3) != 0 {
            return Some(run.start_ref_pos);
        }
    }
    None
}

/// Reference position past which amino-acid *substitution* calls must be
/// dropped because the reading frame is genuinely broken there.
///
/// This is deliberately stricter than [`frameshift_start_aligned`]. That
/// function answers "is there a net non-multiple-of-three indel?" — the right
/// question for the `*_fs` loss-of-function rules, which fire on any real
/// frame-breaking indel regardless of what the downstream looks like. But
/// suppressing *reference-anchored substitution* calls is a different question:
/// because codons are numbered by the REFERENCE (query) position, a lone 1 bp
/// insertion in the sample — the kind WFA introduces to represent a locally
/// divergent stretch more cheaply than substitutions — does NOT invalidate the
/// downstream reference codon numbering; the sample still aligns to the
/// in-frame reference at high identity, and calls like D614G past it are real.
/// Only a genuine frame break, which garbles the downstream nucleotides against
/// the reference (~3-in-4 mismatch), should suppress those calls.
///
/// Regression: real Gamma/Delta SARS-CoV-2 genomes lost every Spike call past
/// codon ~137 because a cosmetic 1I was treated as a frameshift (Gamma recovery
/// 53%). See docs/design/BUG-path-reconstruction-similar-genomes.md.
pub fn out_of_frame_start_aligned(ref_aln: &[u8], sample_aln: &[u8]) -> Option<usize> {
    let mut balance: i64 = 0;
    for run in indel_runs(ref_aln, sample_aln) {
        if !run.biological {
            continue;
        }
        balance += if run.is_del { -(run.len as i64) } else { run.len as i64 };
        if balance.rem_euclid(3) != 0 && downstream_is_garbled(ref_aln, sample_aln, run.start_ref_pos) {
            return Some(run.start_ref_pos);
        }
    }
    None
}

/// Fraction of aligned (both-base) columns that mismatch, over a short window
/// beginning at reference position `from_ref_pos`. A genuine frameshift shifts
/// the reading frame so the sample nucleotides disagree with the reference at
/// ~75% of positions; a cosmetic alignment indel leaves this near zero.
fn downstream_mismatch_fraction(ref_aln: &[u8], sample_aln: &[u8], from_ref_pos: usize) -> f64 {
    // Look only just past the break so a later compensating indel or a clean
    // tail cannot dilute a genuine garble signal.
    const WINDOW_COLS: usize = 90; // ~30 codons
    let n = ref_aln.len().min(sample_aln.len());
    let mut ref_pos = 0usize;
    let mut both = 0usize;
    let mut mism = 0usize;
    for i in 0..n {
        let r = ref_aln[i];
        let s = sample_aln[i];
        let is_both = r != b'-' && s != b'-';
        if ref_pos >= from_ref_pos && is_both {
            both += 1;
            if r != s {
                mism += 1;
            }
            if both >= WINDOW_COLS {
                break;
            }
        }
        if r != b'-' {
            ref_pos += 1;
        }
    }
    if both == 0 {
        // Nothing aligned downstream (indel at the very end): treat as garbled
        // so a true terminal frameshift is not silently accepted.
        return 1.0;
    }
    mism as f64 / both as f64
}

/// Whether the alignment downstream of `from_ref_pos` looks frame-broken
/// (dense mismatches) rather than cosmetically shifted by a spurious indel.
fn downstream_is_garbled(ref_aln: &[u8], sample_aln: &[u8], from_ref_pos: usize) -> bool {
    downstream_mismatch_fraction(ref_aln, sample_aln, from_ref_pos) >= FRAMESHIFT_GARBLE_MIN_MISMATCH
}

/// Minimum downstream mismatch fraction for a net frame imbalance to count as a
/// true frameshift. A real frameshift garbles ~75% of downstream nucleotides;
/// a cosmetic WFA 1 bp indel leaves ~0%. 0.30 sits safely between the two.
pub const FRAMESHIFT_GARBLE_MIN_MISMATCH: f64 = 0.30;

/// One contiguous gap run in an alignment.
#[derive(Debug, Clone, Copy)]
pub struct IndelRun {
    pub start_ref_pos: usize,
    pub len: usize,
    pub is_del: bool,
    /// True when this run looks like biology rather than extraction padding.
    pub biological: bool,
}

/// Split an aligned pair into gap runs, flagging which ones are plausibly
/// biological.
///
/// Dragon aligns each marker GLOBALLY against a *padded* extraction window, so
/// every alignment carries gap runs that are simply the padding. That padding
/// is not always flush with the alignment edge — WFA may place it a few bases
/// in (e.g. `3=20D55=…`). Treating those as real indels is catastrophic: it
/// reported a frameshift in every gene (suppressing all calls) and later fired
/// every `*_indel` loss-of-function rule on every genome (specificity 0).
///
/// A run is therefore treated as biological only when it is SHORT
/// (< [`MAX_FRAMESHIFT_RUN`]) and has reference sequence before it. Longer runs
/// are padding or structural events, and structural events are reported
/// separately via [`indel_events`].
pub fn indel_runs(ref_aln: &[u8], sample_aln: &[u8]) -> Vec<IndelRun> {
    let n = ref_aln.len().min(sample_aln.len());
    let both = |i: usize| ref_aln[i] != b'-' && sample_aln[i] != b'-';
    let (Some(_first), Some(last)) = (
        (0..n).find(|&i| both(i)),
        (0..n).rev().find(|&i| both(i)),
    ) else {
        return Vec::new();
    };

    let mut out = Vec::new();
    let mut ref_pos = 0usize;
    let mut i = 0usize;
    while i < n {
        let r = ref_aln[i];
        let s = sample_aln[i];
        if r != b'-' && s != b'-' {
            ref_pos += 1;
            i += 1;
            continue;
        }
        let is_del = r != b'-' && s == b'-';
        let start_ref_pos = ref_pos;
        let mut len = 0usize;
        while i < n
            && ((is_del && ref_aln[i] != b'-' && sample_aln[i] == b'-')
                || (!is_del && ref_aln[i] == b'-' && sample_aln[i] != b'-'))
        {
            len += 1;
            if is_del {
                ref_pos += 1;
            }
            i += 1;
        }
        let biological = start_ref_pos > 0 && i <= last + 1 && len < MAX_FRAMESHIFT_RUN;
        out.push(IndelRun { start_ref_pos, len, is_del, biological });
    }
    out
}

/// Whether the alignment carries any plausibly-biological small indel — the
/// signal behind the WHO catalogue's `gene@*_indel` loss-of-function rules.
pub fn has_biological_indel(ref_aln: &[u8], sample_aln: &[u8]) -> bool {
    indel_runs(ref_aln, sample_aln).iter().any(|r| r.biological)
}

/// Frame effect of an alignment, computed from the aligned strings.
///
/// Prefer this over [`indel_frame_effect`], which works from a raw `NucDiff`
/// list and therefore counts the global alignment's extraction padding as
/// indels — it reports a frameshift for nearly every genome, which fired every
/// `*_fs` loss-of-function rule in the catalogue (isoniazid specificity 0).
pub fn indel_effect_aligned(ref_aln: &[u8], sample_aln: &[u8]) -> IndelEffect {
    let runs = indel_runs(ref_aln, sample_aln);
    let bio: Vec<&IndelRun> = runs.iter().filter(|r| r.biological).collect();
    if bio.is_empty() {
        return IndelEffect::None;
    }
    if frameshift_start_aligned(ref_aln, sample_aln).is_some() {
        IndelEffect::Frameshift
    } else {
        IndelEffect::InFrame
    }
}

/// Gap runs at least this long are treated as extraction padding or structural
/// events rather than classic frameshifts (see `frameshift_start_aligned`).
pub const MAX_FRAMESHIFT_RUN: usize = 12;

/// Translate substitutions into amino-acid changes, numbered against the
/// reference CDS. Synonymous substitutions are dropped. `ref_cds` is the
/// ungapped reference coding sequence beginning at the first base of codon 1
/// (i.e. the marker's `frame` offset has already been applied by the caller).
///
/// Multiple substitutions falling in the same codon are combined so a double
/// hit resolves to a single amino-acid change (the correct behaviour for, e.g.,
/// two SNVs in one codon).
pub fn codon_changes(ref_cds: &[u8], subs: &[NucDiff]) -> Vec<AaChange> {
    codon_changes_with(ref_cds, subs, TransTable::default())
}

/// As [`codon_changes`], reading codons with an explicit translation table.
/// Mollicutes (*Mycoplasma*, *Ureaplasma*) need [`TransTable::Mollicute`],
/// where `TGA` is tryptophan rather than a stop.
pub fn codon_changes_with(
    ref_cds: &[u8],
    subs: &[NucDiff],
    table: TransTable,
) -> Vec<AaChange> {
    use std::collections::BTreeMap;
    // Group substitutions by codon index (0-based).
    let mut by_codon: BTreeMap<usize, Vec<&NucDiff>> = BTreeMap::new();
    for d in subs.iter().filter(|d| d.kind == NucDiffKind::Sub) {
        if d.ref_pos >= ref_cds.len() {
            continue; // substitution past the CDS (padding region)
        }
        by_codon.entry(d.ref_pos / 3).or_default().push(d);
    }

    let mut changes = Vec::new();
    for (codon_idx, hits) in by_codon {
        let start = codon_idx * 3;
        if start + 3 > ref_cds.len() {
            continue; // incomplete trailing codon
        }
        let ref_codon = &ref_cds[start..start + 3];
        let mut alt_codon = [ref_codon[0], ref_codon[1], ref_codon[2]];
        for d in hits {
            let offset = d.ref_pos - start;
            alt_codon[offset] = d.alt_base;
        }
        let ref_aa = translate_codon_with(ref_codon, table);
        let alt_aa = translate_codon_with(&alt_codon, table);
        if ref_aa != alt_aa {
            changes.push(AaChange {
                codon: codon_idx + 1,
                ref_aa,
                alt_aa,
            });
        }
    }
    changes
}

#[cfg(test)]
mod tests {
    use super::*;

    fn subs(pairs: &[(usize, u8, u8)]) -> Vec<NucDiff> {
        pairs
            .iter()
            .map(|&(p, r, a)| NucDiff {
                ref_pos: p,
                ref_base: r,
                alt_base: a,
                kind: NucDiffKind::Sub,
            })
            .collect()
    }

    #[test]
    fn diff_finds_single_substitution() {
        //             0123456789...
        // codon1 ATG (M), codon2 AAA (K), codon3 TCT (S), codon4 GGG (G)
        let refa = b"ATGAAATCTGGG";
        let sam = b"ATGAAATTTGGG"; // C->T at pos 7
        let d = diff_aligned(refa, sam);
        assert_eq!(d.len(), 1);
        assert_eq!(d[0].ref_pos, 7);
        assert_eq!(d[0].ref_base, b'C');
        assert_eq!(d[0].alt_base, b'T');
        assert_eq!(d[0].kind, NucDiffKind::Sub);
    }

    #[test]
    fn codon_change_produces_s3f() {
        // The QRDR-style case: Ser -> Phe (TCT -> TTT) in codon 3.
        let ref_cds = b"ATGAAATCTGGG";
        let d = subs(&[(7, b'C', b'T')]);
        let changes = codon_changes(ref_cds, &d);
        assert_eq!(changes.len(), 1);
        assert_eq!(changes[0].codon, 3);
        assert_eq!(changes[0].ref_aa, 'S');
        assert_eq!(changes[0].alt_aa, 'F');
        assert_eq!(changes[0].short(), "S3F");
        assert_eq!(changes[0].hgvs_p(), "p.Ser3Phe");
    }

    #[test]
    fn synonymous_substitution_is_dropped() {
        // TCT (Ser) -> TCC (Ser): synonymous, third-base wobble at pos 8.
        let ref_cds = b"ATGAAATCTGGG";
        let d = subs(&[(8, b'T', b'C')]);
        assert!(codon_changes(ref_cds, &d).is_empty());
    }

    #[test]
    fn two_snvs_in_one_codon_combine() {
        // codon3 TCT (Ser); mutate pos6 T->G and pos7 C->A => GAT (Asp).
        let ref_cds = b"ATGAAATCTGGG";
        let d = subs(&[(6, b'T', b'G'), (7, b'C', b'A')]);
        let changes = codon_changes(ref_cds, &d);
        assert_eq!(changes.len(), 1);
        assert_eq!(changes[0].codon, 3);
        assert_eq!(changes[0].ref_aa, 'S');
        assert_eq!(changes[0].alt_aa, 'D'); // GAT
    }

    #[test]
    fn nonsense_is_flagged() {
        // codon3 TCT (Ser) -> TAA (stop): pos7 C->A, pos8 T->A.
        let ref_cds = b"ATGAAATCTGGG";
        let d = subs(&[(7, b'C', b'A'), (8, b'T', b'A')]);
        let changes = codon_changes(ref_cds, &d);
        assert_eq!(changes.len(), 1);
        assert!(changes[0].is_nonsense());
        assert_eq!(changes[0].short(), "S3*");
    }

    #[test]
    fn detects_deletion_and_insertion_frame() {
        // sample deletes one base (pos 4) => frameshift
        let refa = b"ATGAAATCTGGG";
        let sam = b"ATGA-ATCTGGG";
        let d = diff_aligned(refa, sam);
        assert!(d.iter().any(|x| x.kind == NucDiffKind::Del));
        assert_eq!(indel_frame_effect(&d), IndelEffect::Frameshift);

        // in-frame 3bp deletion
        let refa2 = b"ATGAAATCTGGG";
        let sam2 = b"ATGAAA---GGG";
        let d2 = diff_aligned(refa2, sam2);
        assert_eq!(
            d2.iter().filter(|x| x.kind == NucDiffKind::Del).count(),
            3
        );
        assert_eq!(indel_frame_effect(&d2), IndelEffect::InFrame);
    }

    #[test]
    fn substitution_past_cds_is_ignored() {
        // A substitution at a ref_pos beyond the CDS (padding) must not panic
        // or produce a bogus codon.
        let ref_cds = b"ATGAAATCT";
        let d = subs(&[(100, b'A', b'G')]);
        assert!(codon_changes(ref_cds, &d).is_empty());
    }

    #[test]
    fn large_intragenic_deletion_becomes_one_event() {
        // A 30 bp reference against a sample missing bases 5..35 → one Del run.
        let mut refa = vec![b'A'; 40];
        let mut sam = vec![b'A'; 40];
        for (i, b) in b"ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC".iter().enumerate() {
            refa[i] = *b;
            sam[i] = *b;
        }
        for i in 5..35 {
            sam[i] = b'-';
        }
        let diffs = diff_aligned(&refa, &sam);
        let events = indel_events(&diffs, 10);
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].kind, NucDiffKind::Del);
        assert_eq!(events[0].start_ref_pos, 5);
        assert_eq!(events[0].len, 30);
        assert_eq!(events[0].hgvs_c(1), "c.6_35del");
    }

    #[test]
    fn short_indels_filtered_by_min_len() {
        let refa = b"ATGAAATCTGGG";
        let sam = b"ATGA-ATCTGGG"; // 1 bp deletion
        let diffs = diff_aligned(refa, sam);
        assert!(indel_events(&diffs, 3).is_empty()); // below threshold
        assert_eq!(indel_events(&diffs, 1).len(), 1); // above threshold
    }

    /// 20-codon reference; sample equals it but for ONE inserted base after
    /// codon 4 (a cosmetic WFA 1I) plus a real substitution in codon 15. The
    /// downstream stays in-frame vs the reference.
    fn aln_with_cosmetic_insertion() -> (Vec<u8>, Vec<u8>) {
        let cds: &[u8] = b"ATGAAATCTGGGCCCTTTAAAGGGCCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTTAA";
        let (mut ra, mut sa) = (Vec::new(), Vec::new());
        for (i, &b) in cds.iter().enumerate() {
            if i == 12 {
                ra.push(b'-'); // sample carries an inserted base here
                sa.push(b'A');
            }
            ra.push(b);
            // a genuine downstream substitution at ref index 44 (codon 15)
            sa.push(if i == 44 {
                if b == b'T' { b'A' } else { b'T' }
            } else {
                b
            });
        }
        (ra, sa)
    }

    /// Same reference, but a 1 bp deletion after codon 3 with a genuinely
    /// frame-shifted (dense-mismatch) downstream — a real frameshift.
    fn aln_with_real_frameshift() -> (Vec<u8>, Vec<u8>) {
        let cds: &[u8] = b"ATGAAATCTGGGCCCTTTAAAGGGCCCGGGTTTAAACCCGGGTTTAAACCCGGGTTTTAA";
        let (mut ra, mut sa) = (Vec::new(), Vec::new());
        for (i, &b) in cds.iter().enumerate() {
            ra.push(b);
            if i == 9 {
                sa.push(b'-'); // deletion in sample
            } else if i > 9 {
                sa.push(match b {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                });
            } else {
                sa.push(b);
            }
        }
        (ra, sa)
    }

    #[test]
    fn cosmetic_insertion_does_not_suppress_downstream_calls() {
        // A lone 1 bp insertion whose downstream still matches the in-frame
        // reference must NOT force downstream substitution calls to be dropped
        // (the real SARS-CoV-2 Gamma/Delta recovery regression). The LoF-facing
        // `frameshift_start_aligned` may still flag the net imbalance; it is the
        // *suppression* test `out_of_frame_start_aligned` that must stay quiet.
        let (ra, sa) = aln_with_cosmetic_insertion();
        assert_eq!(ra.len(), sa.len());
        assert_eq!(
            out_of_frame_start_aligned(&ra, &sa),
            None,
            "cosmetic 1I with in-frame downstream must not suppress calls"
        );
    }

    #[test]
    fn real_frameshift_with_garbled_downstream_suppresses_and_is_flagged() {
        // A genuine frame break (dense downstream mismatches) must both suppress
        // downstream calls AND be flagged for the `*_fs` loss-of-function rules.
        let (ra, sa) = aln_with_real_frameshift();
        assert_eq!(ra.len(), sa.len());
        assert_eq!(
            out_of_frame_start_aligned(&ra, &sa),
            Some(9),
            "a real frameshift with garbled downstream must suppress"
        );
        assert_eq!(frameshift_start_aligned(&ra, &sa), Some(9));
        assert_eq!(indel_effect_aligned(&ra, &sa), IndelEffect::Frameshift);
    }

    #[test]
    fn noncoding_hgvs_c_handles_promoter_numbering() {
        // Promoter region numbered from -30: a C>T at ref_pos 15 → c.-15C>T.
        let d = NucDiff {
            ref_pos: 15,
            ref_base: b'C',
            alt_base: b'T',
            kind: NucDiffKind::Sub,
        };
        assert_eq!(hgvs_c_sub(-30, &d), "c.-15C>T");
        // Coding-region numbering from 1.
        assert_eq!(hgvs_c_sub(1, &d), "c.16C>T");
    }
}
