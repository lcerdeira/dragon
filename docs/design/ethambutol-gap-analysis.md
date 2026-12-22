# Why Dragon's ethambutol sensitivity trails TB-Profiler

> **Update, 6 Dec 2026.** This analysis was run on the PRE-fix typing output.
> Re-running the full CRyPTIC set with the released code — after the
> frameshift-suppression correction — moved ethambutol from **80.6% to 86.1%
> sensitivity** and very major errors from **19.4% to 13.9%**, narrowing the
> gap with TB-Profiler from 23.6 to 9.7 points. The breakdown below (how much
> of the gap is grading versus detection) has not been recomputed against the
> new output, so treat the proportions as indicative rather than current. The
> conclusion that most of the gap is catalogue grading rather than detection
> failure is, if anything, strengthened: the fix recovered calls Dragon was
> already making and wrongly discarding.


TB-Profiler reported 95.8% ethambutol sensitivity against Dragon's 72.2% on the
same 973 assemblies, and the full CRyPTIC run puts Dragon at **80.6% sensitivity
/ 95.5% specificity** with a **19.4% very-major-error rate** (n=5,710). That is
the one drug where a competitor clearly wins, so it needs an explanation rather
than a caveat.

## Method

For every isolate that is phenotypically ethambutol-resistant but which Dragon
called susceptible, tabulate what the genome actually carries in the
ethambutol-relevant genes (*embB*, *embA*, *embC*, *embR*, *ubiA*, *aftB*) and
how each change was graded. This separates two causes with opposite
implications: Dragon not *seeing* a variant (our defect) versus Dragon seeing it
and the WHO catalogue not grading it as resistance-conferring (a catalogue
difference, where reporting the WHO grade is arguably the more faithful
behaviour). Script: `scripts/emb_gap.py`.

## Result

Of 1,285 ethambutol-resistant isolates with a typing result, 1,036 were called
resistant and **249 were missed**. Those 249 break down as:

| | n | % of misses | what it means |
|---|---|---|---|
| *embB* indel detected, graded *uncertain* | 89 | 35.7% | loss-of-function signal present; WHO does not grade it resistant |
| Other *embB* change graded *uncertain* / *uncatalogued* / *not associated* | 71 | 28.5% | variant seen and reported, grade does not confer resistance |
| **No *emb*/*ubiA* change detected at all** | **89** | **35.7%** | **genuine detection gap** |

So **64.3% of the gap is grading, not detection.** Dragon sees a variant in
those isolates and reports it — including, for 89 of them, an *embB* indel,
which is a loss-of-function mechanism. The WHO catalogue grades *embB* indels
`uncertain`, and Dragon honours that. TB-Profiler uses its own catalogue
(tbdb), which grades some of these as resistant; the difference in reported
sensitivity is largely a difference in those two catalogues, not in what the
two tools can detect.

That reframes the comparison. Dragon's lower ethambutol sensitivity is the
direct, measurable cost of reporting WHO grades faithfully. A tool is free to
grade *embB* loss-of-function as resistance and gain ~36% sensitivity on this
drug; it then departs from the published catalogue, and the gain is not
evidence that it detected more.

The remaining **35.7% (89 isolates) is a real detection gap** and should be
stated as such. Ethambutol resistance is polygenic — *embA* promoter,
*embC*–*embA* intergenic, *embR*, *ubiA* — and isolates carrying nothing in the
genes we query are genuinely beyond the current marker set.

## Two concrete follow-ups

1. **Widen the marker set.** The 89 undetected isolates are the actionable
   half. Adding the *embA* promoter / *embC-embA* intergenic region and *ubiA*
   as markers is a catalogue change, not a code change, and is directly
   testable against this same truth set.

2. **A narrow reporting artefact to fix.** Among the missed isolates, 72 show
   spurious amino-acid calls in the first few codons (`embB_M1T`, `T2R`, `Q3R`,
   `C4S`, `A5G`), and every one co-occurs with an *embB* indel — none occurs
   alone. They are consequences of an indel at the marker's 5′ end, not
   independent start-codon mutations: `indel_runs` classifies a gap run at
   reference position 0 as extraction padding (correctly, to avoid the padding
   trap that once suppressed every call), so it does not trigger downstream
   suppression, and the first codons are then translated across the shift.

   These calls are graded `Uncatalogued`, so they create no false resistance —
   the cost is report noise, not a wrong answer.

   **A fix was attempted and reverted.** The idea was to find where the
   alignment settles after a leading gap and discard calls before that point.
   It cannot be done safely from the aligned strings alone: extraction padding
   and a leading biological indel are *structurally identical* — both are a
   reference-side gap at column 0 — so the only available signal is run length.
   That is not a sound discriminator. A window clipped at a contig edge can pad
   by fewer than `MAX_FRAMESHIFT_RUN` bases, and the existing regression test
   `padded_global_alignment_still_calls_substitutions` (5 bp of padding)
   immediately showed the consequence: the attempted rule suppressed a real
   `S3F` call. That test exists precisely because this logic has regressed
   before, and it caught the fourth attempt.

   The trade is therefore bad as stated: the artefact costs report noise, the
   fix can cost a true call. Doing it properly means passing the window's
   actual pad size down from the aligner into the typing layer so padding is
   *known* rather than inferred — a deliberate design change, not a patch.

## What this does NOT say

It does not say Dragon is better at ethambutol. It says the headline sensitivity
difference is mostly explained by catalogue grading, that ~36% of it is a real
marker-coverage gap on a polygenic resistance, and that both halves are now
quantified instead of asserted.
