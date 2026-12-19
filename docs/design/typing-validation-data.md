# Validation data for `dragon type`

Truth sets and the run recipe for benchmarking Dragon's resistance/lineage
typing against TB-Profiler / Mykrobe. Storage and compute are HPC-side; the
harness is `scripts/typing_benchmark.py`, driven by
`hpc/run_typing_benchmark.sh`.

## Metrics reported

Per drug: TP/FP/TN/FN, sensitivity, specificity, PPV, NPV, concordance, plus
the two that matter clinically:

- **VME** (Very Major Error) — predicted susceptible but truly resistant. The
  unsafe miss; this is the number reviewers scrutinise.
- **ME** (Major Error) — predicted resistant but truly susceptible.

Plus **lineage concordance** (exact and hierarchical-prefix, so calling `4.3.1`
against a truth of `4.3.1.1` scores as consistent rather than wrong), and
**novel-variant recall**: among VME cases, how many still had Dragon surface an
*uncatalogued* variant in a drug-linked gene. That last metric is the
head-to-head differentiator — a fixed-panel k-mer tool (Mykrobe) cannot report a
variant it wasn't compiled with, so those cases are invisible to it by
construction.

## M. tuberculosis

**CRyPTIC** is the primary truth set: genomes paired with quantitative DST.

- Data compendium: 12,289 isolates, 23 countries, MIC phenotypes for 13 drugs
  ([PLOS Biology 3001721](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3001721)).
  Later releases reach ~41k isolates.
- Download: `ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/` — two top
  level dirs, `reuse/` (start here) and `reproducibility/`. Project page:
  [crypticproject.info/datasets](https://crypticproject.info/datasets/).
- Drugs: rifampicin, isoniazid, ethambutol; amikacin, kanamycin, rifabutin,
  levofloxacin, moxifloxacin, ethionamide; bedaquiline, clofazimine,
  delamanid, linezolid.
- Binary phenotype columns are the join target for `--drug-map`. **Confirm the
  exact column names in the release you download** before running — they differ
  between releases.

Supporting sources:
- **WHO catalogue, 2nd ed.** (WHO/UCN/TB/2023.5) — the mutation-grading
  reference already encoded in `catalogues/mycobacterium_tuberculosis.toml`.
  >30,000 variants, 13 drugs, 5-tier confidence grading.
- **MAGMA** ([PLOS Comp Biol 1011648](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1011648),
  Nextflow, H37Rv-mapped, WHO-catalogue-based classification) — a useful
  comparator pipeline and a source of curated RIF-resistant sample sets.
- GWAS compendium of 10,228 genomes across 13 antimicrobials
  ([PMC9363015](https://pmc.ncbi.nlm.nih.gov/articles/PMC9363015/)) for
  additional resistance-mechanism ground truth.

## Salmonella Typhi

**TyphiNET** is the primary source: curated, non-targeted-sampling genomes with
GenoTyphi genotype + AMR determinants.

- Dashboard: [typhi.net](https://www.typhi.net) — ~11,836 genomes from 101
  countries (as of Feb 2024); **CSV export of the database** is available from
  the dashboard.
- Code/data: [github.com/typhoidgenomics/TyphiNET](https://github.com/typhoidgenomics/TyphiNET).
- Paper: [Genome Medicine 10.1186/s13073-025-01470-4](https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-025-01470-4).
- Analysed via Pathogenwatch + GenoTyphi; curated by the Global Typhoid
  Genomics Consortium.

Caveat: TyphiNET's AMR is *genomically predicted*, not phenotypic DST. It is
therefore ideal for **call concordance** (do we reproduce GenoTyphi lineage and
the QRDR determinants?) but for true sensitivity/specificity against phenotype
you need a set with DST — e.g. the isolate collection used in the Mykrobe-Typhi
work. Report the two separately; do not present concordance-vs-prediction as
phenotypic accuracy.

## Joining genomes to the truth table

Dragon names each genome from the **FASTA filename stem**, not the record
header. Name assemblies by their accession (`ERR1234567.fa`) so `--id-col`
joins cleanly. This is the single most common cause of an empty benchmark.

## Running it

```bash
# on the HPC
export GENOMES=$HOME/dragon_work/cryptic/genomes
export TRUTH=$HOME/dragon_work/cryptic/truth.csv
export CATALOGUE=$HOME/dragon/catalogues/mycobacterium_tuberculosis.toml
export ID_COL=UNIQUEID
export DRUG_MAP='rifampicin=RIF_BINARY_PHENOTYPE,isoniazid=INH_BINARY_PHENOTYPE'
export LABEL=cryptic_rif
sbatch hpc/run_typing_benchmark.sh
```

Validate the metrics logic any time with:

```bash
python3 scripts/typing_benchmark.py --selftest
```

## Open curation items blocking a full run

These are tracked in the catalogues themselves and must be closed before the
benchmark is publication-grade:

1. **inhA promoter** window + numbering (c.-15/-8) — a naive −30..−1 slice from
   the inhA ATG did not reproduce the canonical C at −15, so the convention
   needs expert confirmation. Until then INH resistance via the promoter route
   is under-called and will inflate INH VME.
2. **Lineage barcodes** — GenoTyphi (Wong 2016; Dyson & Holt 2021) and Coll 2014
   for TB are defined by whole-genome coordinates and must be anchored to short
   marker segments before lineage concordance can be scored.
3. **RD9** segment for MTBC speciation.
4. **Per-rule PMIDs** — currently the WHO document id for TB and a
   placeholder for Typhi.
