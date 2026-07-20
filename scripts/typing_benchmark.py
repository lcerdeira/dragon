#!/usr/bin/env python3
"""Concordance benchmark for `dragon type` vs a phenotype/genotype truth set.

Turns Dragon's per-genome typing TSV into the metrics reviewers expect for an
AMR-prediction tool, against a truth table (CRyPTIC-style MIC/binary phenotype,
or TyphiNET-style genotype+AMR CSV):

  * per drug: TP/FP/TN/FN, sensitivity, specificity, PPV, NPV, concordance,
    Very-Major-Error rate (VME = predicted-S but truly-R; the dangerous miss)
    and Major-Error rate (ME = predicted-R but truly-S);
  * lineage/genotype concordance (exact + hierarchical-prefix);
  * novel-variant recall: among the VME cases (phenotypically resistant, no
    catalogued call), how many carry an *uncatalogued* variant in a gene linked
    to that drug — Dragon's differentiator vs fixed-panel k-mer tools, which
    cannot surface these at all.

Design: truth-table columns are configurable, so the same harness runs on
CRyPTIC (`ftp.ebi.ac.uk/pub/databases/cryptic/`) and TyphiNET
(`github.com/typhoidgenomics/TyphiNET`, CSV export) without code changes.

Run `python3 typing_benchmark.py --selftest` to validate the metrics logic.
"""
import argparse
import csv
import json
import sys
from collections import defaultdict

# Gene → drug associations, used only for the novel-variant-recall metric
# (which gene's uncatalogued variants count as a candidate mechanism for a
# phenotypic resistance). Extend per organism/catalogue.
# Known NON-resistance-conferring phylogenetic polymorphisms. These are real
# differences from the reference and Dragon calls them correctly, but they are
# lineage markers, not resistance mechanisms — counting them as "candidate novel
# mechanisms" would badly inflate the novel-variant metric. katG R463L splits
# the Sreevatsan principal genetic groups; gyrA E21Q/S95T/G668D are present in
# almost every clinical strain (H37Rv carries the minority allele).
PHYLO_SNPS = {
    "katG_R463L",
    "gyrA_E21Q", "gyrA_S95T", "gyrA_G668D",
}

GENE_DRUG = {
    # M. tuberculosis
    "rpoB": ["rifampicin"],
    "katG": ["isoniazid"],
    "inhA": ["isoniazid", "ethionamide"],
    "inhA_promoter": ["isoniazid", "ethionamide"],
    "embB": ["ethambutol"],
    "pncA": ["pyrazinamide"],
    "gyrA": ["levofloxacin", "moxifloxacin", "ciprofloxacin", "nalidixic acid"],
    "gyrB": ["levofloxacin", "moxifloxacin", "ciprofloxacin"],
    # enterobacteria (Typhi/Shigella/E. coli QRDR)
    "parC": ["ciprofloxacin", "nalidixic acid"],
}


def normalise_genome(name):
    """Strip assembly file extensions so Dragon's genome name (derived from the
    FASTA *filename*) joins to a truth table keyed by bare accession.
    `SAMEA7544060.fa.gz` / `SAMEA7544060.fa` → `SAMEA7544060`.
    """
    n = name.strip()
    for ext in (".gz", ".xz", ".bz2"):
        if n.endswith(ext):
            n = n[: -len(ext)]
    for ext in (".fasta", ".fna", ".fa", ".contigs"):
        if n.endswith(ext):
            n = n[: -len(ext)]
    return n


def parse_dragon_tsv(path):
    """Parse a `dragon type` per-genome TSV → {genome: record}.

    record = {resistant_drugs:set, calls:[(marker,change,grade)], lineage, markers:set}
    """
    out = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            g = normalise_genome(row["genome"])
            drugs = set()
            if row.get("resistant_drugs", "-") not in ("-", ""):
                drugs = {d.strip() for d in row["resistant_drugs"].split(";") if d.strip()}
            calls = []
            if row.get("resistance_calls", "-") not in ("-", ""):
                for c in row["resistance_calls"].split(";"):
                    # format "CHANGE(grade)" — marker is recoverable only if the
                    # TSV includes it; we keep the change + grade text.
                    calls.append(c.strip())
            markers = set()
            if row.get("markers_typed", "-") not in ("-", ""):
                markers = {m.strip() for m in row["markers_typed"].split(";")}
            out[g] = {
                "drugs": drugs,
                "calls": calls,
                "lineage": row.get("lineage", "-"),
                "markers": markers,
            }
    return out


def parse_truth(path, id_col, drug_cols, resistant_values, lineage_col=None):
    """Parse a truth CSV/TSV. drug_cols maps drug_name -> column name.

    Values in resistant_values (case-insensitive) mean 'R'; a blank/NA/absent
    cell means 'unknown' and is excluded from that drug's stats.
    """
    delim = "\t" if path.endswith((".tsv", ".txt")) else ","
    rv = {v.lower() for v in resistant_values}
    truth = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter=delim)
        for row in r:
            g = normalise_genome(row[id_col])
            pheno = {}
            for drug, col in drug_cols.items():
                val = (row.get(col) or "").strip()
                if val == "" or val.upper() in ("NA", "U", "UNKNOWN", "-"):
                    continue  # unknown → excluded
                pheno[drug] = "R" if val.lower() in rv else "S"
            entry = {"pheno": pheno}
            if lineage_col:
                entry["lineage"] = (row.get(lineage_col) or "-").strip()
            truth[g] = entry
    return truth


def confusion(pred_r, truth_r):
    if truth_r and pred_r:
        return "TP"
    if truth_r and not pred_r:
        return "FN"  # Very Major Error
    if not truth_r and pred_r:
        return "FP"  # Major Error
    return "TN"


def rate(num, den):
    return (num / den) if den else float("nan")


def benchmark(dragon, truth):
    drugs = sorted({d for t in truth.values() for d in t["pheno"]})
    per_drug = {}
    novel = defaultdict(int)  # drug -> count of VME with an uncatalogued call in a linked gene
    shared = [g for g in truth if g in dragon]

    for drug in drugs:
        c = {"TP": 0, "FP": 0, "TN": 0, "FN": 0}
        for g in shared:
            ph = truth[g]["pheno"].get(drug)
            if ph is None:
                continue
            pred_r = drug in dragon[g]["drugs"]
            cell = confusion(pred_r, ph == "R")
            c[cell] += 1
            # novel-variant recall: VME + an uncatalogued call in a linked gene
            if cell == "FN":
                linked = {gene for gene, ds in GENE_DRUG.items() if drug in ds}
                # An uncatalogued call counts as a candidate mechanism only if
                # it is in a drug-linked gene AND is not a known phylogenetic
                # polymorphism (see PHYLO_SNPS).
                for cc in dragon[g]["calls"]:
                    name, _, grade = cc.partition("(")
                    name = name.strip()
                    if "Uncatalogued" not in grade or name in PHYLO_SNPS:
                        continue
                    gene = name.rsplit("_", 1)[0] if "_" in name else ""
                    if gene in linked:
                        novel[drug] += 1
                        break
        tp, fp, tn, fn = c["TP"], c["FP"], c["TN"], c["FN"]
        per_drug[drug] = {
            **c,
            "n": tp + fp + tn + fn,
            "sensitivity": rate(tp, tp + fn),
            "specificity": rate(tn, tn + fp),
            "ppv": rate(tp, tp + fp),
            "npv": rate(tn, tn + fn),
            "vme": rate(fn, tp + fn),  # predicted S, truly R
            "me": rate(fp, fp + tn),  # predicted R, truly S
            "concordance": rate(tp + tn, tp + fp + tn + fn),
            "novel_candidates": novel.get(drug, 0),
        }

    # lineage concordance
    lineage = None
    if shared and "lineage" in next(iter(truth.values()), {}):
        exact = prefix = total = 0
        for g in shared:
            tl = truth[g].get("lineage", "-")
            dl = dragon[g].get("lineage", "-")
            if tl in ("-", "") :
                continue
            total += 1
            if tl == dl:
                exact += 1
            if dl != "-" and (tl.startswith(dl) or dl.startswith(tl)):
                prefix += 1
        lineage = {
            "n": total,
            "exact": rate(exact, total),
            "prefix_consistent": rate(prefix, total),
        }

    return {
        "n_truth": len(truth),
        "n_dragon": len(dragon),
        "n_shared": len(shared),
        "per_drug": per_drug,
        "lineage": lineage,
    }


def write_report(report, fh):
    fh.write(f"# dragon type — concordance benchmark\n\n")
    fh.write(
        f"- truth genomes: {report['n_truth']}\n"
        f"- dragon-typed genomes: {report['n_dragon']}\n"
        f"- shared (evaluated): {report['n_shared']}\n\n"
    )
    fh.write("## Per-drug resistance prediction\n\n")
    fh.write(
        "| drug | n | sens | spec | PPV | NPV | VME | ME | concord | novel? |\n"
        "|------|---|------|------|-----|-----|-----|----|---------|--------|\n"
    )
    def pct(x):
        return "-" if x != x else f"{100*x:.1f}"
    for drug, m in sorted(report["per_drug"].items()):
        fh.write(
            f"| {drug} | {m['n']} | {pct(m['sensitivity'])} | {pct(m['specificity'])} "
            f"| {pct(m['ppv'])} | {pct(m['npv'])} | {pct(m['vme'])} | {pct(m['me'])} "
            f"| {pct(m['concordance'])} | {m['novel_candidates']} |\n"
        )
    if report["lineage"]:
        l = report["lineage"]
        fh.write(
            f"\n## Lineage/genotype concordance (n={l['n']})\n\n"
            f"- exact: {pct(l['exact'])}%\n"
            f"- prefix-consistent (hierarchical): {pct(l['prefix_consistent'])}%\n"
        )
    fh.write(
        "\n*VME = Very Major Error (predicted susceptible, truly resistant — the "
        "unsafe miss). ME = Major Error. 'novel?' = VME cases where Dragon still "
        "surfaced an uncatalogued variant in a drug-linked gene (a candidate "
        "mechanism a fixed-panel k-mer tool cannot report).*\n"
    )


def parse_calls(call_field):
    """`gyrA_S83F(Assoc w/ R);parC_S80I(Uncatalogued)` → {'gyrA_S83F', 'parC_S80I'}
    plus the set of those graded Uncatalogued."""
    called, uncat = set(), set()
    for c in call_field:
        c = c.strip()
        if not c or c == "-":
            continue
        name, _, grade = c.partition("(")
        name = name.strip()
        called.add(name)
        if "Uncatalogued" in grade:
            uncat.add(name)
    return called, uncat


def benchmark_variants(dragon, truth_rows, variant_cols, id_key="sample"):
    """Variant-level concordance: for each catalogued mutation column, compare
    Dragon's per-genome call against the truth 0/1 flag.

    Also counts, across all genomes, the mutations Dragon reported that are NOT
    in the truth column set at all (`extra_uncatalogued`) — variants a
    fixed-panel tool cannot surface by construction.
    """
    per_variant = {v: {"TP": 0, "FP": 0, "TN": 0, "FN": 0} for v in variant_cols}
    extra = defaultdict(int)
    n = 0
    for row in truth_rows:
        g = normalise_genome(row[id_key])
        if g not in dragon:
            continue
        n += 1
        called, uncat = parse_calls(dragon[g]["calls"])
        for v in variant_cols:
            t = row.get(v, "0") == "1"
            p = v in called
            per_variant[v][confusion(p, t)] += 1
        for c in called:
            if c not in variant_cols and c not in PHYLO_SNPS:
                extra[c] += 1

    out = {}
    for v, c in per_variant.items():
        tp, fp, tn, fn = c["TP"], c["FP"], c["TN"], c["FN"]
        if tp + fn == 0 and fp == 0:
            continue  # variant absent from both — nothing to report
        out[v] = {
            **c,
            "sensitivity": rate(tp, tp + fn),
            "specificity": rate(tn, tn + fp),
            "ppv": rate(tp, tp + fp),
            "concordance": rate(tp + tn, tp + fp + tn + fn),
        }
    return {"n_shared": n, "per_variant": out,
            "extra_calls": dict(sorted(extra.items(), key=lambda kv: -kv[1])[:30])}


def benchmark_lineage(dragon, truth_rows, cols, id_key="sample"):
    """Compare Dragon's lineage call against one or more reference genotype
    columns (e.g. the consortium's `Final_genotype` and `Mykrobe_genotype`),
    giving a direct head-to-head. Scored exactly and by hierarchical prefix, so
    calling `4.3.1` where the reference says `4.3.1.1` counts as consistent
    rather than wrong.
    """
    out = {}
    for col in cols:
        exact = prefix = total = uncalled = 0
        for row in truth_rows:
            g = normalise_genome(row[id_key])
            if g not in dragon:
                continue
            ref = (row.get(col) or "").strip()
            if not ref or ref in ("-", "NA"):
                continue
            total += 1
            dl = (dragon[g].get("lineage") or "-").strip()
            if dl in ("", "-"):
                uncalled += 1
                continue
            if dl == ref:
                exact += 1
            if ref.startswith(dl) or dl.startswith(ref):
                prefix += 1
        out[col] = {
            "n": total,
            "uncalled": uncalled,
            "exact": rate(exact, total),
            "prefix_consistent": rate(prefix, total),
        }
    return out


def write_variant_report(rep, fh):
    fh.write("# dragon type — variant-level concordance\n\n")
    fh.write(f"- genomes evaluated: {rep['n_shared']}\n\n")
    fh.write("| variant | n_truth+ | TP | FP | FN | sens | spec | PPV | concord |\n")
    fh.write("|---------|----------|----|----|----|------|------|-----|---------|\n")
    def pct(x):
        return "-" if x != x else f"{100*x:.1f}"
    for v, m in sorted(rep["per_variant"].items()):
        fh.write(
            f"| {v} | {m['TP']+m['FN']} | {m['TP']} | {m['FP']} | {m['FN']} "
            f"| {pct(m['sensitivity'])} | {pct(m['specificity'])} | {pct(m['ppv'])} "
            f"| {pct(m['concordance'])} |\n"
        )
    if rep.get("lineage"):
        fh.write("\n## Lineage concordance (head-to-head)\n\n")
        fh.write("| reference column | n | uncalled | exact | prefix-consistent |\n")
        fh.write("|------------------|---|----------|-------|-------------------|\n")
        for col, m in rep["lineage"].items():
            fh.write(f"| {col} | {m['n']} | {m['uncalled']} | {pct(m['exact'])} "
                     f"| {pct(m['prefix_consistent'])} |\n")
    if rep["extra_calls"]:
        fh.write("\n## Calls outside the truth column set\n\n")
        fh.write("Variants Dragon reported that the reference tool's fixed panel "
                 "does not enumerate — candidate novel/uncatalogued determinants.\n\n")
        fh.write("| variant | genomes |\n|---------|---------|\n")
        for k, c in rep["extra_calls"].items():
            fh.write(f"| {k} | {c} |\n")


def selftest():
    # Two genomes: gA truly RIF-R with catalogued call; gB truly RIF-R but only
    # an uncatalogued rpoB variant (novel candidate); gC truly S predicted S.
    dragon = {
        "gA": {"drugs": {"rifampicin"}, "calls": ["rpoB_S450L(Assoc w/ R)"],
               "lineage": "4.3.1", "markers": {"rpoB"}},
        # gB: truly R, no catalogued call, but an uncatalogued rpoB variant →
        # counts as a candidate novel mechanism.
        "gB": {"drugs": set(), "calls": ["rpoB_L999P(Uncatalogued)"],
               "lineage": "4.3.1.1", "markers": {"rpoB"}},
        "gC": {"drugs": set(), "calls": [], "lineage": "2.1", "markers": {"rpoB"}},
        # gD: truly R, and its only uncatalogued call is a known phylogenetic
        # polymorphism — must NOT be counted as a candidate mechanism.
        "gD": {"drugs": set(), "calls": ["katG_R463L(Uncatalogued)"],
               "lineage": "2.1", "markers": {"katG"}},
    }
    truth = {
        "gA": {"pheno": {"rifampicin": "R"}, "lineage": "4.3.1"},
        "gB": {"pheno": {"rifampicin": "R"}, "lineage": "4.3.1"},
        "gC": {"pheno": {"rifampicin": "S"}, "lineage": "2.1"},
        "gD": {"pheno": {"isoniazid": "R"}, "lineage": "2.1"},
    }
    rep = benchmark(dragon, truth)
    m = rep["per_drug"]["rifampicin"]
    assert m == {**m, "TP": 1, "FN": 1, "TN": 1, "FP": 0}, m
    assert abs(m["sensitivity"] - 0.5) < 1e-9, m
    assert abs(m["specificity"] - 1.0) < 1e-9, m
    assert abs(m["vme"] - 0.5) < 1e-9, m
    assert m["novel_candidates"] == 1, m  # gB only
    # gD is INH-R with only a phylogenetic katG polymorphism → NOT a candidate.
    inh = rep["per_drug"]["isoniazid"]
    assert inh["FN"] == 1, inh
    assert inh["novel_candidates"] == 0, inh
    # gA, gC, gD match exactly; gB is 4.3.1.1 vs truth 4.3.1 → prefix-consistent
    # but not exact. So exact = 3/4, prefix-consistent = 4/4.
    assert abs(rep["lineage"]["exact"] - 3 / 4) < 1e-9, rep["lineage"]
    assert abs(rep["lineage"]["prefix_consistent"] - 1.0) < 1e-9, rep["lineage"]
    print("selftest OK:", json.dumps(m, indent=2))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true", help="run the metrics self-test and exit")
    ap.add_argument("--dragon", help="dragon type per-genome TSV (<prefix>.typing.tsv)")
    ap.add_argument("--truth", help="truth CSV/TSV")
    ap.add_argument("--id-col", default="sample", help="genome id column in the truth table")
    ap.add_argument("--drug-map", default="",
                    help="comma list drug=column, e.g. 'rifampicin=RIF,isoniazid=INH'")
    ap.add_argument("--resistant-values", default="R,1,RESISTANT,res",
                    help="comma list of truth cell values meaning resistant")
    ap.add_argument("--lineage-col", default=None, help="lineage column in the truth table")
    ap.add_argument("--out", default="-", help="markdown report output ('-' = stdout)")
    ap.add_argument("--json", default=None, help="also write the raw report as JSON here")
    ap.add_argument("--variant-cols", default="",
                    help="comma list of per-mutation truth columns (e.g. "
                         "'gyrA_S83F,parC_S80I'). Enables variant-level concordance "
                         "instead of drug-level.")
    ap.add_argument("--lineage-cols", default="",
                    help="comma list of reference genotype columns to compare "
                         "Dragon's lineage against, e.g. "
                         "'Final_genotype,Mykrobe_genotype' (variant mode)")
    args = ap.parse_args()

    if args.selftest:
        selftest()
        return

    # Variant-level mode
    if args.variant_cols:
        if not (args.dragon and args.truth):
            ap.error("--dragon and --truth are required")
        cols = [c.strip() for c in args.variant_cols.split(",") if c.strip()]
        dragon = parse_dragon_tsv(args.dragon)
        delim = "\t" if args.truth.endswith((".tsv", ".txt")) else ","
        truth_rows = list(csv.DictReader(open(args.truth, newline=""), delimiter=delim))
        rep = benchmark_variants(dragon, truth_rows, cols, args.id_col)
        if args.lineage_cols:
            rep["lineage"] = benchmark_lineage(
                dragon, truth_rows,
                [c.strip() for c in args.lineage_cols.split(",") if c.strip()],
                args.id_col,
            )
        fh = sys.stdout if args.out == "-" else open(args.out, "w")
        write_variant_report(rep, fh)
        if args.json:
            json.dump(rep, open(args.json, "w"), indent=2)
        return

    if not (args.dragon and args.truth and args.drug_map):
        ap.error("--dragon, --truth and --drug-map are required (or use --selftest)")

    drug_cols = dict(kv.split("=", 1) for kv in args.drug_map.split(",") if "=" in kv)
    dragon = parse_dragon_tsv(args.dragon)
    truth = parse_truth(
        args.truth, args.id_col, drug_cols,
        args.resistant_values.split(","), args.lineage_col,
    )
    report = benchmark(dragon, truth)
    fh = sys.stdout if args.out == "-" else open(args.out, "w")
    write_report(report, fh)
    if args.json:
        json.dump(report, open(args.json, "w"), indent=2)


if __name__ == "__main__":
    main()
