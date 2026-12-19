#!/usr/bin/env python3
"""Three-way head-to-head: Dragon vs TB-Profiler vs Mykrobe, all scored against
the SAME CRyPTIC binary phenotype on the SAME assemblies.

For each tool we reduce its output to {sample: set(drugs predicted resistant)}
and compute, per drug, sensitivity / specificity / very-major-error against the
phenotype truth — so the three appear side by side, which is the comparison a
reviewer asks for behind any "we match/beat tool X" claim.

Parsers are deliberately tolerant of tool version differences:
  * Mykrobe  — JSON: <sample>.susceptibility.<Drug>.predict in {R,r} => resistant.
  * TB-Profiler — JSON: every drug named in `dr_variants[*].gene_associated_drugs`
    (or `drug`) => resistant. Reading drug associations off the variants is
    stable across versions.
  * Dragon   — the per-genome typing TSV (resistant_drugs column).
"""
import argparse
import csv
import glob
import json
import os
import sys
from collections import defaultdict

# Normalise every tool's drug vocabulary to the CRyPTIC column names.
DRUG_ALIASES = {
    "rifampicin": "rifampicin", "rifampin": "rifampicin",
    "isoniazid": "isoniazid",
    "ethambutol": "ethambutol",
    "pyrazinamide": "pyrazinamide",
    "streptomycin": "streptomycin",
    "levofloxacin": "levofloxacin",
    "moxifloxacin": "moxifloxacin",
    "ofloxacin": "ofloxacin", "ciprofloxacin": "ciprofloxacin",
    "fluoroquinolones": "fluoroquinolones", "quinolones": "fluoroquinolones",
    "amikacin": "amikacin",
    "kanamycin": "kanamycin",
    "capreomycin": "capreomycin",
    "ethionamide": "ethionamide",
    "bedaquiline": "bedaquiline",
    "clofazimine": "clofazimine",
    "delamanid": "delamanid",
    "linezolid": "linezolid",
    "rifabutin": "rifabutin",
}


def norm_drug(d):
    if not isinstance(d, str):
        return None
    return DRUG_ALIASES.get(d.strip().lower())


def strip_ext(name):
    for e in (".results.json", ".json", ".fa.gz", ".fa", ".fasta", ".fna", ".gz"):
        if name.endswith(e):
            name = name[: -len(e)]
    return name


def parse_dragon(path):
    out = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            s = strip_ext(row["genome"])
            drugs = set()
            v = (row.get("resistant_drugs") or "-").strip()
            if v not in ("-", ""):
                for d in v.split(";"):
                    nd = norm_drug(d)
                    if nd:
                        drugs.add(nd)
            out[s] = drugs
    return out


def parse_mykrobe(dirpath):
    out = {}
    for p in glob.glob(os.path.join(dirpath, "*.json")):
        try:
            data = json.load(open(p))
        except Exception:
            continue
        # {sample: {susceptibility: {Drug: {predict: "R"/"S"/"r"}}}}
        for sample, rec in data.items():
            s = strip_ext(sample)
            susc = rec.get("susceptibility", {}) if isinstance(rec, dict) else {}
            drugs = set()
            for drug, v in susc.items():
                nd = norm_drug(drug)
                pred = (v or {}).get("predict", "") if isinstance(v, dict) else ""
                if nd and str(pred).upper().startswith("R"):
                    drugs.add(nd)
            out[s] = drugs
    return out


def parse_tbprofiler(dirpath):
    out = {}
    results = glob.glob(os.path.join(dirpath, "results", "*.results.json")) \
        or glob.glob(os.path.join(dirpath, "*.results.json"))
    for p in results:
        try:
            data = json.load(open(p))
        except Exception:
            continue
        s = strip_ext(os.path.basename(p))
        drugs = set()
        for v in data.get("dr_variants", []):
            # TB-Profiler v6: each dr_variant carries an `annotation` list, and
            # every entry with type=="drug_resistance" names its `drug`.
            for ann in v.get("annotation", []) or []:
                if not isinstance(ann, dict):
                    continue
                conf = str(ann.get("confidence", "")).lower()
                # Count only resistance-associated gradings, mirroring how we
                # score Dragon (assoc / assoc-interim), not "uncertain".
                if ann.get("type") == "drug_resistance" and "assoc w r" in conf:
                    nd = norm_drug(str(ann.get("drug", "")))
                    if nd:
                        drugs.add(nd)
            # Fallback for older schemas that put a drug string at the variant
            # level (norm_drug ignores non-strings).
            for k in ("gene_associated_drugs", "drugs", "drug"):
                val = v.get(k)
                for d in (val if isinstance(val, list) else [val]):
                    nd = norm_drug(d)
                    if nd:
                        drugs.add(nd)
        out[s] = drugs
    return out


def parse_truth(path, id_col, resistant_values):
    delim = "\t" if path.endswith((".tsv", ".txt")) else ","
    rv = {x.lower() for x in resistant_values}
    truth = {}
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter=delim)
        drug_cols = [c for c in r.fieldnames if norm_drug(c)]
        for row in r:
            s = strip_ext(row[id_col])
            ph = {}
            for c in drug_cols:
                val = (row.get(c) or "").strip()
                if val == "" or val.upper() in ("NA", "U", "-"):
                    continue
                ph[norm_drug(c)] = "R" if val.lower() in rv else "S"
            truth[s] = ph
    return truth


def score(pred, truth):
    """pred: {sample: set(drugs)}; returns {drug: metrics} over shared samples."""
    shared = [s for s in truth if s in pred]
    drugs = sorted({d for t in truth.values() for d in t})
    out = {}
    for drug in drugs:
        tp = fp = tn = fn = 0
        for s in shared:
            ph = truth[s].get(drug)
            if ph is None:
                continue
            r = drug in pred[s]
            if ph == "R":
                tp, fn = (tp + 1, fn) if r else (tp, fn + 1)
            else:
                fp, tn = (fp + 1, tn) if r else (fp, tn + 1)
        n = tp + fp + tn + fn
        if n == 0:
            continue
        out[drug] = {
            "n": n, "TP": tp, "FP": fp, "TN": tn, "FN": fn,
            "sens": tp / (tp + fn) if tp + fn else float("nan"),
            "spec": tn / (tn + fp) if tn + fp else float("nan"),
            "vme": fn / (tp + fn) if tp + fn else float("nan"),
        }
    return out, len(shared)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dragon", required=True)
    ap.add_argument("--tbprofiler-dir", required=True)
    ap.add_argument("--mykrobe-dir", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--id-col", default="sample")
    ap.add_argument("--resistant-values", default="R,1,RESISTANT")
    ap.add_argument("--out", default="-")
    args = ap.parse_args()

    truth = parse_truth(args.truth, args.id_col, args.resistant_values.split(","))
    tools = {
        "Dragon": parse_dragon(args.dragon),
        "TB-Profiler": parse_tbprofiler(args.tbprofiler_dir),
        "Mykrobe": parse_mykrobe(args.mykrobe_dir),
    }
    for name, d in tools.items():
        print(f"[{name}] {len(d)} samples parsed", file=sys.stderr)

    scored, n_shared = {}, {}
    for name, d in tools.items():
        out, n = score(d, truth)
        scored[name] = out
        n_shared[name] = n

    fh = sys.stdout if args.out == "-" else open(args.out, "w")
    fh.write("# Head-to-head: Dragon vs TB-Profiler vs Mykrobe\n\n")
    fh.write("Same assemblies, same CRyPTIC phenotype. Samples scored per tool: "
             + ", ".join(f"{k} {v}" for k, v in n_shared.items()) + ".\n\n")
    fh.write("Sensitivity / specificity / very-major-error (%), per drug per tool.\n\n")

    drugs = sorted({d for s in scored.values() for d in s})
    fh.write("| Drug | Dragon sens | TBP sens | Myk sens | Dragon spec | TBP spec | Myk spec | Dragon VME | TBP VME | Myk VME |\n")
    fh.write("|" + "---|" * 10 + "\n")

    def cell(name, drug, key):
        m = scored[name].get(drug)
        if not m or m[key] != m[key]:
            return "-"
        return f"{100*m[key]:.1f}"

    for drug in drugs:
        fh.write(
            f"| {drug} "
            f"| {cell('Dragon',drug,'sens')} | {cell('TB-Profiler',drug,'sens')} | {cell('Mykrobe',drug,'sens')} "
            f"| {cell('Dragon',drug,'spec')} | {cell('TB-Profiler',drug,'spec')} | {cell('Mykrobe',drug,'spec')} "
            f"| {cell('Dragon',drug,'vme')} | {cell('TB-Profiler',drug,'vme')} | {cell('Mykrobe',drug,'vme')} |\n"
        )
    json.dump({"n_shared": n_shared, "scored": scored},
              open((args.out if args.out != "-" else "compare_tools") + ".json", "w"),
              indent=2)


if __name__ == "__main__":
    main()
