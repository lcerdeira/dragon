#!/usr/bin/env python3
"""Prepare the CRyPTIC truth set for `dragon type` benchmarking.

CRyPTIC gives phenotypes keyed by ENA run (ERR…); AllTheBacteria (ATB) serves
assemblies keyed by BioSample (SAMEA…). This script bridges them:

  1. read the CRyPTIC reuse table,
  2. map ENA_RUN -> BioSample via the ENA portal API (batched, cached, resumable),
  3. write a truth table keyed by BioSample — matching the genome names Dragon
     derives from the assembly *filenames*,
  4. write an ATB download manifest (`<sample>\\t<url>`) in the same format
     `hpc/download_shigella.sh` consumes.

Usage:
  python3 prepare_cryptic.py --table CRyPTIC_reuse_table_20240917.csv --outdir .
  # optional balanced pilot subset on one drug:
  python3 prepare_cryptic.py ... --pilot-drug RIF --pilot-n 500
"""
import argparse
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request

ENA_API = "https://www.ebi.ac.uk/ena/portal/api/search"
ATB_URL = "https://allthebacteria-assemblies.s3.eu-west-2.amazonaws.com/{}.fa.gz"

DRUGS = {  # CRyPTIC code -> drug name used in the catalogue/benchmark
    "RIF": "rifampicin", "INH": "isoniazid", "EMB": "ethambutol",
    "LEV": "levofloxacin", "MXF": "moxifloxacin", "ETH": "ethionamide",
    "AMI": "amikacin", "KAN": "kanamycin", "BDQ": "bedaquiline",
    "CFZ": "clofazimine", "DLM": "delamanid", "LZD": "linezolid",
    "RFB": "rifabutin",
}


def map_runs_to_biosample(runs, cache_path, batch=400, retries=4):
    """ENA_RUN -> BioSample, batched and cached on disk (resumable)."""
    cache = {}
    if os.path.exists(cache_path):
        cache = json.load(open(cache_path))
    todo = [r for r in runs if r not in cache]
    print(f"[map] {len(cache)} cached, {len(todo)} to fetch", file=sys.stderr)

    for i in range(0, len(todo), batch):
        chunk = todo[i : i + batch]
        data = urllib.parse.urlencode({
            "result": "read_run",
            "includeAccessionType": "run",
            "includeAccessions": ",".join(chunk),
            "fields": "run_accession,sample_accession",
            "format": "tsv",
        }).encode()
        for attempt in range(retries):
            try:
                with urllib.request.urlopen(ENA_API, data=data, timeout=120) as fh:
                    text = fh.read().decode()
                break
            except Exception as e:  # transient network / API hiccup
                if attempt == retries - 1:
                    print(f"[map] batch {i} failed permanently: {e}", file=sys.stderr)
                    text = ""
                else:
                    time.sleep(3 * (attempt + 1))
        for line in text.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2 and parts[1]:
                cache[parts[0]] = parts[1]
        json.dump(cache, open(cache_path, "w"))
        print(f"[map] {min(i+batch, len(todo))}/{len(todo)}", file=sys.stderr)
    return cache


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True, help="CRyPTIC reuse table CSV")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--quality", default="HIGH",
                    help="keep only phenotypes with this quality (blank = keep all)")
    ap.add_argument("--pilot-drug", default=None, help="e.g. RIF — build a balanced subset")
    ap.add_argument("--pilot-n", type=int, default=500, help="per class (R and S)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    rows = list(csv.DictReader(open(args.table, newline="")))
    print(f"[in] {len(rows)} CRyPTIC rows", file=sys.stderr)

    runs = [r["ENA_RUN"].strip() for r in rows if r.get("ENA_RUN", "").strip()]
    mapping = map_runs_to_biosample(
        runs, os.path.join(args.outdir, "run2biosample.json")
    )
    print(f"[map] resolved {len(mapping)}/{len(runs)}", file=sys.stderr)

    # Build the truth table keyed by BioSample (== Dragon genome name).
    fields = ["sample", "ENA_RUN", "UNIQUEID"] + [DRUGS[c] for c in DRUGS]
    out_rows = []
    for r in rows:
        run = r.get("ENA_RUN", "").strip()
        bs = mapping.get(run)
        if not bs:
            continue
        rec = {"sample": bs, "ENA_RUN": run, "UNIQUEID": r.get("UNIQUEID", "")}
        for code, drug in DRUGS.items():
            pheno = (r.get(f"{code}_BINARY_PHENOTYPE") or "").strip()
            qual = (r.get(f"{code}_PHENOTYPE_QUALITY") or "").strip()
            if args.quality and qual and qual != args.quality:
                pheno = ""  # drop lower-confidence phenotypes
            rec[drug] = pheno if pheno in ("R", "S") else ""
        out_rows.append(rec)

    truth_path = os.path.join(args.outdir, "cryptic_truth.csv")
    with open(truth_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out_rows)
    print(f"[out] {truth_path}: {len(out_rows)} rows", file=sys.stderr)

    # Full ATB download manifest.
    man_path = os.path.join(args.outdir, "cryptic_atb_urls.tsv")
    with open(man_path, "w") as fh:
        for rec in out_rows:
            fh.write(f"{rec['sample']}\t{ATB_URL.format(rec['sample'])}\n")
    print(f"[out] {man_path}: {len(out_rows)} samples", file=sys.stderr)

    # Optional balanced pilot subset.
    if args.pilot_drug:
        drug = DRUGS[args.pilot_drug]
        R = [r for r in out_rows if r[drug] == "R"][: args.pilot_n]
        S = [r for r in out_rows if r[drug] == "S"][: args.pilot_n]
        pilot = R + S
        p_truth = os.path.join(args.outdir, f"pilot_{args.pilot_drug}_truth.csv")
        with open(p_truth, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(pilot)
        p_man = os.path.join(args.outdir, f"pilot_{args.pilot_drug}_urls.tsv")
        with open(p_man, "w") as fh:
            for rec in pilot:
                fh.write(f"{rec['sample']}\t{ATB_URL.format(rec['sample'])}\n")
        print(f"[out] pilot {args.pilot_drug}: {len(R)} R + {len(S)} S -> {p_truth}",
              file=sys.stderr)

    # Phenotype summary
    print("\n[summary] usable phenotypes per drug:", file=sys.stderr)
    for code, drug in DRUGS.items():
        r = sum(1 for x in out_rows if x[drug] == "R")
        s = sum(1 for x in out_rows if x[drug] == "S")
        if r or s:
            print(f"  {drug:14} R={r:5}  S={s:5}", file=sys.stderr)


if __name__ == "__main__":
    main()
