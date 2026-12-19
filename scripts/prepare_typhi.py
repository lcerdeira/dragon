#!/usr/bin/env python3
"""Prepare the Typhoid Genomics Consortium truth set for `dragon type`.

Source: `TGC_data.csv` from
https://github.com/typhoidgenomics/TyphoidGenomicsConsortiumWG1 — the tabulated
data behind Carey et al. 2023 (eLife 12:e85867), 13,000 Typhi genomes analysed
with GenoTyphi + Pathogenwatch.

Why this set is strong for us: it carries **per-mutation** truth columns
(`gyrA_S83F`, `parC_S80I`, `gyrB_S464F`, …) that match our catalogue rules
one-for-one, so we can score *variant-level* concordance rather than only
drug-level. It also ships `Mykrobe_genotype`, giving a direct head-to-head on
lineage calling.

Caveat (must be stated in the paper): these are genomically *predicted* calls,
not phenotypic DST. They validate agreement with the established tools, not
phenotypic accuracy.

Assemblies come from AllTheBacteria, keyed by BioSample. `Sample Accession` is
already a BioSample for many rows; the rest are mapped via the ENA portal API.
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

# Catalogue-matching QRDR / efflux mutation columns.
VARIANT_COLS = [
    "gyrA_S83F", "gyrA_S83Y", "gyrA_D87G", "gyrA_D87N", "gyrA_D87Y",
    "gyrA_D87A", "gyrA_D87V",
    "gyrB_S464F", "gyrB_S464Y", "gyrB_Q465L", "gyrB_Q465R",
    "parC_S80I", "parC_E84K", "parC_E84G",
    "acrB_R717L", "acrB_R717Q",
]
META_COLS = ["Final_genotype", "Mykrobe_genotype", "cipNS", "cipR", "MDR", "XDR", "CIP"]


def ena_map(accessions, cache_path, result="read_run", key="run_accession",
            batch=400, retries=4):
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
    todo = [a for a in accessions if a not in cache]
    print(f"[map:{result}] {len(cache)} cached, {len(todo)} to fetch", file=sys.stderr)
    for i in range(0, len(todo), batch):
        chunk = todo[i : i + batch]
        data = urllib.parse.urlencode({
            "result": result,
            "includeAccessionType": "run" if result == "read_run" else "sample",
            "includeAccessions": ",".join(chunk),
            "fields": f"{key},sample_accession",
            "format": "tsv",
        }).encode()
        text = ""
        for attempt in range(retries):
            try:
                with urllib.request.urlopen(ENA_API, data=data, timeout=120) as fh:
                    text = fh.read().decode()
                break
            except Exception as e:
                if attempt == retries - 1:
                    print(f"[map] batch {i} failed: {e}", file=sys.stderr)
                else:
                    time.sleep(3 * (attempt + 1))
        for line in text.splitlines()[1:]:
            p = line.split("\t")
            if len(p) >= 2 and p[1]:
                cache[p[0]] = p[1]
        json.dump(cache, open(cache_path, "w"))
        print(f"[map] {min(i+batch, len(todo))}/{len(todo)}", file=sys.stderr)
    return cache


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True, help="TGC_data.csv")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--pilot-n", type=int, default=500,
                    help="per class (with QRDR mutation / without)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    rows = [r for r in csv.DictReader(open(args.table, newline=""))
            if (r.get("exclude_assembly") or "").upper() != "TRUE"]
    print(f"[in] {len(rows)} rows after exclude_assembly filter", file=sys.stderr)

    # Resolve BioSample per row.
    direct = 0
    need_run = []
    for r in rows:
        samp = (r.get("Sample Accession") or "").strip()
        if samp.startswith("SAM"):
            r["_biosample"] = samp
            direct += 1
        else:
            run = (r.get("Data Accession") or "").strip()
            if run[:3] in ("ERR", "SRR", "DRR"):
                need_run.append(run)
    print(f"[map] {direct} already BioSample; {len(need_run)} runs to map",
          file=sys.stderr)
    run2bs = ena_map(sorted(set(need_run)),
                     os.path.join(args.outdir, "typhi_run2biosample.json"))
    for r in rows:
        if "_biosample" not in r:
            r["_biosample"] = run2bs.get((r.get("Data Accession") or "").strip(), "")

    usable = [r for r in rows if r["_biosample"]]
    print(f"[map] resolved {len(usable)}/{len(rows)}", file=sys.stderr)

    fields = ["sample", "data_accession"] + VARIANT_COLS + META_COLS
    out_rows = []
    for r in usable:
        rec = {"sample": r["_biosample"], "data_accession": r.get("Data Accession", "")}
        for c in VARIANT_COLS:
            v = (r.get(c) or "0").strip()
            rec[c] = "1" if v not in ("0", "", "NA", "FALSE") else "0"
        for c in META_COLS:
            rec[c] = (r.get(c) or "").strip()
        out_rows.append(rec)

    truth = os.path.join(args.outdir, "typhi_truth.csv")
    with open(truth, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out_rows)
    print(f"[out] {truth}: {len(out_rows)} rows", file=sys.stderr)

    man = os.path.join(args.outdir, "typhi_atb_urls.tsv")
    with open(man, "w") as fh:
        for rec in out_rows:
            fh.write(f"{rec['sample']}\t{ATB_URL.format(rec['sample'])}\n")

    # Balanced pilot: genomes carrying >=1 QRDR mutation vs none.
    def has_qrdr(rec):
        return any(rec[c] == "1" for c in VARIANT_COLS if c.startswith(("gyrA", "gyrB", "parC")))
    pos = [r for r in out_rows if has_qrdr(r)][: args.pilot_n]
    neg = [r for r in out_rows if not has_qrdr(r)][: args.pilot_n]
    pilot = pos + neg
    p_truth = os.path.join(args.outdir, "pilot_typhi_truth.csv")
    with open(p_truth, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(pilot)
    with open(os.path.join(args.outdir, "pilot_typhi_urls.tsv"), "w") as fh:
        for rec in pilot:
            fh.write(f"{rec['sample']}\t{ATB_URL.format(rec['sample'])}\n")
    print(f"[out] pilot: {len(pos)} QRDR+ / {len(neg)} QRDR- -> {p_truth}", file=sys.stderr)

    print("\n[summary] variant positives (full set):", file=sys.stderr)
    for c in VARIANT_COLS:
        n = sum(1 for r in out_rows if r[c] == "1")
        if n:
            print(f"  {c:14} {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
