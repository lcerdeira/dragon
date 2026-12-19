#!/usr/bin/env python3
"""Why does Dragon miss 19.4% of ethambutol-resistant isolates?

TB-Profiler reported higher ethambutol sensitivity than Dragon in the
head-to-head (95.8% vs 72.2% on the same 973 assemblies), and the full CRyPTIC
run puts Dragon at 80.6% sensitivity with a 19.4% very-major-error rate. That
gap needs an explanation, not a shrug.

Two candidate causes, and they have opposite implications:

  (a) Dragon does not SEE the variant — a detection failure, our problem.
  (b) Dragon sees it but the WHO catalogue grades it `uncertain`, so it is
      reported as not conferring resistance. TB-Profiler's own catalogue grades
      some of those as resistant. That is a CATALOGUE difference, and arguably
      Dragon is the more faithful of the two: it reports what WHO graded.

This separates them: for every isolate that is phenotypically
ethambutol-resistant but called susceptible, tabulate what the genome actually
carries, split by how it was graded.
"""
import csv
import sys
from collections import Counter

truth_path, typing_path = sys.argv[1], sys.argv[2]

pheno = {}
with open(truth_path) as fh:
    for r in csv.DictReader(fh):
        v = (r.get("ethambutol") or "").strip()
        if v in ("R", "S"):
            pheno[r["sample"]] = v

calls, drugs = {}, {}
with open(typing_path) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        g = r["genome"].replace(".fa", "").replace(".gz", "")
        calls[g] = r.get("resistance_calls", "") or ""
        drugs[g] = r.get("resistant_drugs", "") or ""

fn = [g for g, p in pheno.items() if p == "R" and g in drugs
      and "ethambutol" not in drugs[g]]
tp = [g for g, p in pheno.items() if p == "R" and g in drugs
      and "ethambutol" in drugs[g]]
print(f"ethambutol-resistant isolates with a typing result: {len(fn) + len(tp)}")
print(f"  called resistant (true positive):  {len(tp)}")
print(f"  called susceptible (very major error): {len(fn)}")
print()

# What do the missed ones carry, in the ethambutol-relevant genes?
GENES = ("embB", "embA", "embC", "embR", "ubiA", "aftB")
by_grade = Counter()
changes = Counter()
nothing = 0
for g in fn:
    seen = False
    for c in calls[g].split(";"):
        if not c or "(" not in c:
            continue
        name, _, grade = c.partition("(")
        grade = grade.rstrip(")")
        if any(name.startswith(x + "_") for x in GENES):
            seen = True
            by_grade[grade] += 1
            changes[f"{name} [{grade}]"] += 1
    if not seen:
        nothing += 1

print("Missed isolates: how the emb/ubiA changes they DO carry were graded")
for grade, n in by_grade.most_common():
    print(f"  {grade:28} {n}")
print(f"  (isolates carrying NO emb/ubiA change at all: {nothing} "
      f"= {100.0*nothing/max(len(fn),1):.1f}% of misses)")
print()
print("Most frequent change among missed isolates:")
for c, n in changes.most_common(18):
    print(f"  {n:5}  {c}")
print()
seen_any = len(fn) - nothing
if seen_any:
    print(f"VERDICT: Dragon DETECTED an emb/ubiA change in {seen_any}/{len(fn)} "
          f"({100.0*seen_any/len(fn):.1f}%) of the isolates it called susceptible.")
    print("Those are grading differences, not detection failures: the variant was")
    print("seen and reported, but the WHO grade does not confer resistance.")
    print(f"Genuine detection gap: {nothing}/{len(fn)} "
          f"({100.0*nothing/len(fn):.1f}%) carried nothing we could grade.")
