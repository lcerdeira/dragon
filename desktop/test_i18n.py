#!/usr/bin/env python3
"""Checks that the interface can actually say everything the engine can report.

This exists because of a real miss: `Uncatalogued` is a grade the engine
assigns at run time, it was absent from `GRADE_KEY`, and the renderer silently
fell through to the raw English string — so the word appeared untranslated in
all four languages and nobody noticed until the report was looked at. The same
fall-through hid a second bug: `Not assoc w/ R - interim` was mapped to the key
for `Not assoc w/ R`, quietly dropping the "interim" qualifier.

Both are the same shape of failure: a missing mapping degrades to something
plausible instead of failing. So the mapping is now checked against the Rust
source that defines the grades, rather than maintained by memory.

Run:  python3 desktop/test_i18n.py
"""

import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "desktop" / "i18n"))

from strings import DEFAULT, LANGUAGES, STRINGS, t  # noqa: E402

spec = importlib.util.spec_from_file_location("tw", ROOT / "desktop" / "thundera_web.py")
tw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tw)

failures = []


def check(name, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}{(': ' + detail) if detail and not ok else ''}")
    if not ok:
        failures.append(f"{name}: {detail}")


# 1. Every grade label the engine emits must have a mapping AND a translation.
cat_rs = (ROOT / "src" / "typing" / "catalogue.rs").read_text()
body = cat_rs.split("pub fn label", 1)[1].split("\n    }", 1)[0]
engine_grades = sorted(set(re.findall(r'=>\s*"([^"]+)"', body)))
check("engine grade labels found in catalogue.rs", len(engine_grades) >= 5,
      f"found {engine_grades}")
for g in engine_grades:
    check(f"grade mapped: {g!r}", g in tw.GRADE_KEY,
          "no entry in GRADE_KEY, so it renders as raw English")

# 2. Each mapped key must exist in EVERY language (not just fall back silently).
for g, (key, _style) in tw.GRADE_KEY.items():
    for lang in LANGUAGES:
        has = key in STRINGS[lang]
        check(f"{lang}: translation for {g!r}", has, f"missing key {key!r}")

# 3. No two grades may share a translation key — that is how the "interim"
#    qualifier was silently dropped.
seen = {}
for g, (key, _s) in tw.GRADE_KEY.items():
    if key in seen:
        check(f"distinct key for {g!r}", False,
              f"shares key {key!r} with {seen[key]!r}, losing the distinction")
    seen[key] = g
check("every grade has a distinct translation key", True)

# 4. Full key parity across languages.
base = set(STRINGS[DEFAULT])
for lang in LANGUAGES:
    missing = base - set(STRINGS[lang])
    check(f"{lang}: complete", not missing, f"missing {sorted(missing)}")

# 5. A rendered report must not leak a raw engine grade string in any language.
row = {
    "genome": "s.fq", "lineage": "lineage2.2.1", "speciation": "-",
    "resistant_drugs": "isoniazid",
    "resistance_calls": ";".join(f"geneX_A1B({g})" for g in engine_grades),
    "markers_typed": "geneX", "not_assessed": "pncA",
}
for lang in LANGUAGES:
    html = tw.render_report(lang, row, "catalogues/x.toml", "dragon 0.1.0")
    leaked = [g for g in engine_grades
              if g in html and t(lang, tw.GRADE_KEY[g][0]) != g]
    check(f"{lang}: no raw grade string in the report", not leaked, f"leaked {leaked}")

print()
if failures:
    print(f"{len(failures)} FAILURE(S)")
    sys.exit(1)
print("all i18n checks passed")
