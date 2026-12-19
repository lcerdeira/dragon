#!/usr/bin/env python3
"""Thundera web interface — minimalist, four languages, no dependencies.

Runs on the Python standard library alone. That is a deliberate constraint: a
clinical or reference laboratory often cannot install packages on the machine
that holds patient sequence, and a tool that needs a package manager does not
get used there. `python3 thundera_web.py` and open the printed URL.

The file never leaves the machine. Sequence is read from the path the user
gives, Dragon runs locally, and nothing is uploaded — stated in the interface
itself, because a user handing over patient sequence deserves to know that
without reading source.

Design choices worth keeping:
  * The input-mode question is asked in plain language ("what is this
    sequence?") and its consequence is explained, because choosing wrongly
    changes whether a missing gene reads as deleted or as not assessed. That is
    a clinical difference, so it cannot be buried in a tooltip.
  * "Not assessed" is visually distinct from "no resistance found". Conflating
    "we could not look" with "we looked and it is absent" is the single most
    dangerous misreading of a report like this.
  * Uncatalogued variants get their own section rather than being dropped. A
    fixed-panel tool cannot show them at all; hiding them here would discard
    the advantage.
  * No colour-only encoding: every status carries a word as well as a colour,
    so it survives colour-blindness and monochrome printing.

Usage:
    python3 desktop/thundera_web.py [--port 8750] [--dragon ./target/release/dragon]
"""

import argparse
import html
import http.server
import json
import os
import socketserver
import subprocess
import sys
import tempfile
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "i18n"))
sys.path.insert(0, str(Path(__file__).parent))
from strings import LANGUAGES, DEFAULT, t  # noqa: E402
from search_view import (annotate_hits, hits_table, load_features,  # noqa: E402
                         overview_svg, parse_blast7)

ROOT = Path(__file__).resolve().parent.parent
ARGS = None

CSS = """
:root{
  --bg:#fbfbfa; --fg:#1b1b1a; --muted:#6b6b68; --line:#e3e3df;
  --card:#fff; --accent:#1f5f5b; --accent-soft:#eaf3f2;
  --r-bg:#fdecec; --r-fg:#8c2b2b; --u-bg:#fdf4e3; --u-fg:#8a5a12;
  --n-bg:#eef1f4; --n-fg:#4a5560; --ok-bg:#edf6ed; --ok-fg:#2a6b34;
}
@media (prefers-color-scheme:dark){
  :root{ --bg:#17181a; --fg:#ececeb; --muted:#9b9b98; --line:#2e3034;
         --card:#1e2023; --accent:#7fd4cd; --accent-soft:#1d2a29;
         --r-bg:#3a2020; --r-fg:#f3b0b0; --u-bg:#352c18; --u-fg:#e8c583;
         --n-bg:#24272b; --n-fg:#aab4bf; --ok-bg:#1d2d20; --ok-fg:#9ad3a3; }
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);
  font:16px/1.55 ui-sans-serif,system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;
  -webkit-font-smoothing:antialiased}
.wrap{max-width:780px;margin:0 auto;padding:40px 24px 80px}
header{display:flex;justify-content:space-between;align-items:flex-start;gap:16px;margin-bottom:8px}
h1{font-size:26px;letter-spacing:-.02em;margin:0;font-weight:650}
.tag{color:var(--muted);font-size:15px;margin:2px 0 28px}
select,input[type=text]{font:inherit;color:var(--fg);background:var(--card);
  border:1px solid var(--line);border-radius:8px;padding:9px 11px;width:100%}
select:focus,input:focus,button:focus-visible{outline:2px solid var(--accent);outline-offset:1px}
.card{background:var(--card);border:1px solid var(--line);border-radius:12px;
  padding:20px 22px;margin-bottom:16px}
.step{font-size:12px;font-weight:650;letter-spacing:.08em;text-transform:uppercase;
  color:var(--accent);margin-bottom:12px}
label{display:block;font-weight:560;margin:14px 0 6px;font-size:14px}
.hint{color:var(--muted);font-size:13.5px;margin-top:8px}
.radios{display:grid;gap:8px;margin-top:4px}
.radio{display:flex;gap:10px;align-items:flex-start;border:1px solid var(--line);
  border-radius:9px;padding:11px 13px;cursor:pointer;background:var(--card)}
.radio:hover{border-color:var(--accent)}
.radio input{margin:3px 0 0}
.radio b{font-weight:560;font-size:14.5px}
button{font:inherit;font-weight:600;background:var(--accent);color:#fff;border:0;
  border-radius:9px;padding:12px 22px;cursor:pointer}
button:hover{filter:brightness(1.08)}
button[disabled]{opacity:.55;cursor:progress}
table{width:100%;border-collapse:collapse;margin-top:10px;font-size:14.5px}
th{text-align:left;font-weight:600;color:var(--muted);font-size:12px;
  text-transform:uppercase;letter-spacing:.05em;padding:0 10px 7px 0}
td{padding:8px 10px 8px 0;border-top:1px solid var(--line);vertical-align:top}
.pill{display:inline-block;padding:2px 9px;border-radius:999px;font-size:12.5px;font-weight:600}
.p-r{background:var(--r-bg);color:var(--r-fg)}
.p-u{background:var(--u-bg);color:var(--u-fg)}
.p-n{background:var(--n-bg);color:var(--n-fg)}
.p-ok{background:var(--ok-bg);color:var(--ok-fg)}
.drug{display:inline-block;background:var(--r-bg);color:var(--r-fg);font-weight:650;
  padding:5px 13px;border-radius:8px;margin:0 7px 7px 0;font-size:15px}
.na{display:inline-block;background:var(--n-bg);color:var(--n-fg);font-weight:600;
  padding:4px 11px;border-radius:8px;margin:0 6px 6px 0;font-size:14px}
h2{font-size:17px;margin:26px 0 2px;font-weight:620}
.ruo{border:1px solid var(--line);border-left:3px solid var(--u-fg);background:var(--u-bg);
  color:var(--u-fg);border-radius:8px;padding:13px 16px;margin-top:28px;font-size:13.5px}
.ruo b{display:block;margin-bottom:3px}
footer{color:var(--muted);font-size:12.5px;margin-top:22px;display:flex;
  justify-content:space-between;gap:12px;flex-wrap:wrap}
.langbar{display:flex;gap:4px;flex-wrap:wrap}
.langbar a{color:var(--muted);text-decoration:none;font-size:13px;padding:3px 8px;
  border-radius:6px;border:1px solid transparent}
.langbar a[aria-current=true]{color:var(--fg);border-color:var(--line);background:var(--card);font-weight:600}
.nav{display:flex;gap:6px;margin:0 0 22px}
.nav a{font-size:14px;font-weight:560;text-decoration:none;color:var(--muted);
  padding:7px 14px;border-radius:9px;border:1px solid transparent}
.nav a[aria-current=page]{color:var(--fg);background:var(--card);border-color:var(--line)}
textarea{font:13px/1.45 ui-monospace,SFMono-Regular,Menlo,monospace;color:var(--fg);
  background:var(--card);border:1px solid var(--line);border-radius:8px;padding:11px;
  width:100%;min-height:150px;resize:vertical}
code{font:12.5px ui-monospace,SFMono-Regular,Menlo,monospace}
.err{background:var(--r-bg);color:var(--r-fg);border-radius:9px;padding:14px 16px;font-size:14px}
pre{white-space:pre-wrap;font-size:12.5px;margin:8px 0 0}
"""


def catalogues():
    """Catalogue files on disk, newest schema first. Labelled by organism."""
    out = []
    for d in (ROOT / "catalogues", ROOT / "catalogues" / "amrfinder"):
        if not d.is_dir():
            continue
        for p in sorted(d.glob("*.toml")):
            org = p.stem.replace("_", " ")
            try:
                for line in p.read_text(errors="replace").splitlines()[:40]:
                    if line.startswith("organism"):
                        org = line.split("=", 1)[1].strip().strip('"')
                        break
            except OSError:
                pass
            out.append((str(p.relative_to(ROOT)), org))
    return out


def page(lang, body, title=None):
    langs = "".join(
        f'<a href="?lang={code}" aria-current="{"true" if code == lang else "false"}">{html.escape(name)}</a>'
        for code, name in LANGUAGES.items()
    )
    return f"""<!doctype html>
<html lang="{lang}"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title or t(lang, "app_name"))}</title>
<style>{CSS}</style></head><body><div class="wrap">
<header>
  <div><h1>{html.escape(t(lang,'app_name'))}</h1></div>
  <nav class="langbar" aria-label="{html.escape(t(lang,'language'))}">{langs}</nav>
</header>
<p class="tag">{html.escape(t(lang,'tagline'))}</p>
{body}
<div class="ruo"><b>{html.escape(t(lang,'ruo'))}</b>{html.escape(t(lang,'ruo_detail'))}</div>
<footer><span>{html.escape(t(lang,'privacy'))}</span></footer>
</div></body></html>"""


def form(lang, error=None):
    cats = "".join(
        f'<option value="{html.escape(p)}">{html.escape(org)}</option>'
        for p, org in catalogues()
    ) or '<option value="">—</option>'
    modes = ""
    for val, key in (("assembly", "mode_assembly"), ("amplicon", "mode_amplicon"),
                     ("clinical", "mode_clinical")):
        checked = " checked" if val == "clinical" else ""
        modes += (f'<label class="radio"><input type="radio" name="mode" '
                  f'value="{val}"{checked}><span><b>{html.escape(t(lang,key))}</b></span></label>')
    err = f'<div class="err">{html.escape(error)}</div>' if error else ""
    # A server reachable from the network must not take a filesystem path: that
    # is arbitrary file read on the host. Typing-by-path stays available only
    # when the server is bound to loopback, where the path is the user's own.
    disabled = "" if ARGS.allow_path else " disabled"
    path_note = "" if ARGS.allow_path else (
        f'<p class="hint">{html.escape(t(lang, "path_disabled"))}</p>')
    return f"""{err}
<form method="post" action="/run?lang={lang}">
  <div class="card">
    <div class="step">{html.escape(t(lang,'step_input'))}</div>
    <label for="path">{html.escape(t(lang,'input_hint'))}</label>
    <input type="text" id="path" name="path" placeholder="/path/to/sample.fastq.gz"
           required{disabled}>{path_note}
    <label>{html.escape(t(lang,'input_mode'))}</label>
    <div class="radios">{modes}</div>
    <p class="hint">{html.escape(t(lang,'mode_help'))}</p>
  </div>
  <div class="card">
    <div class="step">{html.escape(t(lang,'step_catalogue'))}</div>
    <label for="cat">{html.escape(t(lang,'catalogue_label'))}</label>
    <select id="cat" name="catalogue">{cats}</select>
  </div>
  <button type="submit">{html.escape(t(lang,'run'))}</button>
</form>"""


# Every grade label the engine can emit (see `Grade::label` in
# src/typing/catalogue.rs) mapped to its translation key and pill style.
# `desktop/test_i18n.py` reads that Rust source and fails if any label is
# missing here — a grade with no mapping falls through to the raw English
# string, which is how "Uncatalogued" shipped untranslated in all four
# languages without anyone noticing.
GRADE_KEY = {
    "Assoc w/ R": ("grade_assoc_r", "p-r"),
    "Assoc w/ R - interim": ("grade_assoc_r_interim", "p-r"),
    "Uncertain significance": ("grade_uncertain", "p-u"),
    "Not assoc w/ R": ("grade_not_assoc_r", "p-n"),
    "Not assoc w/ R - interim": ("grade_not_assoc_r_interim", "p-n"),
    # Assigned at run time to a change no rule covers. Neutral styling: it is
    # not a finding of resistance, and equally not a finding of susceptibility.
    "Uncatalogued": ("grade_uncatalogued", "p-n"),
}


def render_report(lang, row, catalogue, engine):
    drugs = [d for d in (row.get("resistant_drugs") or "").split(";") if d and d != "-"]
    calls = [c for c in (row.get("resistance_calls") or "").split(";") if c and c != "-"]
    na = [m for m in (row.get("not_assessed") or "").split(";") if m and m != "-"]
    lineage = row.get("lineage") or "-"

    if drugs:
        drug_html = "".join(f'<span class="drug">{html.escape(d)}</span>' for d in drugs)
    else:
        drug_html = (f'<span class="pill p-ok">{html.escape(t(lang,"no_resistance"))}</span>')

    assoc, review = [], []
    for c in calls:
        name, _, grade = c.partition("(")
        grade = grade.rstrip(")")
        gk, cls = GRADE_KEY.get(grade, (None, "p-n"))
        label = t(lang, gk) if gk else grade
        gene, _, change = name.partition("_")
        rowhtml = (f"<tr><td>{html.escape(gene)}</td><td>{html.escape(change or name)}</td>"
                   f'<td><span class="pill {cls}">{html.escape(label)}</span></td></tr>')
        (review if grade == "Uncatalogued" else assoc).append(rowhtml)

    def table(rows):
        return (f"<table><thead><tr><th>{html.escape(t(lang,'gene'))}</th>"
                f"<th>{html.escape(t(lang,'change'))}</th>"
                f"<th>{html.escape(t(lang,'grade'))}</th></tr></thead>"
                f"<tbody>{''.join(rows)}</tbody></table>")

    parts = [f'<div class="card"><div class="step">{html.escape(t(lang,"results"))}</div>',
             f"<h2>{html.escape(t(lang,'predicted_resistance'))}</h2>", drug_html]
    if assoc:
        parts += [f"<h2>{html.escape(t(lang,'determinants'))}</h2>", table(assoc)]
    if na:
        parts += [f"<h2>{html.escape(t(lang,'not_assessed'))}</h2>",
                  "".join(f'<span class="na">{html.escape(m)}</span>' for m in na),
                  f'<p class="hint">{html.escape(t(lang,"not_assessed_help"))}</p>']
    if lineage and lineage != "-":
        parts += [f"<h2>{html.escape(t(lang,'lineage'))}</h2>",
                  f'<span class="pill p-n">{html.escape(lineage)}</span>']
    if review:
        parts += [f"<h2>{html.escape(t(lang,'uncatalogued'))}</h2>",
                  f'<p class="hint">{html.escape(t(lang,"uncatalogued_help"))}</p>',
                  table(review)]
    parts.append(f'<footer><span>'
                 f'{html.escape(t(lang,"version_stamp",cat=os.path.basename(catalogue),engine=engine))}'
                 f"</span></footer></div>")
    parts.append(f'<form method="get" action="/"><input type="hidden" name="lang" value="{lang}">'
                 f'<button type="submit">&larr; {html.escape(t(lang,"step_input"))}</button></form>')
    return "".join(parts)


def indices():
    """Searchable Dragon indices, from --index-dir. Each is a directory
    containing fm_index.bin; its name is what the user picks."""
    out = []
    for d in ARGS.index_dir:
        p = Path(d)
        if (p / "fm_index.bin").exists():
            out.append((str(p), p.name))
        elif p.is_dir():
            for sub in sorted(p.iterdir()):
                if (sub / "fm_index.bin").exists():
                    out.append((str(sub), sub.name))
    return out


def nav(lang, current):
    items = [("/", "nav_type"), ("/search", "nav_search")]
    return '<nav class="nav">' + "".join(
        f'<a href="{href}?lang={lang}" aria-current="{"page" if href == current else "false"}">'
        f"{html.escape(t(lang, key))}</a>" for href, key in items
    ) + "</nav>"


def search_form(lang, seq="", error=None):
    idx = "".join(f'<option value="{html.escape(p)}">{html.escape(n)}</option>'
                  for p, n in indices()) or '<option value="">—</option>'
    err = f'<div class="err">{html.escape(error)}</div>' if error else ""
    return f"""{err}
<form method="post" action="/search?lang={lang}">
  <div class="card">
    <div class="step">{html.escape(t(lang,'search_title'))}</div>
    <label for="seq">{html.escape(t(lang,'search_hint'))}</label>
    <textarea id="seq" name="seq" spellcheck="false"
      placeholder="ATGACCGAT…">{html.escape(seq)}</textarea>
    <label for="idx">{html.escape(t(lang,'search_index'))}</label>
    <select id="idx" name="index">{idx}</select>
  </div>
  <button type="submit">{html.escape(t(lang,'search_run'))}</button>
</form>"""


def clean_sequence(raw):
    """Accept FASTA or bare sequence; return (name, residues)."""
    name, buf = "query", []
    for line in raw.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0] or "query"
            continue
        buf.append("".join(c for c in line if c.isalpha() or c == "-"))
    return name, "".join(buf).upper().replace("-", "")


def genome_meta(targets):
    """Collection-level facts for the hit genomes, looked up — never realigned.

    This is what a surveillance index can do that BLAST cannot: the collection
    already knows each genome's species and which resistance genes it carries,
    so the hit table can say so without a second pass over the sequence.
    Silently returns nothing when the metadata is not present, because the
    search itself must not depend on it.
    """
    if not ARGS.metadata or not targets:
        return {}
    try:
        import pyarrow.parquet as pq
    except ImportError:
        return {}
    meta = {}
    base = Path(ARGS.metadata)
    want = set(targets)
    asm = base / "assembly.parquet"
    if asm.exists():
        try:
            pf = pq.ParquetFile(asm)
            for b in pf.iter_batches(batch_size=200_000,
                                     columns=["sample_accession", "sylph_species"]):
                d = b.to_pydict()
                for acc, sp in zip(d["sample_accession"], d["sylph_species"]):
                    if acc in want and sp:
                        meta.setdefault(acc, {})["species"] = sp
                if len(meta) >= len(want):
                    break
        except Exception:
            pass
    amr = base / "amrfinderplus.parquet"
    if amr.exists():
        try:
            pf = pq.ParquetFile(amr)
            carried = {}
            for b in pf.iter_batches(batch_size=200_000,
                                     columns=["Name", "Gene symbol"]):
                d = b.to_pydict()
                for n, g in zip(d["Name"], d["Gene symbol"]):
                    if n in want and g:
                        carried.setdefault(n, set()).add(g)
            for n, gs in carried.items():
                top = sorted(gs)[:6]
                meta.setdefault(n, {})["amr"] = ", ".join(top) + ("…" if len(gs) > 6 else "")
        except Exception:
            pass
    return meta


def run_search(seq_text, index_dir):
    name, seq = clean_sequence(seq_text)
    if not seq:
        raise RuntimeError("EMPTY")
    if len(seq) > ARGS.max_query:
        raise RuntimeError("TOOLONG")
    with tempfile.TemporaryDirectory() as tmp:
        q = os.path.join(tmp, "q.fa")
        with open(q, "w") as fh:
            fh.write(f">{name}\n{seq}\n")
        out = os.path.join(tmp, "hits.tsv")
        cmd = [ARGS.dragon, "search", "-i", index_dir, "-q", q, "-o", out,
               "-f", "blast7", "-j", "4", "--max-target-seqs", "50",
               "--min-identity", "0.0", "--min-query-coverage", "0.0"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=ARGS.timeout)
        if r.returncode != 0:
            raise RuntimeError((r.stderr or r.stdout)[-900:])
        hits = parse_blast7(open(out).read() if os.path.exists(out) else "")
    for h in hits:
        h["qcov"] = 100.0 * (h["qend"] - h["qstart"]) / max(len(seq), 1)
    return name, seq, hits


_FEATURE_CACHE = {}


def features_for(index_dir):
    """Annotation that sits beside an index, if the collection has it.

    Convention: `<index>/features.jsonl`, built by
    scripts/build_annotation_index.py from the assemblies' GFF. Absent for a
    collection indexed from unannotated sequence, which is why the product
    column only appears when there is something to put in it.
    """
    if index_dir in _FEATURE_CACHE:
        return _FEATURE_CACHE[index_dir]
    path = Path(index_dir) / "features.jsonl"
    feats = load_features(str(path)) if path.exists() else {}
    _FEATURE_CACHE[index_dir] = feats
    return feats


def render_search(lang, name, seq, hits, index_name, index_dir=None):
    if not hits:
        return (f'<div class="card"><div class="step">'
                f'{html.escape(t(lang,"search_results"))}</div>'
                f'<span class="pill p-n">{html.escape(t(lang,"search_none"))}</span></div>')
    meta = genome_meta([h["target"] for h in hits[:25]])
    feats = features_for(index_dir) if index_dir else {}
    if feats:
        annotate_hits(hits, feats)
    parts = [f'<div class="card"><div class="step">'
             f'{html.escape(t(lang,"search_results"))} — {len(hits)}</div>',
             f'<p class="hint"><code>{html.escape(name)}</code> · {len(seq)} bp · '
             f'{html.escape(index_name)}</p>',
             f"<h2>{html.escape(t(lang,'search_overview'))}</h2>",
             overview_svg(len(seq), hits),
             f"<h2>{html.escape(t(lang,'search_results'))}</h2>",
             hits_table(hits[:50], t, lang, meta)]
    if feats:
        parts.append(f'<p class="hint">{html.escape(t(lang,"search_annot_note"))}</p>')
    if meta:
        parts.append(f'<p class="hint">{html.escape(t(lang,"search_meta_note"))}</p>')
    parts.append("</div>")
    return "".join(parts)


def run_dragon(path, catalogue, mode):
    """Index the input and type it. Returns (row_dict, engine_version)."""
    dragon = ARGS.dragon
    if not os.path.exists(path):
        raise RuntimeError(f"file not found: {path}")
    ver = subprocess.run([dragon, "--version"], capture_output=True, text=True)
    engine = (ver.stdout or ver.stderr or "dragon").strip().split("\n")[0]
    with tempfile.TemporaryDirectory() as tmp:
        gdir = os.path.join(tmp, "g")
        os.makedirs(gdir)
        os.symlink(os.path.abspath(path), os.path.join(gdir, os.path.basename(path)))
        idx = os.path.join(tmp, "idx")
        cmd = [dragon, "index", "-i", gdir, "-o", idx, "-j", "4", "--input-mode", mode]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError((r.stderr or r.stdout)[-900:])
        out = os.path.join(tmp, "r")
        cmd = [dragon, "type", "-i", idx, "-c", str(ROOT / catalogue), "-o", out,
               "-j", "4", "--max-target-seqs", "0",
               "--min-identity", "0.85", "--min-query-coverage", "0.6"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError((r.stderr or r.stdout)[-900:])
        tsv = out + ".typing.tsv"
        lines = open(tsv).read().strip().split("\n")
        if len(lines) < 2:
            raise RuntimeError("no genome was typed from this input")
        hdr = lines[0].split("\t")
        return dict(zip(hdr, lines[1].split("\t"))), engine


class Handler(http.server.BaseHTTPRequestHandler):
    def _send(self, body, code=200):
        data = body.encode()
        self.send_response(code)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _authorised(self, qs):
        """Token check. Only meaningful when bound off-loopback; see main()."""
        if not ARGS.token:
            return True
        given = (qs.get("token") or [""])[0]
        hdr = self.headers.get("Authorization", "")
        if hdr.startswith("Bearer "):
            given = hdr[7:]
        # Constant-time compare: a timing-distinguishable check on a shared
        # secret is worth avoiding even on a small deployment.
        import hmac
        return hmac.compare_digest(given, ARGS.token)

    def _lang(self, qs):
        l = (qs.get("lang") or [DEFAULT])[0]
        return l if l in LANGUAGES else DEFAULT

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        qs = urllib.parse.parse_qs(u.query)
        lang = self._lang(qs)
        if not self._authorised(qs):
            self._send(page(lang, '<div class="err">403</div>'), 403)
            return
        if u.path in ("/", "/index.html"):
            self._send(page(lang, nav(lang, "/") + form(lang)))
        elif u.path == "/search":
            self._send(page(lang, nav(lang, "/search") + search_form(lang)))
        elif u.path == "/healthz":
            self._send("ok")
        else:
            self._send(page(lang, '<div class="err">404</div>'), 404)

    def do_POST(self):
        u = urllib.parse.urlparse(self.path)
        qs = urllib.parse.parse_qs(u.query)
        lang = self._lang(qs)
        if not self._authorised(qs):
            self._send(page(lang, '<div class="err">403</div>'), 403)
            return
        n = int(self.headers.get("Content-Length") or 0)
        if n > ARGS.max_body:
            self._send(page(lang, '<div class="err">413</div>'), 413)
            return
        f = urllib.parse.parse_qs(self.rfile.read(n).decode())

        if u.path == "/search":
            seq = (f.get("seq") or [""])[0]
            idx = (f.get("index") or [""])[0]
            try:
                name, cleaned, hits = run_search(seq, idx)
                body = nav(lang, "/search") + render_search(
                    lang, name, cleaned, hits, os.path.basename(idx), idx)
                self._send(page(lang, body))
            except RuntimeError as e:
                key = {"EMPTY": "search_seq_required",
                       "TOOLONG": "search_too_long"}.get(str(e))
                msg = t(lang, key) if key else str(e)
                self._send(page(lang, nav(lang, "/search")
                                + search_form(lang, seq, msg)), 400)
            except Exception as e:
                self._send(page(lang, nav(lang, "/search")
                                + search_form(lang, seq, str(e))), 500)
            return

        path = (f.get("path") or [""])[0].strip()
        cat = (f.get("catalogue") or [""])[0]
        mode = (f.get("mode") or ["clinical"])[0]
        try:
            if not ARGS.allow_path:
                raise RuntimeError(t(lang, "path_disabled"))
            row, engine = run_dragon(path, cat, mode)
            self._send(page(lang, nav(lang, "/")
                            + render_report(lang, row, cat, engine)))
        except Exception as e:  # surfaced to the user, not swallowed
            body = (f'<div class="err"><b>{html.escape(t(lang,"error"))}</b>'
                    f"<pre>{html.escape(str(e))}</pre></div>" + form(lang))
            self._send(page(lang, nav(lang, "/") + body), 500)

    def log_message(self, *a):
        pass


def main():
    global ARGS
    ap = argparse.ArgumentParser(
        description="Thundera web interface. Binds to loopback unless told "
                    "otherwise; off-loopback requires a token.")
    ap.add_argument("--port", type=int, default=8750)
    ap.add_argument("--host", default="127.0.0.1",
                    help="bind address. Anything other than loopback exposes "
                         "this to the network and REQUIRES --token.")
    ap.add_argument("--token", default=os.environ.get("THUNDERA_TOKEN", ""),
                    help="shared secret required on every request "
                         "(?token=… or an Authorization: Bearer header). "
                         "Also read from $THUNDERA_TOKEN so it need not appear "
                         "in the process list.")
    ap.add_argument("--dragon", default=str(ROOT / "target/release/dragon"))
    ap.add_argument("--index-dir", action="append", default=[],
                    help="directory holding a Dragon index, or a directory of "
                         "them. Repeatable. These are what 'Search sequences' "
                         "offers.")
    ap.add_argument("--metadata",
                    help="directory with the collection's parquet metadata "
                         "(assembly.parquet, amrfinderplus.parquet). Used to "
                         "annotate hits by LOOKUP, never by realigning.")
    ap.add_argument("--max-query", type=int, default=50_000,
                    help="longest query sequence accepted, in bases")
    ap.add_argument("--max-body", type=int, default=2_000_000,
                    help="largest request body accepted, in bytes")
    ap.add_argument("--timeout", type=int, default=300,
                    help="seconds before a search is abandoned")
    ARGS = ap.parse_args()

    loopback = ARGS.host in ("127.0.0.1", "::1", "localhost")
    # Typing-by-path reads a file the server can see. That is the user's own
    # file on a loopback bind, and an arbitrary file on the host otherwise.
    ARGS.allow_path = loopback
    if not loopback and not ARGS.token:
        sys.exit(
            "refusing to bind to a network address without --token.\n"
            "This server runs Dragon subprocesses on request; unauthenticated "
            "network exposure is not something to do by accident.\n"
            "Set --token or $THUNDERA_TOKEN, and put it behind TLS."
        )
    cats, idxs = catalogues(), indices()
    print(f"Thundera — {len(cats)} catalogues, {len(idxs)} searchable indices, "
          f"languages: {', '.join(LANGUAGES)}")
    print(f"  engine:   {ARGS.dragon}")
    print(f"  metadata: {ARGS.metadata or '(none — hits will not be annotated)'}")
    print(f"  bind:     {ARGS.host}:{ARGS.port}"
          f"{'' if loopback else '  [NETWORK-EXPOSED, token required]'}")
    print(f"  typing by file path: {'enabled' if ARGS.allow_path else 'DISABLED (not loopback)'}")
    print(f"  open:     http://{ARGS.host}:{ARGS.port}/")
    with socketserver.ThreadingTCPServer((ARGS.host, ARGS.port), Handler) as srv:
        srv.allow_reuse_address = True
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            print("\nstopped")


if __name__ == "__main__":
    main()
