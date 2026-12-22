#!/usr/bin/env python3
"""Thundera desktop app — prototype.

A zero-dependency local application: run it, a browser opens, you drop in an
assembly (or reads directory), pick a catalogue, and get a clean report — no
command line. Data never leaves the machine (a local HTTP server on
127.0.0.1), which is the deployment clinical labs prefer.

This is the interaction prototype and the seam a Tauri desktop wrapper calls:
the same three steps (index → type → report) the CLI runs, behind a form. To
package as a native desktop app later, a Tauri shell invokes these same
functions; nothing here needs to change.

Run:  python3 desktop/thundera_app.py --dragon /path/to/dragon \\
          --catalogues catalogues/ --report scripts/thundera_report.py
Then open http://127.0.0.1:8765
"""
import argparse
import http.server
import os
import subprocess
import tempfile
import urllib.parse
import webbrowser
from pathlib import Path

STATE = {}

PAGE = """<!doctype html><meta charset=utf-8><title>Thundera</title>
<style>
body{{font:15px/1.6 -apple-system,Segoe UI,Roboto,sans-serif;max-width:720px;margin:3rem auto;padding:0 1rem;color:#1a1a1a}}
h1{{color:#2a5}}.card{{border:1px solid #e2e2e2;border-radius:10px;padding:1.2rem;margin:1rem 0}}
label{{display:block;font-weight:600;margin:.6rem 0 .2rem}}
input,select,button{{font:inherit;padding:.5rem;border:1px solid #ccc;border-radius:6px;width:100%;box-sizing:border-box}}
button{{background:#2a5;color:#fff;border:0;font-weight:600;cursor:pointer;margin-top:1rem}}
.muted{{color:#777;font-size:.9rem}}
</style>
<h1>Thundera</h1>
<p class=muted>Resistance &amp; lineage typing — pick a genome and a catalogue, get a report. Nothing leaves this computer.</p>
<div class=card>
<form method=post action=/run enctype=application/x-www-form-urlencoded>
  <label>Genome (assembly FASTA, or a directory of reads)</label>
  <input name=path placeholder="/path/to/sample.fa or /path/to/reads_dir" required>
  <label>Catalogue</label>
  <select name=catalogue>{options}</select>
  <label>Input type</label>
  <select name=mode>
    <option value=assembly>Assembly (.fa/.fasta)</option>
    <option value=reads>Reads (.fq/.fastq — abundance-filtered)</option>
  </select>
  <button type=submit>Type and report</button>
</form>
</div>
<p class=muted>Prototype. Research use only.</p>
"""


class Handler(http.server.BaseHTTPRequestHandler):
    def _send(self, body, ctype="text/html"):
        b = body.encode()
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            opts = "".join(f"<option value='{c}'>{Path(c).stem}</option>"
                           for c in STATE["catalogues"])
            self._send(PAGE.format(options=opts))
        else:
            self.send_error(404)

    def do_POST(self):
        if self.path != "/run":
            return self.send_error(404)
        n = int(self.headers.get("Content-Length", 0))
        form = urllib.parse.parse_qs(self.rfile.read(n).decode())
        path = form.get("path", [""])[0]
        catalogue = form.get("catalogue", [""])[0]
        mode = form.get("mode", ["assembly"])[0]
        try:
            html = run_pipeline(path, catalogue, mode)
            self._send(html)
        except Exception as e:  # surface errors in the browser, not the console
            self._send(f"<h1>Thundera</h1><p style='color:#a11'>Error: {e}</p>"
                       f"<p><a href='/'>back</a></p>")

    def log_message(self, *a):
        pass


def run_pipeline(path, catalogue, mode):
    dragon = STATE["dragon"]
    report = STATE["report"]
    work = tempfile.mkdtemp(prefix="thundera_")
    gdir = os.path.join(work, "genomes")
    os.makedirs(gdir, exist_ok=True)

    # Stage input: a single file → copy in; a directory → index it directly.
    if os.path.isdir(path):
        gdir = path
    else:
        os.symlink(os.path.abspath(path), os.path.join(gdir, os.path.basename(path)))

    idx = os.path.join(work, "idx")
    min_ab = "2" if mode == "reads" else "1"
    subprocess.run([dragon, "index", "-i", gdir, "-o", idx, "-j", "4",
                    "--min-abundance", min_ab], check=True, capture_output=True)

    out = os.path.join(work, "result")
    subprocess.run([dragon, "type", "-i", idx, "-c", catalogue, "-o", out,
                    "-j", "4", "--max-target-seqs", "0"],
                   check=True, capture_output=True)

    reps = os.path.join(work, "reports")
    subprocess.run(["python3", report, "--typing", f"{out}.typing.tsv",
                    "--catalogue", catalogue, "--outdir", reps],
                   check=True, capture_output=True)
    # return the first report (single-sample case) or the index
    htmls = [f for f in os.listdir(reps) if f.endswith(".html") and f != "index.html"]
    target = htmls[0] if htmls else "index.html"
    return open(os.path.join(reps, target)).read()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dragon", required=True)
    ap.add_argument("--catalogues", required=True, help="directory of .toml catalogues")
    ap.add_argument("--report", required=True, help="path to thundera_report.py")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-open", action="store_true")
    args = ap.parse_args()

    STATE["dragon"] = args.dragon
    STATE["report"] = args.report
    STATE["catalogues"] = sorted(str(p) for p in Path(args.catalogues).glob("*.toml"))
    if not STATE["catalogues"]:
        raise SystemExit(f"no .toml catalogues in {args.catalogues}")

    url = f"http://127.0.0.1:{args.port}"
    print(f"Thundera desktop prototype → {url}  ({len(STATE['catalogues'])} catalogues)")
    if not args.no_open:
        try:
            webbrowser.open(url)
        except Exception:
            pass
    http.server.HTTPServer(("127.0.0.1", args.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
