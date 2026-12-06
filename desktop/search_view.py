"""BLAST-style rendering of Dragon search results.

Anyone who has used BLAST reads its output without being taught, so the layout
follows it deliberately: a graphical overview of where hits fall on the query,
then a ranked table, then the alignments. Three places where it improves on
BLAST rather than copying it:

  * The overview is real SVG rather than a bitmap, so it stays sharp, prints,
    and the bars carry titles — a reader can hover a bar instead of counting
    pixels against the ruler.
  * Score is encoded by colour AND by vertical order AND printed in the table,
    so nothing depends on distinguishing shades.
  * Hit rows carry what Dragon knows about the genome WITHOUT realigning —
    species, and AMR gene carriage where the collection has it. BLAST cannot do
    that because it has no collection-level metadata; for a surveillance index
    this is the point.

The E-value and bit score come from `src/io/blast.rs`, which re-scores each
alignment under the standard BLASTN Karlin-Altschul model, so they are
comparable to what blastn would report rather than being a Dragon-only number.
"""

import html

# Score bands, following BLAST's convention so the colours mean what a BLAST
# user already expects. Thresholds are bit scores.
BANDS = [
    (200, "#1a4f8a", "≥200"),
    (80, "#2e7d32", "80–200"),
    (50, "#8a6d1a", "50–80"),
    (40, "#9a4a16", "40–50"),
    (0, "#8c2b2b", "<40"),
]


def band(bits):
    for lo, colour, label in BANDS:
        if bits >= lo:
            return colour, label
    return BANDS[-1][1], BANDS[-1][2]


def overview_svg(query_len, hits, width=700, lang_labels=None):
    """BLAST's 'distribution of hits on the query' panel, as SVG.

    Each hit is a bar spanning the part of the QUERY it covers, so a reader can
    see at a glance whether hits tile the query or cluster in one domain —
    which is the question that panel exists to answer.
    """
    if not hits:
        return ""
    rows = min(len(hits), 60)
    row_h, top, left = 11, 54, 8
    height = top + rows * row_h + 26
    inner = width - left * 2
    scale = inner / max(query_len, 1)

    parts = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" '
        f'role="img" aria-label="Distribution of hits on the query" '
        f'style="max-width:{width}px">'
    ]
    # Query ruler
    parts.append(f'<rect x="{left}" y="20" width="{inner}" height="9" rx="2" '
                 f'fill="var(--n-bg)" stroke="var(--line)"/>')
    ticks = 5
    for i in range(ticks + 1):
        x = left + inner * i / ticks
        pos = int(query_len * i / ticks)
        parts.append(f'<line x1="{x:.1f}" y1="29" x2="{x:.1f}" y2="34" stroke="var(--muted)"/>')
        anchor = "start" if i == 0 else ("end" if i == ticks else "middle")
        parts.append(f'<text x="{x:.1f}" y="45" font-size="10" fill="var(--muted)" '
                     f'text-anchor="{anchor}">{pos}</text>')
    parts.append(f'<text x="{left}" y="13" font-size="11" fill="var(--muted)">'
                 f'query 1–{query_len} bp</text>')

    for i, h in enumerate(hits[:rows]):
        x = left + h["qstart"] * scale
        w = max(2.0, (h["qend"] - h["qstart"]) * scale)
        y = top + i * row_h
        colour, _ = band(h["bits"])
        title = (f'{h["target"]} · {h["pident"]:.1f}% id · '
                 f'{h["bits"]:.0f} bits · E={h["evalue"]:.1e}')
        parts.append(
            f'<rect x="{x:.1f}" y="{y}" width="{w:.1f}" height="7" rx="2" '
            f'fill="{colour}"><title>{html.escape(title)}</title></rect>'
        )
    parts.append("</svg>")

    # Legend: colour plus its numeric band, never colour alone.
    leg = "".join(
        f'<span style="display:inline-flex;align-items:center;gap:5px;margin-right:12px">'
        f'<span style="width:11px;height:11px;border-radius:2px;background:{c};'
        f'display:inline-block"></span>'
        f'<span style="font-size:12px;color:var(--muted)">{lbl} bits</span></span>'
        for _lo, c, lbl in BANDS
    )
    return "".join(parts) + f'<div style="margin-top:8px">{leg}</div>'


def annotate_hits(hits, features):
    """Name each hit from the collection's own annotation.

    `features` is the JSONL built by scripts/build_annotation_index.py, grouped
    by genome and sorted by start. A hit at contig:start-stop is resolved by
    bisection into the overlapping feature — no realignment, because the
    collection was indexed from annotated assemblies and already knows what
    lives where.

    A hit may overlap several features (a CDS inside an operon, a gene and its
    CDS record). The one with the greatest overlap wins, which is what a reader
    means by "what did I hit".
    """
    import bisect
    for h in hits:
        rows = features.get(h["target"])
        if not rows:
            continue
        lo, hi = min(h["sstart"], h["send"]), max(h["sstart"], h["send"])
        starts = [r["start"] for r in rows]
        i = bisect.bisect_right(starts, hi)
        best, best_ov = None, 0
        # Walk back over features that could still overlap. Features are short
        # relative to a genome, so this stays a handful of steps.
        for r in reversed(rows[:i]):
            if r["end"] < lo - 50_000:
                break
            ov = min(hi, r["end"]) - max(lo, r["start"])
            if ov > best_ov:
                best, best_ov = r, ov
        if best:
            h["feature"] = best
            h["feature_overlap"] = best_ov
    return hits


def load_features(path):
    """Load a features JSONL into {genome: [rows sorted by start]}."""
    import json
    from collections import defaultdict
    out = defaultdict(list)
    try:
        with open(path) as fh:
            for line in fh:
                r = json.loads(line)
                out[r["genome"]].append(r)
    except OSError:
        return {}
    for v in out.values():
        v.sort(key=lambda r: r["start"])
    return dict(out)


def hits_table(hits, t, lang, meta=None):
    """Ranked hit table. `meta` maps genome -> dict of collection-level facts
    (species, AMR carriage) that are LOOKED UP, never realigned."""
    # Only show the product column when the collection actually carries
    # annotation; an always-present empty column would imply we failed to find
    # something rather than that we never had it.
    annotated = any(h.get("feature") for h in hits)
    cols = ["hit_genome", "hit_species"]
    if annotated:
        cols.append("hit_product")
    cols += ["hit_identity", "hit_cover", "hit_bits", "hit_evalue", "hit_span"]
    head = "".join(f"<th>{html.escape(t(lang, k))}</th>" for k in cols)
    rows = []
    for h in hits:
        colour, _ = band(h["bits"])
        m = (meta or {}).get(h["target"], {})
        sp = m.get("species") or "—"
        amr = m.get("amr") or ""
        amr_html = (f'<div style="font-size:12px;color:var(--muted);margin-top:2px">'
                    f'{html.escape(amr)}</div>') if amr else ""
        prod_html = ""
        if annotated:
            feat = h.get("feature")
            if feat:
                gene = feat.get("gene") or feat.get("locus") or ""
                prod = feat.get("product") or ""
                prod_html = (
                    f"<td><b>{html.escape(gene)}</b>"
                    f'<div style="font-size:12px;color:var(--muted)">'
                    f"{html.escape(prod)}</div></td>"
                )
            else:
                prod_html = f'<td><span class="pill p-n">{html.escape(t(lang, "hit_intergenic"))}</span></td>'
        rows.append(
            "<tr>"
            f'<td><code>{html.escape(h["target"])}</code>{amr_html}</td>'
            f"<td><i>{html.escape(sp)}</i></td>"
            f"{prod_html}"
            f'<td>{h["pident"]:.1f}%</td>'
            f'<td>{h["qcov"]:.0f}%</td>'
            f'<td><b style="color:{colour}">{h["bits"]:.0f}</b></td>'
            f'<td>{h["evalue"]:.1e}</td>'
            f'<td><code>{h["sstart"]}–{h["send"]}</code></td>'
            "</tr>"
        )
    return (f"<table><thead><tr>{head}</tr></thead>"
            f"<tbody>{''.join(rows)}</tbody></table>")


def parse_blast7(text):
    """Parse `dragon search -f blast7` into hit dicts.

    Columns are blastn outfmt 6/7: qseqid sseqid pident length mismatch gapopen
    qstart qend sstart send evalue bitscore.
    """
    hits = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12:
            continue
        try:
            hits.append({
                "query": f[0], "target": f[1], "pident": float(f[2]),
                "length": int(f[3]), "mismatch": int(f[4]), "gapopen": int(f[5]),
                "qstart": int(f[6]) - 1, "qend": int(f[7]),
                "sstart": int(f[8]), "send": int(f[9]),
                "evalue": float(f[10]), "bits": float(f[11]),
            })
        except ValueError:
            continue
    hits.sort(key=lambda h: -h["bits"])
    return hits
