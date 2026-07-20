#!/usr/bin/env python3
"""Build the divergence series used by the sensitivity benchmark.

Draws N source genomes, excises one query of a fixed length from each, and
writes one FASTA per requested divergence level, plus the concatenated source
genomes that minimap2 and blastn are scored against as an oracle ceiling.

Mutation model matches what the manuscript describes: substitutions dominate,
with a minority of short indels. Substitutions are placed uniformly at random,
which breaks k-mer runs more aggressively than natural sequence evolution does
— the manuscript reports this as a deliberate worst case for seed-based recall,
so the model must not be quietly softened here.

Seeded, so a replicate index reproduces exactly the same query set.
"""

import argparse
import gzip
import random
from pathlib import Path

ALT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}


def read_fasta(path):
    """Yield (name, seq) from a FASTA, transparently handling gzip."""
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.upper())
    if name is not None:
        yield name, "".join(buf)


def mutate(seq, divergence, rng, sub=0.70, ins=0.20, dele=0.10):
    """Apply `divergence` (fraction of positions) as sub/ins/del events.

    Returns (mutated, stats). `stats` records the events actually applied so
    the caller can report achieved identity: with 30% of events being indels,
    a nominal "15% divergence" is NOT 85% identity, and the benchmark should
    state what it really produced rather than let the label stand unexamined.
    """
    stats = {"sub": 0, "ins": 0, "del": 0, "n_events": 0}
    if divergence <= 0:
        return seq, stats
    s = list(seq)
    n_events = int(len(s) * divergence)
    stats["n_events"] = n_events
    for _ in range(n_events):
        r = rng.random()
        pos = rng.randrange(len(s))
        if r < sub:
            b = s[pos]
            if b in ALT:
                s[pos] = rng.choice(ALT[b])
                stats["sub"] += 1
        elif r < sub + ins:
            s.insert(pos, rng.choice("ACGT"))
            stats["ins"] += 1
        elif len(s) > 1:
            del s[pos]
            stats["del"] += 1
    return "".join(s), stats


def write_fasta(path, records, width=80):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True,
                    help="directory of assembly FASTAs (.fa/.fna/.fasta[.gz])")
    ap.add_argument("--n-source", type=int, default=100)
    ap.add_argument("--length", type=int, default=1000)
    ap.add_argument("--divergences", default="0,1,3,5,10,15",
                    help="comma-separated percentages")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    files = sorted(p for p in Path(args.genomes).iterdir()
                   if p.suffix in {".fa", ".fna", ".fasta"}
                   or p.name.endswith((".fa.gz", ".fna.gz", ".fasta.gz")))
    if len(files) < args.n_source:
        raise SystemExit(f"need {args.n_source} genomes, found {len(files)} "
                         f"in {args.genomes}")
    picked = rng.sample(files, args.n_source)

    sources, queries = [], []
    for path in picked:
        # Longest contig, so a query of the requested length always fits and is
        # not drawn from a short unplaced fragment.
        contigs = sorted(read_fasta(path), key=lambda kv: len(kv[1]), reverse=True)
        if not contigs:
            continue
        cname, cseq = contigs[0]
        if len(cseq) < args.length:
            continue
        start = rng.randrange(0, len(cseq) - args.length)
        gid = path.name.split(".")[0]
        queries.append((f"{gid}|{cname}|{start}", cseq[start:start + args.length]))
        sources.append((gid, cseq))

    if len(queries) < args.n_source:
        print(f"warning: {len(queries)}/{args.n_source} genomes yielded a query")

    # The oracle set: what minimap2 and blastn are scored against, since they
    # cannot index the full catalogue.
    write_fasta(out / "source_genomes.fa", sources)

    print(f"{'level':>7}{'queries':>9}{'subs/kb':>10}{'indels/kb':>11}"
          f"{'achieved id%':>14}")
    for d in [float(x) for x in args.divergences.split(",")]:
        recs, agg = [], {"sub": 0, "ins": 0, "del": 0, "bp": 0}
        for name, seq in queries:
            mut, st = mutate(seq, d / 100.0, rng)
            recs.append((f"{name}|div{d:g}", mut))
            agg["bp"] += len(seq)
            for k in ("sub", "ins", "del"):
                agg[k] += st[k]
        write_fasta(out / f"div{d:g}.fa", recs)
        kb = agg["bp"] / 1000 or 1
        # Achieved identity counts substitutions only; indels are reported
        # separately because they change length rather than identity per base.
        ident = 100 * (1 - agg["sub"] / max(agg["bp"], 1))
        print(f"{d:>6g}%{len(recs):>9}{agg['sub']/kb:>10.1f}"
              f"{(agg['ins']+agg['del'])/kb:>11.1f}{ident:>14.2f}")

    print(f"wrote {len(queries)} queries per level to {out} (seed={args.seed})")


if __name__ == "__main__":
    main()
