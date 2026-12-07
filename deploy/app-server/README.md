# Running the Thundera interface on a small AWS instance

The aim is a small, cheap, self-contained application server: it serves the
interface, holds the indices on its own disk, and has nothing to do with the
institutional HPC. The HPC builds indices; this machine only answers queries.

## Why not read the index straight from S3

`dragon search-zarr` reads a Zarr store over `s3://` and returns **containment**
— which genomes contain the query's k-mers. That is genuinely cloud-native and
costs no local disk. But full BLAST-style alignment needs `/paths` and is
currently local-store only, so a server that must return identity, bit scores
and alignment coordinates needs the binary index on its own disk.

So S3 is the **distribution** channel (indices are published there and synced
down once) rather than the query path. That also keeps the steady-state cost at
EBS storage rather than per-request S3 GETs.

## Sizing

Measured, from the five species indices built on the HPC:

| collection | genomes | index |
|---|---|---|
| *Escherichia coli* | 116 | 782 MB |
| *Pseudomonas aeruginosa* | 114 | 873 MB |
| *Klebsiella pneumoniae* | 105 | 542 MB |
| *Acinetobacter baumannii* | 109 | 507 MB |
| *Staphylococcus aureus* | 106 | 219 MB |
| **total** | **550** | **≈2.9 GB** |

Plus ~5.7 M annotation features (`features.jsonl`), ≈1.5 GB uncompressed.

**A `t4g.medium` (2 vCPU ARM, 4 GB RAM) with a 30 GB gp3 volume is enough** for
these, at roughly US$12–15/month on-demand, less reserved. Dragon mmaps the
index, so resident memory tracks the part of the index a query actually
touches, not its total size.

**What will NOT fit:** the 10,584-genome *M. tuberculosis* index is 79 GB on
disk and was measured at **93.6 GB peak RSS** during a full typing pass. That
belongs on the HPC, not here. Serving it from a small instance is not a tuning
problem.

## What it does not do

No patient data is stored. The interface takes a pasted sequence, runs it, and
returns a page; nothing is written to disk beyond a temporary file for the
duration of the query. Typing by filesystem path is refused automatically
whenever the bind address is not loopback, because on a networked server that
field would be arbitrary file read on the host.

## Deployment

`provision.sh` is written to be read before it is run. It does not create AWS
resources — launching an instance costs money and is a decision with a bill
attached, so it stays yours. Run it **on** an instance you have launched:

```bash
# on the instance, as a user with sudo
curl -O https://.../provision.sh     # or scp it across
sudo bash provision.sh --domain thundera.example.org --email you@example.org
```

It installs the service, fetches the indices from S3, sets up a systemd unit
and an nginx reverse proxy with a Let's Encrypt certificate, and generates a
token. See `provision.sh` for exactly what it touches.

## Security posture

- The app **refuses to bind** to a network address without `--token`.
- The token is compared with `hmac.compare_digest` and passed via
  `$THUNDERA_TOKEN`, so it is not in the process list.
- nginx terminates TLS; the app itself listens only on `127.0.0.1:8750`, so the
  token is never sent in clear and the app is not directly reachable.
- The systemd unit runs as a dedicated unprivileged user with
  `ProtectSystem=strict`, `PrivateTmp`, and a read-only index directory.
- Request body and query length are capped, and queries time out.

**This is not an authentication system.** A single shared token is right for a
small internal deployment and wrong for public or multi-user use. If this ever
serves patient data or more than a handful of trusted people, it needs real
accounts, audit logging, and an information-governance review — none of which
this is.
