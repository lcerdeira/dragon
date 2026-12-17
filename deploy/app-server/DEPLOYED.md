# The running instance

Live as of 17 December 2026. Identifiers that are secrets or that would widen
the attack surface — the admin address allowed through SSH, the token, the
instance's public address — are deliberately **not** in this file. Read them
from AWS and from the instance itself; the commands below show where.

| | |
|---|---|
| Instance | `t3.medium` (2 vCPU, 3 GB usable), tagged `Name=thundera-app` |
| Region | `eu-west-2` — the same region as `s3://dragon-zarr`, so the index sync is free and fast (2.7 GB in 18 s) |
| Disk | 30 GB gp3, **encrypted**, delete-on-termination |
| AMI | Amazon Linux 2023, x86_64 |
| Security group | `thundera-app` |
| IAM role | `thundera-app-read`, read-only, scoped to the `indices/*` prefix |

```bash
# find it, rather than hard-coding what changes
aws ec2 describe-instances --region eu-west-2 \
  --filters Name=tag:Name,Values=thundera-app Name=instance-state-name,Values=running \
  --query 'Reservations[].Instances[].[InstanceId,PublicIpAddress]' --output text
```

**Why x86 and not ARM.** A `t4g.medium` would be ~20% cheaper, but the Dragon
binary is built on the x86 HPC and runs on this instance unmodified. ARM would
mean maintaining a second build for a few dollars a month.

## Cost

About **US$30–35/month** on-demand: ~US$27 for the instance, ~US$2.40 for the
volume, plus egress. A 1-year reserved instance or a Savings Plan roughly
halves the compute. It can also be stopped when idle — the volume survives at
~US$2.40/month, though the public address changes on restart unless an Elastic
IP is attached.

## Security

- **SSH is restricted to a single administrator address**, not open to the
  internet. Another administrator needs their address added to the
  `thundera-app` security group.
- **80/443 are open**, because the service is meant to be reachable.
- **A token is required on every request** — verified: the root path returns
  403 without one and 200 with. It lives in `/etc/thundera.env`, root-only, and
  reaches the unit through `EnvironmentFile`, so it is not in the process list.
- The app binds to `127.0.0.1:8750`; nginx is the only public listener, so the
  app cannot be reached directly and the token never crosses in clear between
  them.
- The unit runs as an unprivileged `thundera` user with `ProtectSystem=strict`,
  `PrivateTmp`, a read-only index directory and a 2.5 GB memory cap.
- Typing by filesystem path **disables itself** because the bind is not
  loopback. On a networked server that field would be arbitrary file read.
- S3 is read through the IAM role above, not long-lived keys on the box.

### Two things it still needs

1. **TLS.** It is HTTP today, so the token crosses the network in clear. That
   is acceptable only while testing from a known address. Point a DNS name at
   the instance and run `certbot --nginx` before it is used in earnest.
2. **Real authentication.** One shared token suits a handful of trusted people.
   It is not an authentication system and is **not sufficient for patient
   data** — that needs accounts, audit logging and an information-governance
   review.

## What it serves

Five species collections, 2.7 GB, synced from `s3://dragon-zarr/indices`:

| collection | genomes | annotation features |
|---|---|---|
| *Escherichia coli* | 116 | 1,378,122 |
| *Pseudomonas aeruginosa* | 114 | 1,573,636 |
| *Klebsiella pneumoniae* | 105 | 1,238,869 |
| *Acinetobacter baumannii* | 109 | 892,038 |
| *Staphylococcus aureus* | 106 | 650,542 |

Verified end to end: a 1,012 bp *E. coli* `gyrA` query returned 50 hits in 15 s
at 95.8–97.9% identity, each named from the collection's own annotation —
`gyrA`, "DNA gyrase subunit A" — by coordinate lookup, with no realignment.

## Operating it

```bash
ssh -i ~/.ssh/thundera.pem ec2-user@"$(aws ec2 describe-instances --region eu-west-2 \
  --filters Name=tag:Name,Values=thundera-app Name=instance-state-name,Values=running \
  --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)"

sudo systemctl status thundera          # service
sudo journalctl -u thundera -f          # logs
sudo cat /etc/thundera.env              # the token

# refresh the indices after rebuilding them on the HPC
sudo -u thundera aws s3 sync s3://dragon-zarr/indices /srv/thundera/indices
sudo systemctl restart thundera

# rotate the token
sudo sed -i "s/=.*/=$(head -c 32 /dev/urandom | base64 | tr -d '/+=' | head -c 40)/" /etc/thundera.env
sudo systemctl restart thundera
```

## Tearing it down

```bash
R=eu-west-2
ID=$(aws ec2 describe-instances --region $R \
  --filters Name=tag:Name,Values=thundera-app Name=instance-state-name,Values=running \
  --query 'Reservations[0].Instances[0].InstanceId' --output text)
SG=$(aws ec2 describe-security-groups --region $R \
  --filters Name=group-name,Values=thundera-app --query 'SecurityGroups[0].GroupId' --output text)

aws ec2 terminate-instances --region $R --instance-ids "$ID"
aws ec2 wait instance-terminated --region $R --instance-ids "$ID"
aws ec2 delete-security-group --region $R --group-id "$SG"
aws ec2 delete-key-pair --region $R --key-name thundera
aws iam remove-role-from-instance-profile --instance-profile-name thundera-app --role-name thundera-app-read
aws iam delete-instance-profile --instance-profile-name thundera-app
aws iam delete-role-policy --role-name thundera-app-read --policy-name read-indices
aws iam delete-role --role-name thundera-app-read
```
