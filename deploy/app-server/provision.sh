#!/usr/bin/env bash
# Provision the Thundera interface on an already-launched AWS instance.
#
# This script does NOT create AWS resources. Launching an instance has a bill
# attached and that decision stays with you; this configures a machine you have
# already started. Read it before running it — it installs packages, creates a
# user, writes systemd and nginx config, and requests a TLS certificate.
#
# Tested shape: Amazon Linux 2023 or Ubuntu 24.04 on t4g.medium, 30 GB gp3.
#
#   sudo bash provision.sh --domain thundera.example.org --email you@example.org
#
# Without --domain it configures HTTP on the instance's own address, which is
# fine for a private subnet reached over VPN and NOT fine on the open internet:
# the token would travel in clear.
set -euo pipefail

DOMAIN=""; EMAIL=""; S3_PREFIX="s3://dragon-zarr/indices"; REPO=""
APP_USER="thundera"; APP_DIR="/opt/thundera"; DATA_DIR="/srv/thundera"
PORT=8750

while [[ $# -gt 0 ]]; do
  case "$1" in
    --domain) DOMAIN="$2"; shift 2 ;;
    --email)  EMAIL="$2";  shift 2 ;;
    --s3)     S3_PREFIX="$2"; shift 2 ;;
    --repo)   REPO="$2"; shift 2 ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done
[[ $EUID -eq 0 ]] || { echo "run with sudo" >&2; exit 1; }

say() { printf '\n\033[1m== %s\033[0m\n' "$*"; }

say "packages"
if command -v dnf >/dev/null; then
  dnf -y install python3 nginx git awscli-2 tar gzip >/dev/null
  [[ -n $DOMAIN ]] && dnf -y install certbot python3-certbot-nginx >/dev/null
else
  apt-get update -qq
  apt-get install -y -qq python3 nginx git awscli >/dev/null
  [[ -n $DOMAIN ]] && apt-get install -y -qq certbot python3-certbot-nginx >/dev/null
fi

say "service account"
id -u "$APP_USER" >/dev/null 2>&1 || useradd --system --home "$APP_DIR" \
  --shell /usr/sbin/nologin "$APP_USER"
mkdir -p "$APP_DIR" "$DATA_DIR/indices" "$DATA_DIR/catalogues"

say "application"
if [[ -n $REPO ]]; then
  git clone --depth 1 "$REPO" "$APP_DIR/src"
else
  echo "  no --repo given; expecting the source already at $APP_DIR/src"
fi
[[ -x "$APP_DIR/src/target/release/dragon" ]] || {
  echo "  !! $APP_DIR/src/target/release/dragon not found."
  echo "     Build it on a matching architecture and copy it here, or run"
  echo "     'cargo build --release' in $APP_DIR/src (needs the Rust toolchain)."
}

say "indices from S3"
# Pull once to local disk. Full alignment needs the binary index locally;
# search-zarr over s3:// returns containment only. See README.md.
if aws s3 ls "$S3_PREFIX" >/dev/null 2>&1; then
  aws s3 sync "$S3_PREFIX" "$DATA_DIR/indices" --only-show-errors
  echo "  synced: $(du -sh "$DATA_DIR/indices" | cut -f1)"
else
  echo "  !! cannot read $S3_PREFIX — check the instance role or credentials."
  echo "     Upload the indices first, e.g. from the HPC:"
  echo "       aws s3 sync ~/dragon_work/species $S3_PREFIX --exclude '*/genomes/*' --exclude '*/gff/*'"
fi
chown -R "$APP_USER:$APP_USER" "$DATA_DIR"
chmod -R a-w "$DATA_DIR/indices"   # the service never writes to its data

say "token"
TOKEN_FILE=/etc/thundera.env
if [[ ! -f $TOKEN_FILE ]]; then
  printf 'THUNDERA_TOKEN=%s\n' "$(head -c 32 /dev/urandom | base64 | tr -d '/+=' | head -c 40)" > "$TOKEN_FILE"
fi
chmod 600 "$TOKEN_FILE"; chown root:root "$TOKEN_FILE"

say "systemd unit"
IDX_ARGS=""
for d in "$DATA_DIR"/indices/*/; do
  [[ -f "$d/fm_index.bin" ]] && IDX_ARGS+=" --index-dir $d"
done
[[ -z $IDX_ARGS ]] && IDX_ARGS=" --index-dir $DATA_DIR/indices"

cat > /etc/systemd/system/thundera.service <<UNIT
[Unit]
Description=Thundera interface
After=network-online.target
Wants=network-online.target

[Service]
User=$APP_USER
Group=$APP_USER
EnvironmentFile=$TOKEN_FILE
WorkingDirectory=$APP_DIR/src
# Bind to loopback only: nginx terminates TLS and proxies in. The app is never
# directly reachable, so the token never crosses the network in clear.
ExecStart=/usr/bin/python3 $APP_DIR/src/desktop/thundera_web.py \\
  --host 127.0.0.1 --port $PORT \\
  --dragon $APP_DIR/src/target/release/dragon \\
 $IDX_ARGS
Restart=on-failure
RestartSec=3

# The service reads sequence from a request and runs a subprocess; keep the
# blast radius small.
NoNewPrivileges=true
PrivateTmp=true
ProtectSystem=strict
ProtectHome=true
ReadOnlyPaths=$DATA_DIR
ReadWritePaths=/tmp
ProtectKernelTunables=true
ProtectControlGroups=true
RestrictSUIDSGID=true
LockPersonality=true
MemoryMax=3G

[Install]
WantedBy=multi-user.target
UNIT

say "nginx"
cat > /etc/nginx/conf.d/thundera.conf <<NGINX
server {
    listen 80;
    server_name ${DOMAIN:-_};
    client_max_body_size 4m;        # the app caps the body too
    location / {
        proxy_pass http://127.0.0.1:$PORT;
        proxy_set_header Host \$host;
        proxy_set_header X-Real-IP \$remote_addr;
        proxy_read_timeout 360s;    # a search may take minutes
    }
}
NGINX
rm -f /etc/nginx/sites-enabled/default 2>/dev/null || true
nginx -t

systemctl daemon-reload
systemctl enable --now thundera nginx
sleep 2

if [[ -n $DOMAIN && -n $EMAIL ]]; then
  say "TLS"
  certbot --nginx -d "$DOMAIN" -m "$EMAIL" --agree-tos -n --redirect || {
    echo "  certbot failed — the site is up on HTTP only."
    echo "  Do NOT use it over the public internet until TLS works: the token"
    echo "  would be sent in clear."
  }
fi

TOKEN=$(. "$TOKEN_FILE"; echo "$THUNDERA_TOKEN")
say "done"
echo "  service : $(systemctl is-active thundera)"
echo "  indices : $(ls -d "$DATA_DIR"/indices/*/ 2>/dev/null | wc -l)"
echo "  url     : ${DOMAIN:+https://$DOMAIN}${DOMAIN:-http://$(hostname -I | awk '{print $1}')}/?token=$TOKEN"
echo ""
echo "  The token is in $TOKEN_FILE (root-only). Rotate it by editing that file"
echo "  and running: systemctl restart thundera"
echo ""
echo "  Reminder: one shared token suits a small internal deployment. It is not"
echo "  an authentication system, and it is not sufficient for patient data."
