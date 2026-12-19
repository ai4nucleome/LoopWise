#!/usr/bin/env bash
# Download the external annotation resources used by the database build.
#
# Usage:  bash database/download/download_annotations.sh
# Files go to $LOOPWISE_WORK/raw_annotations and $LOOPWISE_WORK/references
# (default: <repository>/work). Re-running is safe: finished files are skipped
# (".done" marker), partial files are resumed (wget -c) and a file is downloaded again
# when its URL in config.json has changed (".url" marker). Every finished file is
# recorded with its size and SHA-256 in raw_annotations/MANIFEST.tsv.
# Standard http_proxy/https_proxy variables are honoured by wget.
#
# The URLs, versions and file names are read from database/config.json.

set -uo pipefail

REPO=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
PY=${LOOPWISE_DB_PYTHON:-python}
WORK=${LOOPWISE_WORK:-$REPO/work}
RAW=${LOOPWISE_RAW_ANNOTATIONS:-$WORK/raw_annotations}
REFERENCES=${LOOPWISE_REFERENCES:-$WORK/references}
LOG=$WORK/logs/download_annotations.log
MANIFEST=$RAW/MANIFEST.tsv
mkdir -p "$RAW" "$REFERENCES" "$WORK/logs"

log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

# fetch <url> <dest>; sets downloaded=true when the file was not there yet
fetch(){
  local url=$1 dest=$2
  downloaded=false
  mkdir -p "$(dirname "$dest")"
  if [[ -f "$dest.url" && "$(<"$dest.url")" != "$url" ]]; then rm -f "$dest" "$dest.done"; fi
  if [[ -f "$dest.done" ]]; then log "skip (done) $dest"; return 0; fi
  downloaded=true
  printf '%s\n' "$url" > "$dest.url"
  local attempt
  for attempt in $(seq 1 10); do
    log "get [$attempt] $url"
    if wget -q -c --tries=3 --timeout=60 --waitretry=10 -O "$dest" "$url"; then
      local size sha
      size=$(stat -c %s "$dest"); sha=$(sha256sum "$dest" | cut -d' ' -f1)
      printf '%s\t%s\t%s\t%s\t%s\n' "$(date '+%F %T')" "${dest#$RAW/}" "$size" "$sha" "$url" >> "$MANIFEST"
      touch "$dest.done"; log "ok   $dest ($size bytes)"; return 0
    fi
    log "fail [$attempt] $url, retry in 60 s"; sleep 60
  done
  log "GIVE UP $url"; return 1
}

[[ -f $MANIFEST ]] || printf 'downloaded_at\tpath\tbytes\tsha256\turl\n' > "$MANIFEST"
log "===== start ====="

list(){ "$PY" "$REPO/database/download/list_sources.py" "$1"; }

# ---------- 1. Files with a fixed URL ----------
list main > "$WORK/logs/sources_main.tsv" || exit 1
while IFS=$'\t' read -r url dest; do fetch "$url" "$dest" < /dev/null; done < "$WORK/logs/sources_main.tsv"

# ---------- 2. eQTL Catalogue: one file of fine-mapped credible sets per tissue ----------
list eqtl > "$WORK/logs/sources_eqtl.tsv" || exit 1
while IFS=$'\t' read -r url dest; do fetch "$url" "$dest" < /dev/null; done < "$WORK/logs/sources_eqtl.tsv"

# ---------- 3. SEdb: one file per sample, throttled ----------
list sedb > "$WORK/logs/sources_sedb.tsv" || exit 1
while IFS=$'\t' read -r url dest; do
  fetch "$url" "$dest" < /dev/null > /dev/null || true
  if $downloaded; then sleep 0.3; fi
done < "$WORK/logs/sources_sedb.tsv"

log "===== finished. failures: $(grep -c 'GIVE UP' "$LOG") ====="
touch "$RAW/ALL_DOWNLOADS_FINISHED"
