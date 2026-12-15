#!/usr/bin/env bash
# Download the external annotation resources used by the database build.
#
# Usage:  bash database/download/download_annotations.sh
# Files go to $LOOPWISE_WORK/raw_annotations and $LOOPWISE_WORK/references
# (default: <repository>/work). Re-running is safe: finished files are skipped
# (".done" marker) and partial files are resumed (wget -c). Every finished file is
# recorded with its size and SHA-256 in raw_annotations/MANIFEST.tsv.
# Standard http_proxy/https_proxy variables are honoured by wget.
#
# The GWAS Catalog is downloaded from its "latest" release. The published LoopWise
# release used the snapshot of 14 November 2026; the URLs of the other resources are
# version-pinned.

set -uo pipefail

REPO=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
WORK=${LOOPWISE_WORK:-$REPO/work}
RAW=${LOOPWISE_RAW_ANNOTATIONS:-$WORK/raw_annotations}
REFERENCES=${LOOPWISE_REFERENCES:-$WORK/references}
LOG=$WORK/logs/download_annotations.log
MANIFEST=$RAW/MANIFEST.tsv
mkdir -p "$RAW" "$REFERENCES" "$WORK/logs"

log(){ echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

# fetch <url> <dest>
fetch(){
  local url=$1 dest=$2
  mkdir -p "$(dirname "$dest")"
  if [[ -f "$dest.done" ]]; then log "skip (done) $dest"; return 0; fi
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

# ---------- 0. Gene and cCRE references ----------
fetch https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.basic.annotation.gtf.gz \
      "$REFERENCES/gencode.v49.basic.annotation.gtf.gz"
# The ENCODE Registry V4 cCREs are downloaded and checked by annotation/prepare_references.py.

# ---------- 1. Genome reference ----------
fetch https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes   "$RAW/genome/hg38.chrom.sizes"
fetch https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz         "$RAW/genome/hg38.fa.gz"

# ---------- 2. CTCF motif (JASPAR 2024) ----------
fetch https://jaspar.elixir.no/api/v1/matrix/MA0139.2.meme "$RAW/jaspar/MA0139.2_CTCF.meme"

# ---------- 3. GWAS Catalog ----------
G=https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest
fetch $G/gwas-catalog-associations_ontology-annotated-full.zip "$RAW/gwas/gwas-catalog-associations_ontology-annotated-full.zip"

# ---------- 4. eQTL Catalogue r7: GTEx v8 SuSiE fine-mapped credible sets (49 tissues) ----------
META=$RAW/eqtl/dataset_metadata_r7.tsv
fetch https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv "$META"
if [[ -f $META ]]; then
  awk -F'\t' '$3=="GTEx" && $9=="ge"{print $1"\t"$2"\t"$4}' "$META" | while IFS=$'\t' read -r study ds group; do
    fetch "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/$study/$ds/$ds.credible_sets.tsv.gz" \
          "$RAW/eqtl/gtex_credible_sets/${ds}_${group}.credible_sets.tsv.gz"
  done
fi

# ---------- 5. Super-enhancers: SEdb 3.0 human hg38 (per sample, throttled) ----------
SINFO=$RAW/sedb/Human_sample_information_sedb3.txt
fetch http://www.licpathway.net/sedb/download_v3/Human_sample_information_sedb3.txt "$SINFO"
if [[ -f $SINFO ]]; then
  awk -F'\t' 'NR>1 && $2=="Human"{print $1}' "$SINFO" | while read -r sid; do
    fetch "http://www.licpathway.net/sedb/download_v3/SE_hg38_bed/${sid}_SE_hg38.bed" \
          "$RAW/sedb/SE_hg38_bed/${sid}_SE_hg38.bed" >/dev/null || true
    sleep 0.3
  done
  log "SEdb: $(ls "$RAW/sedb/SE_hg38_bed"/*.done 2>/dev/null | wc -l) human samples finished"
fi

# ---------- 6. TF binding (ReMap 2022) and common SNPs (dbSNP 155) ----------
R=https://remap.univ-amu.fr/storage/remap2022/hg38/MACS2
fetch $R/remap2022_nr_macs2_hg38_v1_0.bed.gz  "$RAW/remap/remap2022_nr_macs2_hg38_v1_0.bed.gz"
fetch https://hgdownload.soe.ucsc.edu/gbdb/hg38/snp/dbSnp155Common.bb "$RAW/dbsnp/dbSnp155Common.bb"

log "===== finished. failures: $(grep -c 'GIVE UP' "$LOG") ====="
touch "$RAW/ALL_DOWNLOADS_FINISHED"
