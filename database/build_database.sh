#!/usr/bin/env bash
# Build the LoopWise PostgreSQL database and the download release from a finished pipeline run.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: bash database/build_database.sh [STEP ...]

Steps (run in this order when no step is given):
  references  download the annotation sources and pin the ENCODE cCRE registry
  derive      supporting maps, local-group members, loop and gene annotation, expected row counts
  import      load schema core (needs an empty database) and the local-group tables
  layers      load the annotation layers (super-enhancers, ReMap, GWAS, eQTL, CTCF motifs, dbSNP)
  finalize    names of the 42 cell and tissue types, readable loop names, ANALYZE
  contacts    chromosome-wide 5-kb expected contacts of every map
  release     write the download release (tables, README, SHA256SUMS, manifest)

Required environment:
  LOOPWISE_RUN   finished pipeline run directory (pipeline/runs/<run_id>)
  LOOPWISE_DSN   libpq connection string of an empty database, e.g. "host=127.0.0.1 port=5432 dbname=loopwise"

Optional environment (defaults in database/paths.py):
  LOOPWISE_WORK           working directory for downloads and derived files (default: <repo>/work)
  LOOPWISE_SUPPORT_CLASSES  Independent/Rescued table (default: $LOOPWISE_RUN/support/support_classes.tsv.gz)
  LOOPWISE_METADATA_DIR   directory with the sample and cell type tables (default: <repo>/metadata)
  LOOPWISE_DB_PYTHON      Python interpreter (default: python)
  LOOPWISE_FIMO, LOOPWISE_BEDTOOLS   executables used by the CTCF motif layer
EOF
}

db_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(cd -- "$db_dir/.." && pwd)
py="${LOOPWISE_DB_PYTHON:-python}"

case "${1:-}" in
  -h|--help) usage; exit 0 ;;
esac

: "${LOOPWISE_RUN:?Set LOOPWISE_RUN to the finished pipeline run directory}"
: "${LOOPWISE_DSN:?Set LOOPWISE_DSN to the target database connection string}"
export LOOPWISE_WORK="${LOOPWISE_WORK:-$repo_dir/work}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1

# Resolve the derived locations once so that every script sees the same values.
eval "$("$py" - "$db_dir" <<'PY'
import shlex, sys
sys.path.insert(0, sys.argv[1])
import paths
for name, value in [("ANNOT", paths.ANNOT), ("SUPPORT_CLASSES", paths.SUPPORT_CLASSES)]:
    print(f"{name}={shlex.quote(str(value))}")
PY
)"

step_references() {
  bash "$db_dir/download/download_annotations.sh"
  "$py" "$db_dir/annotation/prepare_references.py"
}

step_derive() {
  if [[ ! -f "$SUPPORT_CLASSES" ]]; then
    echo "Missing $SUPPORT_CLASSES; finish the pipeline run (stage 9) first." >&2
    exit 1
  fi
  "$py" "$db_dir/support/build_support_tables.py"
  "$py" "$db_dir/annotation/export_catalog.py"
  "$py" "$db_dir/annotation/annotate_catalog.py" --production "$LOOPWISE_RUN" --output "$ANNOT/results"
  "$py" "$db_dir/annotation/enrich_gene_database.py"
  "$py" "$db_dir/db/make_db_contract.py"
}

step_import() {
  "$py" - <<'PY'
import os, psycopg
with psycopg.connect(os.environ["LOOPWISE_DSN"]) as conn:
    assert conn.execute("select to_regnamespace('core')").fetchone()[0] is None, \
        "The target database already has schema core; use an empty database."
PY
  "$py" "$db_dir/db/import_core.py"
  "$py" "$db_dir/db/import_groups.py"
}

step_layers() {
  for layer in se remap gwas eqtl ctcf dbsnp; do
    "$py" "$db_dir/layers/layer_${layer}.py"
  done
}

step_finalize() {
  # Order matters: the labels refer to the 44 source labels that exist before the merge to 42.
  "$py" "$db_dir/db/relabel_backgrounds.py"
  "$py" "$db_dir/db/merge_backgrounds.py"
  "$py" "$db_dir/db/add_loop_names.py"
  vacuumdb --dbname="$LOOPWISE_DSN" --analyze-only
}

step_contacts() {
  "$py" "$db_dir/contacts/export_expected.py"
}

step_release() {
  "$py" "$db_dir/release/build_release.py"
}

all_steps=(references derive import layers finalize contacts release)
steps=("$@")
(( ${#steps[@]} )) || steps=("${all_steps[@]}")
for step in "${steps[@]}"; do
  case "$step" in
    references|derive|import|layers|finalize|contacts|release)
      echo "== $step"
      "step_$step"
      ;;
    *) echo "Unknown step: $step" >&2; usage >&2; exit 2 ;;
  esac
done
echo "Done: ${steps[*]}"
