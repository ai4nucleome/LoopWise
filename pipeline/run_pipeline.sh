#!/usr/bin/env bash
# LoopWise joint loop calling pipeline (stages 0-9).
set -euo pipefail

pipeline_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(cd -- "$pipeline_dir/.." && pwd)
config_path="$pipeline_dir/configs/production.json"
metadata_dir="${LOOPWISE_METADATA_DIR:-$repo_dir/metadata}"
metadata_path="$metadata_dir/hic_maps.tsv"
hic_data_dir="${LOOPWISE_HIC_DATA:-}"
work_dir="${LOOPWISE_WORK_DIR:-$pipeline_dir/runs}"
cache_root=""
pipeline_python="${LOOPWISE_PIPELINE_PYTHON:-python}"
dots_python="${LOOPWISE_DOTS_PYTHON:-$pipeline_python}"

full=false
run_id=production
from_stage=0
to_stage=9
force=false
force_stages=()
dry_run=false

usage() {
    cat <<'USAGE'
Usage: run_pipeline.sh --full --hic-data-dir DIR [options]

Run all maps of the sample table on the chromosomes of the configuration.

Options
  --hic-data-dir DIR  directory that contains the .mcool files at the metadata relative_path
                      (default: $LOOPWISE_HIC_DATA)
  --metadata FILE     sample table (default: hic_maps.tsv in LOOPWISE_METADATA_DIR or metadata/)
  --config FILE       pipeline configuration (default: pipeline/configs/production.json)
  --work-dir DIR      parent directory of run directories (default: $LOOPWISE_WORK_DIR or pipeline/runs)
  --cache-dir DIR     large per-map caches: O/E and significant pixels (default: <run dir>/cache)
  --run-id NAME       run directory name (default: production)
  --from-stage N      resume from stage N (0-9)
  --to-stage N        stop after stage N (0-9)
  --force             recompute every selected stage
  --force-stage N     recompute stage N only (repeatable)
  --dry-run           print the resolved paths and worker counts, then exit
USAGE
}

while (($#)); do
    case "$1" in
        --full) full=true; shift ;;
        --hic-data-dir) hic_data_dir=$2; shift 2 ;;
        --metadata) metadata_path=$2; shift 2 ;;
        --config) config_path=$2; shift 2 ;;
        --work-dir) work_dir=$2; shift 2 ;;
        --cache-dir) cache_root=$2; shift 2 ;;
        --run-id) run_id=$2; shift 2 ;;
        --from-stage) from_stage=$2; shift 2 ;;
        --to-stage) to_stage=$2; shift 2 ;;
        --force) force=true; shift ;;
        --force-stage) force_stages+=("$2"); shift 2 ;;
        --dry-run) dry_run=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) printf 'Unknown argument: %s\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
done

if ! $full; then
    usage >&2
    exit 2
fi
if [[ -z "$hic_data_dir" ]]; then
    printf 'Set --hic-data-dir or LOOPWISE_HIC_DATA to the directory that holds the .mcool files.\n' >&2
    exit 2
fi
if ((from_stage < 0 || to_stage > 9 || from_stage > to_stage)); then
    printf 'Invalid stage interval: %s..%s\n' "$from_stage" "$to_stage" >&2
    exit 2
fi
for stage in "${force_stages[@]}"; do
    if ((stage < 0 || stage > 9)); then
        printf 'Invalid --force-stage: %s\n' "$stage" >&2
        exit 2
    fi
done
if [[ ! "$run_id" =~ ^[A-Za-z0-9._-]+$ ]]; then
    printf 'Unsafe run ID: %s\n' "$run_id" >&2
    exit 2
fi

run_dir="$work_dir/$run_id"
if ((from_stage > 0)); then
    "$pipeline_python" "$pipeline_dir/scripts/check_resume_cohort.py" \
        --metadata "$metadata_path" --manifest "$run_dir/sample_manifest.tsv"
fi
durable_root="${cache_root:-$run_dir/cache}"
oe_dir="$durable_root/oe"
dots_dir="$durable_root/dots"
similarity_dir="$run_dir/similarity"
loop_dir="$run_dir/loops"
strength_dir="$run_dir/strength"
support_dir="$run_dir/support"

logical_cpus=$(nproc)
physical_cores=$(lscpu -p=CORE,SOCKET | awk -F, '!/^#/ {print $1 "," $2}' | sort -u | wc -l)
oe_workers=${LOOPWISE_OE_WORKERS:-16}
similarity_blas=${LOOPWISE_SIMILARITY_BLAS_THREADS:-32}
similarity_workers=${LOOPWISE_SIMILARITY_WORKERS:-4}
similarity_batch_size=${LOOPWISE_SIMILARITY_BATCH_SIZE:-64}
similarity_devices=${LOOPWISE_SIMILARITY_DEVICES:-auto}
dtc_workers=${LOOPWISE_DTC_WORKERS:-48}
dots_workers=${LOOPWISE_DOTS_WORKERS:-8}
dots_nproc=${LOOPWISE_DOTS_NPROC:-8}
strength_workers=${LOOPWISE_STRENGTH_WORKERS:-8}
strength_nproc=${LOOPWISE_STRENGTH_NPROC:-8}
aggregation_workers=${LOOPWISE_AGGREGATION_WORKERS:-4}
publish_workers=${LOOPWISE_PUBLISH_WORKERS:-8}
support_workers=${LOOPWISE_SUPPORT_WORKERS:-8}
for product in "$((dots_workers * dots_nproc))" "$((strength_workers * strength_nproc))"; do
    if ((product > physical_cores)); then
        printf 'Nested worker product %s exceeds %s physical cores.\n' "$product" "$physical_cores" >&2
        exit 2
    fi
done

if $dry_run; then
    printf '%s\n' \
        "run_id=$run_id stages=$from_stage..$to_stage" \
        "run_dir=$run_dir" \
        "durable_root=$durable_root" \
        "oe_dir=$oe_dir" \
        "dots_dir=$dots_dir" \
        "resources logical=$logical_cpus physical=$physical_cores" \
        "parallel oe=$oe_workers similarity=$similarity_workers devices=$similarity_devices batch=$similarity_batch_size blas=$similarity_blas dtc=$dtc_workers dots=$dots_workers*$dots_nproc aggregation=$aggregation_workers publish=$publish_workers strength=$strength_workers*$strength_nproc support=$support_workers"
    exit 0
fi

mkdir -p "$run_dir/logs" "$durable_root" "$oe_dir" "$dots_dir" "$similarity_dir" "$loop_dir" "$strength_dir" "$support_dir"
exec 9>"$run_dir/.pipeline.lock"
if ! flock -n 9; then
    printf 'Another process holds %s\n' "$run_dir/.pipeline.lock" >&2
    exit 3
fi
timestamp=$(date +%Y%m%d_%H%M%S)
log_path="$run_dir/logs/pipeline_${timestamp}.log"
exec > >(tee -a "$log_path") 2>&1

is_forced() {
    local requested=$1
    if $force; then return 0; fi
    local value
    for value in "${force_stages[@]}"; do
        if [[ "$value" == "$requested" ]]; then return 0; fi
    done
    return 1
}

run_stage() {
    local stage=$1
    local description=$2
    shift 2
    if ((stage < from_stage || stage > to_stage)); then return 0; fi
    printf '[stage %s] %s\n' "$stage" "$description"
    "$@"
}

force_args=(); if is_forced 0; then force_args+=(--force); fi
run_stage 0 "check the Hi-C maps and freeze the sample table" \
    "$pipeline_python" "$pipeline_dir/scripts/preflight.py" \
        --config "$config_path" --metadata "$metadata_path" --hic-data-dir "$hic_data_dir" \
        --result-dir "$run_dir" --durable-root "$durable_root" "${force_args[@]}"

force_args=(); if is_forced 1; then force_args+=(--force); fi
run_stage 1 "genomic regions and their central cores" \
    "$pipeline_python" "$pipeline_dir/scripts/build_patch_manifest.py" \
        --result-dir "$run_dir" "${force_args[@]}"

force_args=(); if is_forced 2; then force_args+=(--force); fi
run_stage 2 "O/E matrices and eligible maps per region" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 MALLOC_ARENA_MAX=4 \
    "$pipeline_python" "$pipeline_dir/scripts/extract_oe_cache.py" \
        --result-dir "$run_dir" --cache-dir "$oe_dir" --workers "$oe_workers" "${force_args[@]}"

force_args=(); if is_forced 3; then force_args+=(--force); fi
run_stage 3 "similarity of the maps in each region" \
    env OMP_NUM_THREADS="$similarity_blas" OPENBLAS_NUM_THREADS="$similarity_blas" MKL_NUM_THREADS="$similarity_blas" NUMEXPR_MAX_THREADS="$similarity_blas" MALLOC_ARENA_MAX=2 \
    "$pipeline_python" "$pipeline_dir/scripts/build_similarity_cache.py" \
        --result-dir "$run_dir" --oe-dir "$oe_dir" --similarity-dir "$similarity_dir" \
        --workers "$similarity_workers" --batch-size "$similarity_batch_size" \
        --devices "$similarity_devices" "${force_args[@]}"

force_args=(); if is_forced 4; then force_args+=(--force); fi
run_stage 4 "local groups of maps (average linkage, dynamic tree cut)" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 \
    "$pipeline_python" "$pipeline_dir/scripts/cluster_dtc.py" \
        --result-dir "$run_dir" --similarity-dir "$similarity_dir" --workers "$dtc_workers" "${force_args[@]}"

force_args=(); if is_forced 5; then force_args+=(--force); fi
run_stage 5 "significant pixels of each map" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 MALLOC_ARENA_MAX=2 \
    "$dots_python" "$pipeline_dir/scripts/call_full_dots.py" \
        --result-dir "$run_dir" --output-dir "$dots_dir" \
        --sample-workers "$dots_workers" --nproc-per-sample "$dots_nproc" "${force_args[@]}"

force_args=(); if is_forced 6; then force_args+=(--force); fi
run_stage 6 "joint loop calling in each local group" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 \
    "$dots_python" "$pipeline_dir/scripts/aggregate_local_loops.py" \
        --result-dir "$run_dir" --dots-dir "$dots_dir" --oe-dir "$oe_dir" \
        --loop-dir "$loop_dir" --workers "$aggregation_workers" "${force_args[@]}"

force_args=(); if is_forced 7; then force_args+=(--force); fi
run_stage 7 "loop records, supporting maps and local-group members" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 \
    "$dots_python" "$pipeline_dir/scripts/publish_group_annotations.py" \
        --result-dir "$run_dir" --loop-dir "$loop_dir" \
        --workers "$publish_workers" "${force_args[@]}"

force_args=(); if is_forced 8; then force_args+=(--force); fi
run_stage 8 "loop strength in the supporting maps" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 MALLOC_ARENA_MAX=2 \
    "$dots_python" "$pipeline_dir/scripts/quantify_loop_strength.py" \
        --result-dir "$run_dir" --enriched-dir "$dots_dir" --loop-dir "$loop_dir" \
        --output-dir "$strength_dir" --sample-workers "$strength_workers" \
        --nproc-per-sample "$strength_nproc" "${force_args[@]}"

force_args=(); if is_forced 9; then force_args+=(--force); fi
run_stage 9 "Independent and Rescued support classes" \
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 \
    "$dots_python" "$pipeline_dir/scripts/classify_support.py" \
        --run-dir "$run_dir" --dots-dir "$dots_dir" --output-dir "$support_dir" \
        --workers "$support_workers" "${force_args[@]}"

if ((to_stage < 9)); then
    printf '[stages complete] %s through stage %s; resume with --from-stage %s\n' \
        "$(date --iso-8601=seconds)" "$to_stage" "$((to_stage + 1))"
else
    printf '[complete] %s\n' "$(date --iso-8601=seconds)"
    printf '[loops] %s\n' "$loop_dir/group_loops_unionloops_pass.bedpe"
    printf '[support classes] %s\n' "$support_dir/support_classes.tsv.gz"
fi
printf '[log] %s\n' "$log_path"
