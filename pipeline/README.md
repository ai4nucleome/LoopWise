# Joint loop calling

`run_pipeline.sh` turns a set of Hi-C maps into loops with their supporting maps. The maps are listed in
[`metadata/hic_maps.tsv`](../metadata/README.md), which contains the 137 maps of the published catalogue. The published
settings are in [`configs/production.json`](configs/production.json). Every stage can be resumed.

## Method

1. **Local groups.** Each map is converted to observed/expected (O/E) values per chromosome. In every genomic region, the
   224 × 224-bin O/E windows of the maps are smoothed with a Gaussian kernel (σ = 1 bin) and compared by cosine
   similarity. Average linkage and dynamic tree cut (`deepSplit` 2, minimum cluster size 2) divide the maps into local
   groups. A map is used in a region only if at most 90% of its window is zero.
2. **Significant pixels.** `cooltools dots` finds the significant pixels of each map at separations below 3 Mb.
3. **Joint calling.** In every region and local group, the significant pixels of all maps are pooled and clustered once
   with BIRCH (20 kb). The representative of a cluster is the pixel with the largest balanced contact summed over the
   maps that contributed to it. Clusters with a single pixel are filtered as in UnionLoops. A loop is kept when its
   representative lies in the central 112 × 112 bins of the region, so each bin pair is evaluated in one region.
4. **Supporting maps.** A map supports a loop when it contributed at least one significant pixel to the cluster. It is
   Independent when the representative of one of its own single-map calls is a pixel of the cluster, and Rescued
   otherwise. Single-map calls are made with the same pooling step in all regions in which the map is used.

Loops of different local groups are not merged. The same anchor pair can therefore appear in several loop records, which
count as one unique loop.

The window layout and O/E calculation follow [Polaris](https://github.com/ai4nucleome/Polaris). LoopWise adapts the [cooltools](https://github.com/open2c/cooltools) dot caller to retain significant pixels and applies [UnionLoops](https://github.com/dekkerlab/unionloops-nf) pooling and filtering within each local group.

## Stages

| Stage | Script | Step |
| --- | --- | --- |
| 0 | `preflight.py` | check the Hi-C maps and freeze the sample table |
| 1 | `build_patch_manifest.py` | genomic regions and their central cores |
| 2 | `extract_oe_cache.py` | O/E matrices and eligible maps per region |
| 3 | `build_similarity_cache.py` | similarity of the maps in each region |
| 4 | `cluster_dtc.py` | local groups |
| 5 | `call_full_dots.py` | significant pixels of each map |
| 6 | `aggregate_local_loops.py` | joint calling in each local group |
| 7 | `publish_group_annotations.py` | loop records, supporting maps and local-group members |
| 8 | `quantify_loop_strength.py` | loop strength in the supporting maps |
| 9 | `classify_support.py` | Independent and Rescued classes |

`dots_engine.py`, `dots_common.py`, `pipeline_common.py` and `check_resume_cohort.py` are helpers.

## Usage

Run this command from the repository root after [installing the dependencies](../README.md#installation).

```bash
bash pipeline/run_pipeline.sh --full --hic-data-dir /path/to/hic_data
```

| Option | Meaning |
| --- | --- |
| `--full` | all chromosomes in the configuration and all maps in the map table |
| `--hic-data-dir DIR` | directory with the `.mcool` files at the `relative_path` in the map table (or `LOOPWISE_HIC_DATA`) |
| `--metadata FILE` | override the map table for loop calling only. The default is `hic_maps.tsv` in `LOOPWISE_METADATA_DIR` or `metadata/` |
| `--work-dir DIR` | parent of the run directories (default `pipeline/runs`, or `LOOPWISE_WORK_DIR`) |
| `--cache-dir DIR` | location of the large O/E and significant-pixel files (default `<run dir>/cache`) |
| `--run-id NAME` | run directory name (default `production`) |
| `--from-stage N`, `--to-stage N` | select stages 0–9 and reuse completed stages |
| `--force`, `--force-stage N` | recompute all stages or one stage |
| `--dry-run` | print the resolved paths and worker counts |

Worker counts are set with `LOOPWISE_OE_WORKERS`, `LOOPWISE_SIMILARITY_WORKERS`, `LOOPWISE_SIMILARITY_BATCH_SIZE`,
`LOOPWISE_SIMILARITY_DEVICES` (`auto`, `cpu` or GPU indices such as `0,1`), `LOOPWISE_DTC_WORKERS`,
`LOOPWISE_DOTS_WORKERS`, `LOOPWISE_DOTS_NPROC`, `LOOPWISE_AGGREGATION_WORKERS`, `LOOPWISE_PUBLISH_WORKERS`,
`LOOPWISE_STRENGTH_WORKERS`, `LOOPWISE_STRENGTH_NPROC` and `LOOPWISE_SUPPORT_WORKERS`.

For the dots and loop strength stages, the number of workers multiplied by the processes per worker must fit the available physical cores. Both stages default to 8 workers with 8 processes each.

## Output

All files are written to the run directory.

| File | Contents |
| --- | --- |
| `loops/group_loops_unionloops_pass.bedpe` | loops, one row per loop record |
| `loops/group_loop_evidence.tsv.gz` | significant pixels of each loop and the maps they come from |
| `loops/sample_loop_support.tsv.gz` | supporting maps of each loop |
| `loops/group_membership.tsv.gz` | local-group members and their support status |
| `loops/sample_loop_annotations.tsv.gz` | all maps of the local group of each loop, with a flag for supporting maps |
| `loops/group_loops_all.bedpe` | clusters before single-pixel clusters are filtered |
| `support/support_classes.tsv.gz` | Independent or Rescued class of each supporting map |
| `support/single_map_calls.tsv.gz` | loops called from each map alone |
| `strength/group_loop_sample_strength.h5` | loop strength in the supporting maps |
| `cluster_assignments.tsv.gz` | local group of every map in every region |
