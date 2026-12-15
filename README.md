# LoopWise

Chromatin loops link distal regulatory elements and non-coding variants to candidate target genes. Many public Hi-C maps are too sparse for reliable loop calling, and few databases reconcile loops across maps. We present [LoopWise](https://loopwise.nucleome.ai), which calls loops jointly across 155 human Hi-C maps from 42 cell and tissue types by pooling significant pixels among maps with similar local contacts. Across all Hi-C maps, LoopWise identifies 920,863 loops (46% recovered by pooling), corresponding to 96,656 unique loops. Users can query loops by gene, variant or trait, trace each loop to its supporting pixels and compare support across cell types.

[![LoopWise homepage with the search bar and summary statistics for 155 Hi-C maps](figs/loopwise_homepage.png)](https://loopwise.nucleome.ai/)

This repository contains the code for joint loop calling, loop annotation and database construction.
You can also [explore the catalogue](https://loopwise.nucleome.ai/) or [download the loop tables](https://loopwise.nucleome.ai/download.html) directly.

## Repository layout

| Folder | Contents |
| --- | --- |
| [`pipeline/`](pipeline/README.md) | Joint loop calling, local groups, supporting maps, support classes and loop strength |
| [`database/`](database/README.md) | Loop annotation, PostgreSQL import and export of the download files |
| [`metadata/`](metadata/README.md) | The map list, sample annotations, cell and tissue labels and chromosome arms used for the published catalogue |

## Installation

From the repository root on Linux, install the Python packages in [`requirements.txt`](requirements.txt).

```bash
python -m pip install --upgrade -r requirements.txt
```

The database build also uses PostgreSQL, BEDTools, FIMO from the MEME Suite and `wget`. Install these programs separately and make sure they are on your `PATH`.

## Input data

**Hi-C maps.** [`metadata/hic_maps.tsv`](metadata/hic_maps.tsv) lists the 155 maps, including 86 from 3DIV and 69 from the 4D Nucleome Data Portal. Download the `.mcool` files and arrange them under one directory using the `relative_path` column. LoopWise reads the 5-kb GRCh38 matrices and their stored balancing weights.

**Metadata.** The [sample tables](metadata/README.md) describe the published cohort. Both steps below use these tables by default. To use a separate copy, set `LOOPWISE_METADATA_DIR` to its directory before running either step.

**Annotations.** The database build downloads the [annotation sources](database/README.md#annotation-sources) automatically.

## Building the database

### 1. Call loops

```bash
bash pipeline/run_pipeline.sh --full --hic-data-dir /path/to/hic_data
```

The [pipeline](pipeline/README.md) writes loop records, significant pixels, local groups, support classes and loop strength to `pipeline/runs/production/`.

### 2. Annotate loops and build the database

Set `LOOPWISE_DSN` to an empty PostgreSQL database. See the [database setup instructions](database/README.md#requirements) to create one locally.

```bash
export LOOPWISE_RUN="$PWD/pipeline/runs/production"
export LOOPWISE_DSN="host=127.0.0.1 port=5432 dbname=loopwise"
bash database/build_database.sh
```

The build writes downloaded and derived files to `work/` and exports the loop tables to `work/release/`. Set `LOOPWISE_WORK` to use a different working directory.

The 155 Hi-C maps take about 680 GB and their O/E files about 450 GB. The published catalogue was built on a server with 128 logical CPUs. A CUDA GPU can speed up the similarity stage. See the [pipeline options](pipeline/README.md#usage) to adjust worker counts for your hardware.

## Names used in the code

Some names in the code and the tables differ from the article.

| Code and tables | Article |
| --- | --- |
| `patch`, `patch_id` | genomic region |
| `cluster_id`, DTC group | local group |
| `group_loop_id`, `loop_name` | loop record |
| `sample`, `sample_id` | Hi-C map |
| `background` | cell or tissue type |
| `association_class`, `strict_class` | Independent or Rescued |

## Data and code availability

The source code and loop tables share one [Zenodo record](https://zenodo.org/records/25220192). Hi-C maps and third-party annotations retain their original licences.
