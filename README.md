# LoopWise

Chromatin loops contribute to genome organisation and can modulate gene expression by bringing promoters into contact with distal regulatory elements. Hi-C enables genome-wide loop detection, but weak signals and imprecise anchor positions make loops difficult to match across samples. [LoopWise](https://loopwise.nucleome.ai) is a database of 93,199 loops from 137 human Hi-C maps. For each genomic region, we grouped samples with similar chromatin folding patterns and called loops jointly within each group. LoopWise identifies the samples that support each loop, even when single-sample analysis does not detect it. Researchers can then compare the underlying Hi-C signals across cell types.

[![LoopWise homepage with the search bar and summary statistics for 137 Hi-C maps](figs/loopwise_homepage.png)](https://loopwise.nucleome.ai/)

This repository contains the code for joint loop calling, loop annotation and database construction.
The source code and analysis scripts used in the paper are archived on [Zenodo](https://doi.org/10.5281/zenodo.25409524).
You can also explore the catalogue or [download the loop tables](https://loopwise.nucleome.ai/download.html) directly.

## Repository layout

| Folder | Contents |
| --- | --- |
| [`pipeline/`](pipeline/README.md) | Joint loop calling, local groups, supporting maps, support classes and loop strength |
| [`database/`](database/README.md) | Loop annotation, PostgreSQL import and export of the download files |
| [`metadata/`](metadata/README.md) | The map list, sample names, biosample groups, conditions and matches to external resources used for the published catalogue |

## Installation

From the repository root on Linux, install the Python packages in [`requirements.txt`](requirements.txt).

```bash
python -m pip install --upgrade -r requirements.txt
```

The database build also uses PostgreSQL, BEDTools, FIMO from the MEME Suite and `wget`. Install these programs separately and make sure they are on your `PATH`.

## Input data

**Hi-C maps.** [`metadata/hic_maps.tsv`](metadata/hic_maps.tsv) lists the 137 maps, including 68 from 3DIV and 69 from the 4D Nucleome Data Portal. Download the `.mcool` files and arrange them under one directory using the `relative_path` column. LoopWise reads the 5-kb GRCh38 matrices and their stored balancing weights.

**Metadata and configuration.** The [metadata tables](metadata/README.md) describe the maps. The settings are in [`pipeline/configs/production.json`](pipeline/configs/production.json) and [`database/config.json`](database/config.json). To update the catalogue, edit these files and rerun the steps below. To use a separate copy of the tables, set `LOOPWISE_METADATA_DIR` to its directory before running either step.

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

The 137 Hi-C maps take about 676 GB and their O/E files about 420 GB. The published catalogue was built on a server with 128 logical CPUs. A CUDA GPU can speed up the similarity stage. See the [pipeline options](pipeline/README.md#usage) to adjust worker counts for your hardware.

## Names used in the code

Some names in the code and the tables differ from the article.

| Code and tables | Article |
| --- | --- |
| `patch`, `patch_id` | genomic region |
| `cluster_id`, DTC group | local group |
| `group_loop_id`, `loop_name` | loop record |
| `sample`, `sample_id` | Hi-C map |
| `background` | biosample group |
| `association_class`, `strict_class` | Independent or Rescued |

## Licence

The source code is released under the [MIT licence](LICENSE). Hi-C maps and third-party annotations retain their original licences. 
