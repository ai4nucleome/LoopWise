# Database construction

`build_database.sh` annotates the loops of a finished pipeline run, loads them into PostgreSQL and exports the download
files. Run the commands below from the repository root.

## Requirements

- Install the [Python packages and command-line programs](../README.md#installation).
- Finish the [joint calling pipeline](../pipeline/README.md) through stage 9 and set `LOOPWISE_RUN` to the run directory.
- Use the same [metadata tables](../metadata/README.md) as the pipeline.
- Allow about 20 GB for annotation sources, derived files and the database.
- Set `LOOPWISE_DSN` to an empty PostgreSQL database. The published catalogue used PostgreSQL 16.

If you need a local database, run the following commands as a regular user with the PostgreSQL utilities on your `PATH` and an available port.

```bash
mkdir -p work
initdb --locale=C --encoding=UTF8 -D work/pg
pg_ctl -D work/pg -l "$PWD/work/pg.log" -o "-p 5432" start
createdb -h 127.0.0.1 -p 5432 loopwise
export LOOPWISE_DSN="host=127.0.0.1 port=5432 dbname=loopwise"
```

## Steps

```bash
export LOOPWISE_RUN="$PWD/pipeline/runs/production"
bash database/build_database.sh
```

To rerun selected steps on a prepared database, pass their names in order, for example `bash database/build_database.sh layers finalize`.

| Step | Scripts | Result |
| --- | --- | --- |
| `references` | `download/download_annotations.sh`, `annotation/prepare_references.py` | annotation sources with a checksum list |
| `derive` | `support/`, `annotation/`, `db/make_db_contract.py` | supporting maps, local-group members, gene and cCRE annotation of the loops, and the row counts expected by the import |
| `import` | `db/schema_core.sql`, `db/import_core.py`, `db/import_groups.py` | schema `core`: maps, loops, supporting maps, significant pixels, genes, cCREs, regions and local groups |
| `layers` | `layers/layer_*.py` | schema `annot`: super-enhancers, transcription factor binding, GWAS variants, eQTLs, CTCF motifs and common variants |
| `finalize` | `db/relabel_backgrounds.py`, `db/merge_backgrounds.py`, `db/add_loop_names.py` | names of the 42 cell and tissue types, condition of each map, loop names such as `G12419_L03` |
| `contacts` | `contacts/export_expected.py` | chromosome-wide expected contacts of each map |
| `release` | `release/build_release.py` | download files with `README.txt`, `SHA256SUMS` and `manifest.json` |

The import uses the run manifest and annotation summaries to determine the expected row counts.

## Annotation sources

| Resource | Version | Terms |
| --- | --- | --- |
| [GENCODE](https://www.gencodegenes.org) basic gene annotation | v49 | open access |
| [ENCODE](https://screen.wenglab.org) candidate cis-regulatory elements | Registry V4 | see provider |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas) associations | snapshot of 14 November 2026 | EMBL-EBI terms of use |
| [eQTL Catalogue](https://www.ebi.ac.uk/eqtl) fine-mapped GTEx eQTLs | release 7 | CC BY 4.0 |
| [JASPAR](https://jaspar.elixir.no) CTCF motif MA0139.2 | 2024 | CC BY 4.0 |
| [ReMap](https://remap.univ-amu.fr) transcription factor peaks | 2022, non-redundant | CC BY-NC 4.0 |
| [SEdb](http://www.licpathway.net/sedb) super-enhancers | 3.0 | see provider |
| dbSNP common variants (UCSC) | build 155 | see provider |

The GWAS Catalog is downloaded from its latest release. Annotation counts differ from the published database when another
snapshot is used.

## Locations

Locations are defined in `paths.py` and can be changed with environment variables.

| Variable | Default |
| --- | --- |
| `LOOPWISE_RUN` | required; finished pipeline run |
| `LOOPWISE_SUPPORT_CLASSES` | `support/support_classes.tsv.gz` in the run directory |
| `LOOPWISE_DSN` | required; connection string of the database |
| `LOOPWISE_METADATA_DIR` | `metadata/` at the repository root |
| `LOOPWISE_DB_PYTHON` | `python` |
| `LOOPWISE_WORK` | `work` |
| `LOOPWISE_RAW_ANNOTATIONS`, `LOOPWISE_REFERENCES` | `raw_annotations` and `references` in `work` |
| `LOOPWISE_RELEASE` | `2026-09-19-155maps_r3`, the release name stored in the database |
| `LOOPWISE_FIMO`, `LOOPWISE_BEDTOOLS` | the programs on `PATH` |
