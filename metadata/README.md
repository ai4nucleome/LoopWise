# Metadata

| File | Contents |
| --- | --- |
| `hic_maps.tsv` | sources, accessions, relative file paths, protocols, contact counts and balancing status of the 137 maps |
| `samples.tsv` | name, biosample group, condition, study and data sources of each map |
| `external_matches.tsv` | names of matching samples in SEdb and ReMap |
| `excluded_maps.tsv` | 18 maps that were left out because they repeat other maps, with the retained map and the reason |
| `chromarms_hg38.tsv` | hg38 chromosome arms, for reference |

The pipeline reads the maps from `hic_maps.tsv`. The database build reads names, groups, conditions and matches from `samples.tsv` and `external_matches.tsv`. `source` is `HIC` for maps from 3DIV and `4DN` for maps from the 4D Nucleome Data Portal.

## Columns of `samples.tsv`

| Column | Contents |
| --- | --- |
| `sample_id` | same ID as in `hic_maps.tsv` |
| `original_sample_name`, `sample_name` | name given by the source and the name used in LoopWise |
| `sample_state` | cell state of the map, for example a differentiated derivative of a stem cell line |
| `biosample_group_id`, `biosample_group` | one of the 43 biosample groups |
| `category`, `origin` | sample type and origin of the biosample group |
| `condition_class`, `condition_detail` | class of the experimental condition and the condition of the map |
| `source_conflict`, `metadata_note` | `1` when the sources disagree, and a note |
| `study`, `source_accessions`, `evidence` | study, accessions and records from which the annotation was taken |
| `cell_raw`, `condition`, `treatment`, `perturbation`, `timepoint`, `differentiation`, `genetic_modification`, `provenance` | detailed source annotation |

`external_matches.tsv` applies a match to all maps with the given `sample_name` and `sample_state`. `external_name` is the exact name in the external resource. Samples without a match are not listed.

## Updating the tables

To add, remove or rename maps, edit these tables and rerun the pipeline and the database build. The code does not need to be changed.

- `hic_maps.tsv` and `samples.tsv` must contain the same sample IDs.
- `biosample_group`, `category` and `origin` must be the same for all maps of a biosample group.
- Paths in `relative_path` are relative to the directory passed to `--hic-data-dir`.
- A new value of `source` also needs an entry in `hic_sources` of [`database/config.json`](../database/config.json).

To use a separate copy, keep the filenames and column headers and set its directory for both commands.

```bash
export LOOPWISE_METADATA_DIR="/path/to/metadata"
```
