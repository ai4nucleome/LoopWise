# Metadata

| File | Contents |
| --- | --- |
| `hic_maps.tsv` | sources, accessions, relative file paths, protocols, contact counts and balancing status for the 155 maps |
| `sample_metadata_curated.tsv` | cell type, condition, treatment and study of each map |
| `cell_type_backgrounds.tsv` | display names, categories and tissue of origin of the cell and tissue types. Two entries are merged into their parental type during the database build, which gives 42 types |
| `chromarms_hg38.tsv` | hg38 chromosome arms |

`source` is `HIC` for maps from 3DIV and `4DN` for maps from the 4D Nucleome Data Portal.

## Using a separate copy

These tables describe the 155 maps used for the published catalogue. The pipeline and database builder read them without modifying them. To prepare another copy, keep the filenames and column headers and set the same directory for both commands.

```bash
export LOOPWISE_METADATA_DIR="/path/to/metadata"
```

Keep the sample IDs consistent across `hic_maps.tsv` and `sample_metadata_curated.tsv`. The paths in `relative_path` are relative to the Hi-C directory passed to `--hic-data-dir`. The database build uses the original 155-map cohort and its cell type labels. The chromosome arm table is included for reference.
