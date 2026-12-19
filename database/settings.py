"""Settings of the database build.

They come from three places: ``config.json`` (release name and annotation sources), the configuration frozen by the
pipeline run (chromosomes, bin size, distances) and the tables in ``metadata/`` (maps, names, biosample groups,
conditions and matches to external resources). The build scripts contain no values of a particular release.
"""
import csv
import json
import os
from functools import lru_cache
from pathlib import Path

import pandas as pd

import paths

CONFIG = json.loads(paths.CONFIG.read_text())
RELEASE = os.environ.get("LOOPWISE_RELEASE") or CONFIG["release"]
PROMOTER_FLANK = int(CONFIG["promoter_flank_bp"])
SOURCES = CONFIG["annotation_sources"]
GROUP_COLUMNS = ["biosample_group", "category", "origin"]
SEDB, REMAP = "SEdb", "ReMap"   # values of the column `resource` in external_matches.tsv


# ---------------------------------------------------------------- pipeline run
@lru_cache(maxsize=None)
def run_config() -> dict:
    """Configuration of the pipeline run, as written by stage 0."""
    return json.loads((paths.RUN / "effective_config.json").read_text())


def chromosomes() -> list:
    return [str(c) for c in run_config()["chromosomes"]]


def resolution() -> int:
    return int(run_config()["resolution"])


# ---------------------------------------------------------------- annotation sources
def local_path(name: str) -> Path:
    """Location of a file of config.json; its first folder is `references` or `raw_annotations`."""
    folder, rest = name.split("/", 1)
    return {"references": paths.REFERENCES, "raw_annotations": paths.RAW}[folder] / rest


def source_path(key: str) -> Path:
    return local_path(SOURCES[key]["file"])


def source_label(key: str) -> str:
    return f"{SOURCES[key]['name']} {SOURCES[key]['version']}"


def source_table(key: str) -> pd.DataFrame:
    """Dataset table of a source that consists of many files, limited to the selected rows."""
    table = pd.read_csv(source_path(key), sep="\t", dtype=str, quoting=csv.QUOTE_NONE)
    for column, value in SOURCES[key]["select"].items():
        table = table[table[column] == value]
    return table


def source_datasets(key: str) -> list:
    """(row of the dataset table, local path, URL) of every file of such a source."""
    entry = SOURCES[key]
    return [(row, local_path(entry["dataset_file"].format_map(row)), entry["dataset_url"].format_map(row))
            for row in source_table(key).to_dict("records")]


# ---------------------------------------------------------------- metadata tables
def read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


@lru_cache(maxsize=None)
def samples() -> pd.DataFrame:
    """One row per Hi-C map: samples.tsv with the file-level columns of hic_maps.tsv."""
    table, maps = read_table(paths.SAMPLES), read_table(paths.HIC_MAPS)
    for name, frame in [(paths.SAMPLES.name, table), (paths.HIC_MAPS.name, maps)]:
        if frame.sample_id.duplicated().any():
            raise ValueError(f"Duplicate sample IDs in {name}")
    different = set(table.sample_id) ^ set(maps.sample_id)
    if different:
        raise ValueError(f"{paths.SAMPLES.name} and {paths.HIC_MAPS.name} list different maps: {sorted(different)}")
    required = ["sample_name", "sample_state", "biosample_group_id", *GROUP_COLUMNS, "condition_class", "condition_detail"]
    empty = [c for c in required if table[c].str.strip().eq("").any()]
    if empty:
        raise ValueError(f"Empty values in {paths.SAMPLES.name}: {empty}")
    if not table.source_conflict.isin(["0", "1"]).all():
        raise ValueError(f"source_conflict in {paths.SAMPLES.name} must be 0 or 1")
    for column in GROUP_COLUMNS:
        mixed = table.groupby("biosample_group_id")[column].nunique()
        if (mixed > 1).any():
            raise ValueError(f"Biosample groups with several values of {column}: {mixed[mixed > 1].index.tolist()}")
    if table.groupby("biosample_group").biosample_group_id.nunique().gt(1).any():
        raise ValueError("A biosample group name is used with several biosample_group_id values")
    unknown = set(maps.source) - set(CONFIG["hic_sources"])
    if unknown:
        raise ValueError(f"Sources without an entry in {paths.CONFIG.name}: {sorted(unknown)}")
    maps = maps.rename(columns={"external_accessions": "accessions", "protocol_subtype_or_enzyme": "enzyme",
                                "coverage_5kb_total_contacts": "coverage", "balance_qc_status": "balance_qc",
                                "balance_qc_evidence_url": "balance_evidence"})
    columns = ["sample_id", "source", "accessions", "protocol", "enzyme", "coverage", "balance_qc", "balance_evidence"]
    return table.merge(maps[columns], on="sample_id", validate="one_to_one")


def biosample_groups() -> pd.DataFrame:
    """One row per biosample group with the names of its samples and its number of maps."""
    return samples().groupby("biosample_group_id").agg(
        biosample_group=("biosample_group", "first"), category=("category", "first"), origin=("origin", "first"),
        sample_names=("sample_name", lambda s: "; ".join(sorted(set(s)))), n_maps=("sample_id", "size")).reset_index()


def external_matches(resource: str) -> pd.DataFrame:
    """(sample_id, external_name, match_level) for one resource of external_matches.tsv."""
    table = read_table(paths.EXTERNAL_MATCHES)
    unknown = set(table.resource) - {SEDB, REMAP}
    if unknown:
        raise ValueError(f"Unknown resources in {paths.EXTERNAL_MATCHES.name}: {sorted(unknown)}")
    key = ["sample_name", "sample_state"]
    unused = set(map(tuple, table[key].to_numpy())) - set(map(tuple, samples()[key].to_numpy()))
    if unused:
        raise ValueError(f"Samples in {paths.EXTERNAL_MATCHES.name} that are not in {paths.SAMPLES.name}: {sorted(unused)}")
    table = table[table.resource == resource]
    if table.duplicated([*key, "external_name"]).any():
        raise ValueError(f"Duplicate rows in {paths.EXTERNAL_MATCHES.name}")
    return samples()[["sample_id", *key]].merge(table, on=key)[["sample_id", "external_name", "match_level"]]
