#!/usr/bin/env python3
"""Shared utilities for the LoopWise joint loop calling pipeline."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


# The calling scripts implement one variant of each of these steps.
IMPLEMENTED_MODES = {
    "local_unionloops_mode": "dtc_group_pool_then_single_birch_then_core_emit",
    "catalog_consolidation_mode": "none_preserve_patch_dtc_group_calls",
    "representative_score_mode": "oe_times_chromosome_expected_supporting_sample_sum",
    "unavailable_patch_policy": "exclude_sample_patch_from_unionloops",
}


def check_modes(config: dict) -> None:
    for key, value in IMPLEMENTED_MODES.items():
        if config.get(key) != value:
            raise ValueError(f"{key} must be {value!r}; found {config.get(key)!r}")


def load_config(path: Path) -> dict:
    """Read the configuration and check that its values agree with each other."""
    with path.open() as handle:
        config = json.load(handle)
    required = {
        "assembly",
        "resolution",
        "chromosomes",
        "input_assembly",
        "input_assay",
        "input_protocol",
        "minimum_total_contacts",
        "window_bins",
        "core_bins",
        "halo_bins",
        "step_bins",
        "offset_bins",
        "max_distance_bins",
        "expected_max_distance_bins",
        "expected_block_bins",
        "polaris_max_zero_fraction",
        "max_loci_separation",
        "dots_clustering_radius",
        "dots_tile_size",
        "lambda_bin_fdr",
        "max_nans_tolerated",
        "orphan_fdr_threshold",
        "loop_strength_flank",
        "similarity_transform",
        "similarity_gaussian_sigma",
        "similarity_gaussian_mode",
        "similarity_gaussian_cval",
        "similarity_gaussian_truncate",
        "linkage",
        "dtc_deep_split",
        "dtc_min_cluster_size",
        "dtc_pam_stage",
        "dtc_pam_respects_dendro",
        *IMPLEMENTED_MODES,
    }
    missing = sorted(required.difference(config))
    if missing:
        raise ValueError(f"Missing config keys: {missing}")
    check_modes(config)
    window, core, halo = (int(config[key]) for key in ("window_bins", "core_bins", "halo_bins"))
    offsets = [int(value) for value in config["offset_bins"]]
    if core + 2 * halo != window:
        raise ValueError("window_bins must equal core_bins + 2 * halo_bins")
    if int(config["step_bins"]) != core:
        raise ValueError("step_bins must equal core_bins, so that the cores do not overlap")
    if offsets != [index * core for index in range(len(offsets))]:
        raise ValueError("offset_bins must be 0, core_bins, 2 * core_bins, ...")
    if int(config["max_distance_bins"]) * int(config["resolution"]) != int(config["max_loci_separation"]):
        raise ValueError("max_distance_bins * resolution must equal max_loci_separation")
    if int(config["expected_max_distance_bins"]) < offsets[-1] + window - 1:
        raise ValueError("expected_max_distance_bins must cover the largest distance in a window")
    return config


def config_sha256(config: dict) -> str:
    payload = json.dumps(config, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def file_sha256(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(block_size), b""):
            digest.update(block)
    return digest.hexdigest()


def source_tree_fingerprint(root: Path) -> str:
    """Content fingerprint for all self-contained pipeline code and frozen config files."""
    records = []
    for pattern in ("scripts/*.py", "configs/*.json", "*.sh"):
        for path in sorted(root.glob(pattern)):
            records.append(
                {
                    "path": str(path.relative_to(root)),
                    "size": path.stat().st_size,
                    "sha256": file_sha256(path),
                }
            )
    return config_sha256({"files": records})


def atomic_write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def atomic_write_table(frame: pd.DataFrame, path: Path, sep: str = "\t") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    compression = (
        {"method": "gzip", "compresslevel": 1, "mtime": 0}
        if path.suffix == ".gz"
        else None
    )
    frame.to_csv(temporary, sep=sep, index=False, compression=compression)
    temporary.replace(path)


def dataframe_to_markdown(frame: pd.DataFrame) -> str:
    """Render a compact Markdown table without pandas' optional tabulate extra."""
    columns = [str(column) for column in frame.columns]

    def render(value: object) -> str:
        if pd.isna(value):
            return ""
        if isinstance(value, (float, np.floating)):
            text = f"{float(value):.8g}"
        else:
            text = str(value)
        return text.replace("|", "\\|").replace("\n", " ")

    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    lines.extend(
        "| " + " | ".join(render(value) for value in row) + " |"
        for row in frame.itertuples(index=False, name=None)
    )
    return "\n".join(lines)


def read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def canonicalize_dtc_labels(labels: np.ndarray) -> np.ndarray:
    """Turn every DTC label 0 into a singleton and make labels deterministic."""
    labels = np.asarray(labels, dtype=int)
    output = np.empty(labels.size, dtype=np.int32)
    mapping: dict[int, int] = {}
    next_label = 1
    for index, label in enumerate(labels):
        if label == 0:
            output[index] = next_label
            next_label += 1
        else:
            if label not in mapping:
                mapping[label] = next_label
                next_label += 1
            output[index] = mapping[label]
    return output


def stable_cluster_id(region_id: str, sample_ids: Iterable[str]) -> str:
    members = sorted(str(item) for item in sample_ids)
    digest = hashlib.sha1((region_id + "\0" + "\0".join(members)).encode()).hexdigest()
    return f"{region_id}.c{digest[:12]}"


def ensure_free_space(path: Path, minimum_gib: float) -> float:
    stat = os.statvfs(path)
    free_gib = stat.f_bavail * stat.f_frsize / 1024**3
    if free_gib < minimum_gib:
        raise RuntimeError(
            f"Only {free_gib:.1f} GiB free at {path}; required floor is "
            f"{minimum_gib:.1f} GiB"
        )
    return free_gib


def patch_id(chrom: str, core_row_start_bin: int, offset_bins: int) -> str:
    return f"{chrom}_r{int(core_row_start_bin):06d}_o{int(offset_bins):03d}"


def owner_key(bin1: int, bin2: int, core_bins: int) -> tuple[int, int]:
    """Return (row-core start, column offset) for one upper-band pixel."""
    if bin1 >= bin2:
        raise ValueError("owner_key requires bin1 < bin2")
    row_core = (int(bin1) // int(core_bins)) * int(core_bins)
    offset = ((int(bin2) - row_core) // int(core_bins)) * int(core_bins)
    return row_core, offset


def canonical_bedpe(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame
    output = frame.copy()
    swap = output["start1"].to_numpy() > output["start2"].to_numpy()
    for left, right in (("chrom1", "chrom2"), ("start1", "start2"), ("end1", "end2")):
        left_values = output.loc[swap, left].copy()
        output.loc[swap, left] = output.loc[swap, right].to_numpy()
        output.loc[swap, right] = left_values.to_numpy()
    return output
