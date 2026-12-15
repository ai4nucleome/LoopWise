#!/usr/bin/env python3
"""Call loops jointly in every region (patch) and local group (DTC group) with the UnionLoops rules.

For each patch and DTC sample group this stage pools the member samples'
whole-chromosome significant pixels, performs exactly one 20-kb BIRCH pass on
the pooled coordinates, selects one real candidate pixel per BIRCH component
with the official supporting-sample balanced-contact sum, applies the corrected
singleton policy within that same DTC group, and publishes only representatives
inside the non-overlapping central 112x112 core.

No result from one DTC group is combined with another group. No local
representative is spatially clustered again downstream.
"""

from __future__ import annotations

import argparse
import concurrent.futures
from contextlib import ExitStack
import hashlib
import json
import logging
import math
import multiprocessing
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from cooltools.api.dotfinder import clust_2D_pixels

from pipeline_common import atomic_write_json, atomic_write_table, canonical_bedpe, file_sha256


logging.getLogger().setLevel(logging.WARNING)

AGGREGATION_VERSION = "patch_dtc_group_complete_unionloops_v3.2_availability_gate"
SINGLETON_FILTER_VERSION = "corrected_multisample_shared_anchor_v1"
REPRESENTATIVE_SCORE_MODE = "oe_times_chromosome_expected_supporting_sample_sum"
_AGGREGATION_CONTEXT: dict | None = None
Q_COLUMNS = [
    "la_exp.lowleft.qval",
    "la_exp.donut.qval",
    "la_exp.vertical.qval",
    "la_exp.horizontal.qval",
]
BEDPE = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
GROUP_LOOP_COLUMNS = [
    "group_loop_id", "patch_id", "cluster_id", *BEDPE, "distance_bp",
    "component_start1", "component_end1", "component_start2", "component_end2",
    "cluster_samples", "n_cluster_samples", "supporting_samples",
    "n_supporting_samples", "n_enriched_coordinates", "n_sample_pixel_evidence",
    "representative_balanced_sum", "representative_score_mode", "best_input_qvalue",
    "orphan_qsum", "unionloops_singleton", "shares_nonsingleton_anchor",
    "library_specific_singleton", "passes_orphan_fdr", "passes_unionloops_filter",
    "unionloops_filter_decision", "singleton_filter_version", "representative_in_core",
    "core_edge_distance_anchor1_bins", "core_edge_distance_anchor2_bins",
    "assignment_statuses",
]
EVIDENCE_COLUMNS = [
    "group_loop_id", "patch_id", "cluster_id", "assignment_status", "sample_id",
    "pixel_chrom1", "pixel_start1", "pixel_end1", "pixel_chrom2", "pixel_start2",
    "pixel_end2", "balanced_observed", *Q_COLUMNS,
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--dots-dir", type=Path, required=True)
    parser.add_argument("--oe-dir", type=Path, required=True)
    parser.add_argument("--loop-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def make_group_loop_id(patch_id: str, cluster_id: str, chrom: str, start1: int, start2: int) -> str:
    payload = f"{patch_id}\0{cluster_id}\0{chrom}\0{start1}\0{start2}"
    return "group_loop_" + hashlib.sha1(payload.encode()).hexdigest()[:18]


def cluster_pixels(frame: pd.DataFrame, radius: int) -> pd.DataFrame:
    """BIRCH-cluster unique pooled coordinates in stable coordinate order."""
    if frame.empty:
        return frame.assign(c_label=pd.Series(dtype=int), c_size=pd.Series(dtype=int))
    working = frame.sort_values(BEDPE, kind="stable").reset_index(drop=True).copy()
    clustered = clust_2D_pixels(
        working,
        threshold_cluster=radius,
        bin1_id_name="start1",
        bin2_id_name="start2",
    )
    working["c_label"] = clustered["c_label"].to_numpy(dtype=int)
    working["c_size"] = clustered["c_size"].to_numpy(dtype=int)
    return working


def q_metrics(frame: pd.DataFrame) -> tuple[float, float]:
    columns = [column for column in Q_COLUMNS if column in frame]
    if not columns:
        return math.nan, math.nan
    values = frame[columns].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    best = float(np.nanmin(values)) if np.isfinite(values).any() else math.nan
    sums = np.sum(values, axis=1)
    finite = sums[np.isfinite(sums)]
    return best, float(np.min(finite)) if len(finite) else math.nan


def annotate_group_singleton_filter(
    components: pd.DataFrame, threshold: float, resolution: int
) -> pd.DataFrame:
    """Apply corrected singleton filtering inside one patch/DTC group only."""
    output = components.copy()
    if output.empty:
        return output
    output["unionloops_singleton"] = (
        output["component_end1"] - output["component_start1"] == resolution
    ) & (
        output["component_end2"] - output["component_start2"] == resolution
    )
    output["shares_nonsingleton_anchor"] = False
    nonsingletons = output.loc[~output["unionloops_singleton"]]
    for index in output.index[output["unionloops_singleton"]]:
        row = output.loc[index]
        left = (
            row.component_start1 >= nonsingletons.component_start1
        ) & (
            row.component_end1 <= nonsingletons.component_end1
        )
        right = (
            row.component_start2 >= nonsingletons.component_start2
        ) & (
            row.component_end2 <= nonsingletons.component_end2
        )
        output.loc[index, "shares_nonsingleton_anchor"] = bool((left | right).any())
    output.loc[~output["unionloops_singleton"], "shares_nonsingleton_anchor"] = True
    output["library_specific_singleton"] = output["n_supporting_samples"].eq(1)
    output["passes_orphan_fdr"] = (
        pd.to_numeric(output["orphan_qsum"], errors="coerce") <= threshold
    )
    multisample = output["n_supporting_samples"].ge(2)
    singleton_keep = (
        output["unionloops_singleton"]
        & output["shares_nonsingleton_anchor"]
        & (
            multisample
            | (output["library_specific_singleton"] & output["passes_orphan_fdr"])
        )
    )
    output["passes_unionloops_filter"] = ~output["unionloops_singleton"] | singleton_keep
    output["unionloops_filter_decision"] = np.select(
        [
            ~output["unionloops_singleton"],
            singleton_keep & multisample,
            singleton_keep & output["library_specific_singleton"],
            output["unionloops_singleton"] & ~output["shares_nonsingleton_anchor"],
        ],
        [
            "nonsingleton_keep",
            "singleton_keep_multisample_shared_anchor",
            "singleton_keep_orphan_fdr",
            "singleton_drop_no_shared_anchor",
        ],
        default="singleton_drop_orphan_fdr",
    )
    output["singleton_filter_version"] = SINGLETON_FILTER_VERSION
    return output


def expand_sample_pixels_to_contexts(
    frame: pd.DataFrame,
    sample_id: str,
    patch_lookup: pd.DataFrame,
    assignment_lookup: pd.DataFrame,
    resolution: int,
    core: int,
    halo: int,
    maximum: int,
) -> tuple[pd.DataFrame, dict]:
    """Map each upper-band pixel to all overlapping 224-bin contexts."""
    if frame.empty:
        return frame.copy(), {
            "n_filtered_pixel_rows": 0,
            "n_unique_pixel_rows": 0,
            "n_context_pixel_rows_before_availability": 0,
            "n_context_pixel_rows": 0,
            "n_context_rows_skipped_unavailable": 0,
            "n_unique_pixels_with_available_context": 0,
            "n_unique_pixels_without_available_context": 0,
            "maximum_context_copies": 0,
        }
    working = canonical_bedpe(frame).copy()
    bin1 = working["start1"].to_numpy(dtype=np.int64) // resolution
    bin2 = working["start2"].to_numpy(dtype=np.int64) // resolution
    distance = bin2 - bin1
    working = working.loc[(distance > 0) & (distance < maximum)].reset_index(drop=True)
    if working.empty:
        return working, {
            "n_filtered_pixel_rows": 0,
            "n_unique_pixel_rows": 0,
            "n_context_pixel_rows_before_availability": 0,
            "n_context_pixel_rows": 0,
            "n_context_rows_skipped_unavailable": 0,
            "n_unique_pixels_with_available_context": 0,
            "n_unique_pixels_without_available_context": 0,
            "maximum_context_copies": 0,
        }
    working["sample_id"] = str(sample_id)
    working = working.drop_duplicates(["sample_id", *BEDPE], keep="first").reset_index(drop=True)
    bin1 = working["start1"].to_numpy(dtype=np.int64) // resolution
    bin2 = working["start2"].to_numpy(dtype=np.int64) // resolution
    working["_source_row"] = np.arange(len(working), dtype=np.int64)
    working["_bin1"] = bin1
    working["_bin2"] = bin2

    allowed_offsets = patch_lookup["offset_bins"].astype(int).unique()
    base_row = ((bin1 + halo) // core) * core
    candidates: list[pd.DataFrame] = []
    for row_shift in (0, -core):
        row_start = base_row + row_shift
        base_offset = ((bin2 - row_start + halo) // core) * core
        for offset_shift in (0, -core):
            offset = base_offset + offset_shift
            mask = (row_start >= 0) & np.isin(offset, allowed_offsets)
            if not np.any(mask):
                continue
            part = working.loc[mask].copy()
            part["core_row_start_bin"] = row_start[mask]
            part["offset_bins"] = offset[mask]
            candidates.append(part)
    if not candidates:
        raise RuntimeError(f"No context candidates for {sample_id}")
    expanded = pd.concat(candidates, ignore_index=True)
    lookup_columns = [
        "patch_id", "core_row_start_bin", "offset_bins",
        "context_row_start_bin", "context_row_end_bin",
        "context_col_start_bin", "context_col_end_bin",
        "core_row_end_bin", "core_col_start_bin", "core_col_end_bin",
    ]
    expanded = expanded.merge(
        patch_lookup[lookup_columns],
        on=["core_row_start_bin", "offset_bins"],
        how="left",
        validate="many_to_one",
    )
    expanded = expanded.loc[expanded["patch_id"].notna()].copy()
    inside = (
        expanded["_bin1"].ge(expanded["context_row_start_bin"])
        & expanded["_bin1"].lt(expanded["context_row_end_bin"])
        & expanded["_bin2"].ge(expanded["context_col_start_bin"])
        & expanded["_bin2"].lt(expanded["context_col_end_bin"])
    )
    expanded = expanded.loc[inside].copy()
    expanded = expanded.drop_duplicates(["patch_id", "sample_id", *BEDPE], keep="first")

    owner_row = (bin1 // core) * core
    owner_offset = ((bin2 - owner_row) // core) * core
    owner_keys = pd.DataFrame(
        {"core_row_start_bin": owner_row, "offset_bins": owner_offset}
    ).drop_duplicates()
    owner_check = owner_keys.merge(
        patch_lookup[["core_row_start_bin", "offset_bins", "patch_id"]],
        on=["core_row_start_bin", "offset_bins"],
        how="left",
        validate="many_to_one",
    )
    if owner_check["patch_id"].isna().any():
        raise RuntimeError(f"Unowned 3-Mb significant pixels for {sample_id}")

    expanded = expanded.merge(
        assignment_lookup[
            ["patch_id", "sample_id", "cluster_id", "assignment_status", "available"]
        ],
        on=["patch_id", "sample_id"],
        how="left",
        validate="many_to_one",
    )
    if expanded["cluster_id"].isna().any():
        raise RuntimeError(f"Missing context assignment for {sample_id}")
    if expanded["available"].isna().any():
        raise RuntimeError(f"Missing context availability for {sample_id}")
    all_copy_counts = expanded.groupby("_source_row").size()
    if len(all_copy_counts) != len(working):
        raise RuntimeError(f"At least one significant pixel has no context for {sample_id}")
    n_context_before = len(expanded)
    availability_mask = expanded["available"].map(
        lambda value: str(value).strip().lower() == "true"
    )
    expanded = expanded.loc[availability_mask].copy()
    available_copy_counts = expanded.groupby("_source_row").size()
    qc = {
        "n_filtered_pixel_rows": int(len(working)),
        "n_unique_pixel_rows": int(len(working)),
        "n_context_pixel_rows_before_availability": int(n_context_before),
        "n_context_pixel_rows": int(len(expanded)),
        "n_context_rows_skipped_unavailable": int(n_context_before - len(expanded)),
        "n_unique_pixels_with_available_context": int(len(available_copy_counts)),
        "n_unique_pixels_without_available_context": int(len(working) - len(available_copy_counts)),
        "maximum_context_copies": int(available_copy_counts.max()) if len(available_copy_counts) else 0,
    }
    return expanded.drop(columns=["_source_row"]), qc


def representative_is_core_owned(representative: pd.Series, patch: pd.Series, resolution: int) -> bool:
    bin1 = int(representative["start1"]) // resolution
    bin2 = int(representative["start2"]) // resolution
    return bool(
        int(patch.core_row_start_bin) <= bin1 < int(patch.core_row_end_bin)
        and int(patch.core_col_start_bin) <= bin2 < int(patch.core_col_end_bin)
    )


class ChromOE:
    """Read durable O/E and chromosome-wide expected caches for one chromosome."""

    def __init__(self, root: Path, sample_ids: list[str], chrom: str):
        self.root = root
        self.sample_ids = sample_ids
        self.chrom = chrom
        self.stack = ExitStack()
        self.handles: list[h5py.File] = []
        self.rows: dict[int, int] = {}
        self.expected: list[np.ndarray] = []

    def __enter__(self) -> "ChromOE":
        reference_indices = None
        for sample_id in self.sample_ids:
            path = self.root / sample_id / f"{self.chrom}.h5"
            handle = self.stack.enter_context(h5py.File(path, "r"))
            indices = np.asarray(handle["patch_index"], dtype=np.int64)
            if reference_indices is None:
                reference_indices = indices
                self.rows = {int(value): index for index, value in enumerate(indices)}
            elif not np.array_equal(reference_indices, indices):
                raise RuntimeError(f"O/E patch-index mismatch: {path}")
            self.handles.append(handle)
            self.expected.append(np.asarray(handle["expected"], dtype=np.float64))
        return self

    def __exit__(self, *args) -> None:
        self.stack.close()

    def load_matrices(self, patch_index: int, sample_indices: set[int]) -> dict[int, np.ndarray]:
        if patch_index not in self.rows:
            raise RuntimeError(f"O/E cache lacks patch_index={patch_index}")
        row = self.rows[patch_index]
        return {
            index: np.asarray(self.handles[index]["oe"][row], dtype=np.float32)
            for index in sorted(sample_indices)
        }


def choose_official_representative(
    coordinates: pd.DataFrame,
    evidence: pd.DataFrame,
    patch: pd.Series,
    matrices: dict[int, np.ndarray],
    expected: list[np.ndarray],
    sample_to_index: dict[str, int],
    resolution: int,
) -> tuple[pd.Series, float, list[str]]:
    """Stable first argmax of supporting-sample balanced contact sum."""
    supporting = sorted(evidence["sample_id"].astype(str).unique())
    indices = [sample_to_index[sample_id] for sample_id in supporting]
    candidates = coordinates[BEDPE].drop_duplicates().sort_values(BEDPE, kind="stable").reset_index(drop=True)
    bin1 = candidates["start1"].to_numpy(np.int64) // resolution
    bin2 = candidates["start2"].to_numpy(np.int64) // resolution
    rows = bin1 - int(patch.context_row_start_bin)
    columns = bin2 - int(patch.context_col_start_bin)
    distances = np.abs(bin2 - bin1)
    if np.any(rows < 0) or np.any(columns < 0) or np.any(rows >= 224) or np.any(columns >= 224):
        raise RuntimeError(f"Candidate outside context: {patch.patch_id}")
    scores = np.zeros(len(candidates), dtype=np.float64)
    finite_any = np.zeros(len(candidates), dtype=bool)
    for index in indices:
        values = matrices[index][rows, columns].astype(np.float64) * expected[index][distances]
        finite = np.isfinite(values)
        scores[finite] += values[finite]
        finite_any |= finite
    scores[~finite_any] = np.nan
    if np.isfinite(scores).any():
        maximum = float(np.nanmax(scores))
        chosen = candidates.loc[scores == maximum].iloc[0]
    else:
        maximum = math.nan
        chosen = candidates.iloc[0]
    return chosen, maximum, supporting


def process_chromosome(
    chrom: str,
    chrom_patches: pd.DataFrame,
    chrom_assignments: pd.DataFrame,
    sample_ids: list[str],
    config: dict,
    dots_dir: Path,
    oe_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    resolution = int(config["resolution"])
    core = int(config["core_bins"])
    halo = int(config["halo_bins"])
    maximum = int(config["max_distance_bins"])
    radius = int(config["dots_clustering_radius"])
    threshold = float(config["orphan_fdr_threshold"])
    patch_lookup = chrom_patches.copy()
    patch_by_id = patch_lookup.set_index("patch_id", drop=False)
    availability_mask = chrom_assignments["available"].map(
        lambda value: str(value).strip().lower() == "true"
    )
    available_assignments = chrom_assignments.loc[availability_mask].copy()
    membership = (
        available_assignments.groupby("cluster_id")["sample_id"]
        .agg(lambda values: sorted(set(values.astype(str))))
        .to_dict()
    )
    sample_to_index = {sample_id: index for index, sample_id in enumerate(sample_ids)}
    context_frames: list[pd.DataFrame] = []
    n_source_rows = 0
    n_filtered_rows = 0
    n_context_rows_before_availability = 0
    n_context_rows_skipped_unavailable = 0
    n_unique_pixels_with_available_context = 0
    n_unique_pixels_without_available_context = 0
    maximum_context_copies = 0
    for completed, sample_id in enumerate(sample_ids, 1):
        path = dots_dir / "pixels" / sample_id / f"{chrom}.enriched_pixels.tsv.gz"
        frame = pd.read_csv(path, sep="\t")
        n_source_rows += len(frame)
        assignment_lookup = chrom_assignments.loc[
            chrom_assignments["sample_id"].eq(sample_id),
            ["patch_id", "sample_id", "cluster_id", "assignment_status", "available"],
        ]
        expanded, sample_qc = expand_sample_pixels_to_contexts(
            frame, sample_id, patch_lookup, assignment_lookup,
            resolution, core, halo, maximum,
        )
        n_filtered_rows += int(sample_qc["n_filtered_pixel_rows"])
        n_context_rows_before_availability += int(
            sample_qc["n_context_pixel_rows_before_availability"]
        )
        n_context_rows_skipped_unavailable += int(
            sample_qc["n_context_rows_skipped_unavailable"]
        )
        n_unique_pixels_with_available_context += int(
            sample_qc["n_unique_pixels_with_available_context"]
        )
        n_unique_pixels_without_available_context += int(
            sample_qc["n_unique_pixels_without_available_context"]
        )
        maximum_context_copies = max(maximum_context_copies, sample_qc["maximum_context_copies"])
        if not expanded.empty:
            context_frames.append(expanded)
        if completed % 25 == 0 or completed == len(sample_ids):
            print(f"[group-unionloops] {chrom} context-map {completed}/{len(sample_ids)}", flush=True)

    all_context = pd.concat(context_frames, ignore_index=True) if context_frames else pd.DataFrame()
    loop_rows: list[dict] = []
    evidence_parts: list[pd.DataFrame] = []
    n_context_components = 0
    n_noncore_components = 0
    decision_counts: dict[str, int] = {}
    with ChromOE(oe_dir, sample_ids, chrom) as oe:
        if not all_context.empty:
            for completed, (patch_id_value, patch_evidence) in enumerate(
                all_context.groupby("patch_id", sort=False, observed=True), 1
            ):
                patch = patch_by_id.loc[str(patch_id_value)]
                patch_sample_indices = {
                    sample_to_index[sample_id]
                    for sample_id in patch_evidence["sample_id"].astype(str).unique()
                }
                matrices = oe.load_matrices(int(patch.patch_index), patch_sample_indices)
                for cluster_id, group in patch_evidence.groupby("cluster_id", sort=False, observed=True):
                    pooled = group[BEDPE].drop_duplicates().copy()
                    clustered = cluster_pixels(pooled, radius)
                    labelled = group.merge(
                        clustered[BEDPE + ["c_label"]],
                        on=BEDPE,
                        how="left",
                        validate="many_to_one",
                    )
                    component_rows: list[dict] = []
                    component_evidence: dict[int, pd.DataFrame] = {}
                    for label, coordinates in clustered.groupby("c_label", sort=False):
                        n_context_components += 1
                        evidence = labelled.loc[labelled["c_label"].eq(label)].copy()
                        representative, balanced_sum, supporting = choose_official_representative(
                            coordinates, evidence, patch, matrices, oe.expected,
                            sample_to_index, resolution,
                        )
                        best_q, orphan_sum = q_metrics(evidence)
                        component_rows.append(
                            {
                                "c_label": int(label),
                                **{column: representative[column] for column in BEDPE},
                                "component_start1": int(coordinates["start1"].min()),
                                "component_end1": int(coordinates["end1"].max()),
                                "component_start2": int(coordinates["start2"].min()),
                                "component_end2": int(coordinates["end2"].max()),
                                "supporting_samples": "&".join(supporting),
                                "n_supporting_samples": int(len(supporting)),
                                "n_enriched_coordinates": int(len(coordinates)),
                                "n_sample_pixel_evidence": int(len(evidence)),
                                "representative_balanced_sum": balanced_sum,
                                "best_input_qvalue": best_q,
                                "orphan_qsum": orphan_sum,
                            }
                        )
                        component_evidence[int(label)] = evidence
                    components = annotate_group_singleton_filter(
                        pd.DataFrame(component_rows), threshold, resolution
                    )
                    for row in components.itertuples(index=False):
                        decision = str(row.unionloops_filter_decision)
                        decision_counts[decision] = decision_counts.get(decision, 0) + 1
                        representative = pd.Series({column: getattr(row, column) for column in BEDPE})
                        if not representative_is_core_owned(representative, patch, resolution):
                            n_noncore_components += 1
                            continue
                        identifier = make_group_loop_id(
                            str(patch_id_value), str(cluster_id), chrom,
                            int(row.start1), int(row.start2),
                        )
                        bin1 = int(row.start1) // resolution
                        bin2 = int(row.start2) // resolution
                        edge1 = min(
                            bin1 - int(patch.core_row_start_bin),
                            int(patch.core_row_end_bin) - 1 - bin1,
                        )
                        edge2 = min(
                            bin2 - int(patch.core_col_start_bin),
                            int(patch.core_col_end_bin) - 1 - bin2,
                        )
                        evidence = component_evidence[int(row.c_label)]
                        group_members = membership[str(cluster_id)]
                        record = {
                            "group_loop_id": identifier,
                            "patch_id": str(patch_id_value),
                            "cluster_id": str(cluster_id),
                            **{column: getattr(row, column) for column in BEDPE},
                            "distance_bp": int(row.start2 - row.start1),
                            "component_start1": int(row.component_start1),
                            "component_end1": int(row.component_end1),
                            "component_start2": int(row.component_start2),
                            "component_end2": int(row.component_end2),
                            "cluster_samples": "&".join(group_members),
                            "n_cluster_samples": int(len(group_members)),
                            "supporting_samples": str(row.supporting_samples),
                            "n_supporting_samples": int(row.n_supporting_samples),
                            "n_enriched_coordinates": int(row.n_enriched_coordinates),
                            "n_sample_pixel_evidence": int(row.n_sample_pixel_evidence),
                            "representative_balanced_sum": float(row.representative_balanced_sum),
                            "representative_score_mode": REPRESENTATIVE_SCORE_MODE,
                            "best_input_qvalue": float(row.best_input_qvalue),
                            "orphan_qsum": float(row.orphan_qsum),
                            "unionloops_singleton": bool(row.unionloops_singleton),
                            "shares_nonsingleton_anchor": bool(row.shares_nonsingleton_anchor),
                            "library_specific_singleton": bool(row.library_specific_singleton),
                            "passes_orphan_fdr": bool(row.passes_orphan_fdr),
                            "passes_unionloops_filter": bool(row.passes_unionloops_filter),
                            "unionloops_filter_decision": decision,
                            "singleton_filter_version": SINGLETON_FILTER_VERSION,
                            "representative_in_core": True,
                            "core_edge_distance_anchor1_bins": int(edge1),
                            "core_edge_distance_anchor2_bins": int(edge2),
                            "assignment_statuses": "&".join(
                                sorted(evidence["assignment_status"].astype(str).unique())
                            ),
                        }
                        loop_rows.append(record)
                        selected = evidence[["patch_id", "cluster_id", "assignment_status", "sample_id", *BEDPE, "balanced_observed", *Q_COLUMNS]].copy()
                        selected.insert(0, "group_loop_id", identifier)
                        selected = selected.rename(columns={
                            "chrom1": "pixel_chrom1", "start1": "pixel_start1", "end1": "pixel_end1",
                            "chrom2": "pixel_chrom2", "start2": "pixel_start2", "end2": "pixel_end2",
                        })
                        evidence_parts.append(selected[EVIDENCE_COLUMNS])
                if completed % 500 == 0:
                    print(
                        f"[group-unionloops] {chrom} patches={completed} loops={len(loop_rows):,}",
                        flush=True,
                    )
    loops = pd.DataFrame(loop_rows, columns=GROUP_LOOP_COLUMNS)
    evidence = pd.concat(evidence_parts, ignore_index=True) if evidence_parts else pd.DataFrame(columns=EVIDENCE_COLUMNS)
    qc = {
        "chrom": chrom,
        "n_input_significant_pixel_rows": int(n_source_rows),
        "n_filtered_unique_sample_pixel_rows": int(n_filtered_rows),
        "n_context_sample_pixel_rows_before_availability": int(
            n_context_rows_before_availability
        ),
        "n_context_sample_pixel_rows": int(len(all_context)),
        "n_context_rows_skipped_unavailable": int(n_context_rows_skipped_unavailable),
        "n_unique_pixels_with_available_context": int(
            n_unique_pixels_with_available_context
        ),
        "n_unique_pixels_without_available_context": int(
            n_unique_pixels_without_available_context
        ),
        "context_duplication_factor": float(len(all_context) / n_filtered_rows) if n_filtered_rows else 0.0,
        "maximum_context_copies": int(maximum_context_copies),
        "n_context_birch_components": int(n_context_components),
        "n_noncore_representative_components_discarded": int(n_noncore_components),
        "n_group_loops_all": int(len(loops)),
        "n_group_loops_unionloops_pass": int(loops["passes_unionloops_filter"].sum()) if len(loops) else 0,
        "n_group_loops_shared2": int((loops["passes_unionloops_filter"] & loops["n_supporting_samples"].ge(2)).sum()) if len(loops) else 0,
        "n_group_loop_evidence_rows": int(len(evidence)),
        "birch_passes_per_group_call": 1,
        "cross_group_merging_performed": False,
        "singleton_decision_counts_all_context_components": decision_counts,
    }
    return loops, evidence, qc


def initialize_aggregation_worker(context: dict) -> None:
    global _AGGREGATION_CONTEXT
    _AGGREGATION_CONTEXT = context


def process_and_write_chromosome(chrom: str) -> dict:
    """Process one independently checkpointed chromosome in a worker."""
    if _AGGREGATION_CONTEXT is None:
        raise RuntimeError("Aggregation worker was not initialized")
    context = _AGGREGATION_CONTEXT
    patches = context["patches"]
    assignments = context["assignments"]
    chrom_patches = patches.iloc[context["patch_positions"][chrom]].copy()
    chrom_assignments = assignments.iloc[context["assignment_positions"][chrom]].copy()
    loops, evidence, qc = process_chromosome(
        chrom,
        chrom_patches,
        chrom_assignments,
        context["sample_ids"],
        context["config"],
        Path(context["dots_dir"]),
        Path(context["oe_dir"]),
    )
    loop_dir = Path(context["loop_dir"])
    output = loop_dir / "group_by_chrom" / f"{chrom}.group_loops.tsv.gz"
    evidence_path = loop_dir / "group_by_chrom" / f"{chrom}.group_evidence.tsv.gz"
    meta_path = loop_dir / "group_by_chrom" / f"{chrom}.json"
    atomic_write_table(loops, output)
    atomic_write_table(evidence, evidence_path)
    meta = {
        "status": "pass",
        "aggregation_version": AGGREGATION_VERSION,
        "config_sha256": str(context["config"]["config_sha256"]),
        "assignments_sha256": context["assignments_sha256"],
        "dots_qc_sha256": context["dots_qc_sha256"],
        "group_loops_path": str(output),
        "group_evidence_path": str(evidence_path),
        **qc,
    }
    atomic_write_json(meta_path, meta)
    return meta


def main() -> None:
    args = parse_args()
    args.loop_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    dots_qc = json.loads((args.result_dir / "enriched_pixel_stage_qc.json").read_text())
    if dots_qc.get("status") != "pass":
        raise RuntimeError("Full dots stage is not complete")
    if config.get("local_unionloops_mode") != "dtc_group_pool_then_single_birch_then_112_core_emit":
        raise RuntimeError("Effective config does not authorize independent group UnionLoops")
    if config.get("representative_score_mode") != REPRESENTATIVE_SCORE_MODE:
        raise RuntimeError("Effective config does not authorize official representative scoring")
    if config.get("unavailable_patch_policy") != "exclude_sample_patch_from_unionloops":
        raise RuntimeError("Effective config does not authorize the UnionLoops availability gate")
    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    patches = pd.read_csv(args.result_dir / "patch_manifest.tsv", sep="\t")
    assignments = pd.read_csv(args.result_dir / "cluster_assignments.tsv.gz", sep="\t")
    assignments_sha256 = file_sha256(args.result_dir / "cluster_assignments.tsv.gz")
    dots_qc_sha256 = file_sha256(args.result_dir / "enriched_pixel_qc.tsv")
    sample_ids = manifest["sample_id"].astype(str).tolist()
    index_by_chrom: dict[str, dict] = {}
    pending: list[str] = []
    for chrom, chrom_patches in patches.groupby("chrom", sort=False):
        chrom = str(chrom)
        output = args.loop_dir / "group_by_chrom" / f"{chrom}.group_loops.tsv.gz"
        evidence_path = args.loop_dir / "group_by_chrom" / f"{chrom}.group_evidence.tsv.gz"
        meta_path = args.loop_dir / "group_by_chrom" / f"{chrom}.json"
        if not args.force and output.is_file() and evidence_path.is_file() and meta_path.is_file():
            meta = json.loads(meta_path.read_text())
            if (
                meta.get("status") == "pass"
                and meta.get("aggregation_version") == AGGREGATION_VERSION
                and meta.get("config_sha256") == config["config_sha256"]
                and meta.get("assignments_sha256") == assignments_sha256
                and meta.get("dots_qc_sha256") == dots_qc_sha256
            ):
                index_by_chrom[chrom] = meta
                print(f"[group-unionloops] reuse {chrom}", flush=True)
                continue
        pending.append(chrom)

    if pending:
        patch_chrom = patches["chrom"].astype(str).to_numpy()
        assignment_chrom = assignments["chrom"].astype(str).to_numpy()
        context = {
            "patches": patches,
            "assignments": assignments,
            "patch_positions": {
                chrom: np.flatnonzero(patch_chrom == chrom) for chrom in pending
            },
            "assignment_positions": {
                chrom: np.flatnonzero(assignment_chrom == chrom) for chrom in pending
            },
            "sample_ids": sample_ids,
            "config": config,
            "dots_dir": str(args.dots_dir),
            "oe_dir": str(args.oe_dir),
            "loop_dir": str(args.loop_dir),
            "assignments_sha256": assignments_sha256,
            "dots_qc_sha256": dots_qc_sha256,
        }
        workers = max(1, min(int(args.workers), len(pending), os.cpu_count() or 1))
        print(
            f"[group-unionloops] chromosome workers={workers} pending={len(pending)}",
            flush=True,
        )
        if workers == 1:
            initialize_aggregation_worker(context)
            for completed, chrom in enumerate(pending, 1):
                index_by_chrom[chrom] = process_and_write_chromosome(chrom)
                print(
                    f"[group-unionloops] chromosome {completed}/{len(pending)} complete: {chrom}",
                    flush=True,
                )
        else:
            # Linux fork shares the large assignment table copy-on-write instead of
            # serializing it once per chromosome. Workers only copy their chromosome.
            mp_context = multiprocessing.get_context("fork")
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=workers,
                mp_context=mp_context,
                initializer=initialize_aggregation_worker,
                initargs=(context,),
            ) as executor:
                futures = {
                    executor.submit(process_and_write_chromosome, chrom): chrom
                    for chrom in pending
                }
                for completed, future in enumerate(
                    concurrent.futures.as_completed(futures), 1
                ):
                    chrom = futures[future]
                    try:
                        index_by_chrom[chrom] = future.result()
                    except Exception as error:
                        raise RuntimeError(
                            f"Group UnionLoops failed for {chrom}: {error}"
                        ) from error
                    print(
                        f"[group-unionloops] chromosome {completed}/{len(pending)} "
                        f"complete: {chrom}",
                        flush=True,
                    )
    chromosome_order = patches["chrom"].astype(str).drop_duplicates().tolist()
    index_rows = [index_by_chrom[chrom] for chrom in chromosome_order]
    index = pd.DataFrame(index_rows)
    atomic_write_table(index, args.loop_dir / "group_unionloops_index.tsv")
    decision_counts: dict[str, int] = {}
    for counts in index["singleton_decision_counts_all_context_components"]:
        if isinstance(counts, str):
            counts = json.loads(counts.replace("'", '"'))
        for key, value in dict(counts).items():
            decision_counts[str(key)] = decision_counts.get(str(key), 0) + int(value)
    qc = {
        "status": "pass",
        "aggregation_version": AGGREGATION_VERSION,
        "n_chromosomes": int(len(index)),
        "n_input_significant_pixel_rows": int(index["n_input_significant_pixel_rows"].sum()),
        "n_filtered_unique_sample_pixel_rows": int(index["n_filtered_unique_sample_pixel_rows"].sum()),
        "n_context_sample_pixel_rows_before_availability": int(
            index["n_context_sample_pixel_rows_before_availability"].sum()
        ),
        "n_context_sample_pixel_rows": int(index["n_context_sample_pixel_rows"].sum()),
        "n_context_rows_skipped_unavailable": int(
            index["n_context_rows_skipped_unavailable"].sum()
        ),
        "n_unique_pixels_with_available_context": int(
            index["n_unique_pixels_with_available_context"].sum()
        ),
        "n_unique_pixels_without_available_context": int(
            index["n_unique_pixels_without_available_context"].sum()
        ),
        "n_context_birch_components": int(index["n_context_birch_components"].sum()),
        "n_noncore_representative_components_discarded": int(index["n_noncore_representative_components_discarded"].sum()),
        "n_group_loops_all": int(index["n_group_loops_all"].sum()),
        "n_group_loops_unionloops_pass": int(index["n_group_loops_unionloops_pass"].sum()),
        "n_group_loops_shared2": int(index["n_group_loops_shared2"].sum()),
        "n_group_loop_evidence_rows": int(index["n_group_loop_evidence_rows"].sum()),
        "birch_passes_per_group_call": 1,
        "cross_group_merging_performed": False,
        "unavailable_patch_policy": "exclude_sample_patch_from_unionloops",
        "representative_score_mode": REPRESENTATIVE_SCORE_MODE,
        "singleton_filter_scope": "within_patch_dtc_group_before_core_emission",
        "singleton_decision_counts_all_context_components": decision_counts,
        "assignments_sha256": assignments_sha256,
        "dots_qc_sha256": dots_qc_sha256,
    }
    atomic_write_json(args.result_dir / "group_unionloops_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
