#!/usr/bin/env python3
"""Label every map that supports a loop as Independent or Rescued.

Each available map is first called alone in every region with the rules used for joint calling: one 20-kb BIRCH
pass on its own significant pixels, selection of the representative pixel, singleton filtering, and emission from
the central 112 x 112-bin core. The components before and after filtering are both kept.

A map supports a loop when it contributed at least one significant pixel to the pooled cluster of that loop.

* Independent: the representative of a retained single-map call is one of the pixels of the pooled cluster.
* Rescued: the pooled cluster contains no retained single-map call of this map. The representative of the
  corresponding unfiltered single-map component is recorded when it exists.

The comparison uses cluster membership, as in the ``unionloops_paper`` code, and no distance between
representatives. Maps that belong to the local group but contributed no significant pixel are not listed.
The classification reads the significant pixels of the run and calls nothing again.

Outputs: support_classes.tsv.gz, single_map_calls.tsv.gz, single_map_components.tsv.gz, support_classes_qc.json.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import logging
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from cooltools.api.dotfinder import clust_2D_pixels


ANALYSIS_VERSION = "official_component_rescue_v3_prefilter_centroids"
PATCH_STRIDE_BP = 2_000_000
BEDPE = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
Q_COLUMNS = [
    "la_exp.lowleft.qval",
    "la_exp.donut.qval",
    "la_exp.vertical.qval",
    "la_exp.horizontal.qval",
]
INDEPENDENT_COLUMNS = [
    "independent_loop_id",
    "sample_id",
    "patch_id",
    "cluster_id",
    *BEDPE,
    "n_enriched_coordinates",
    "representative_balanced_observed",
    "unionloops_singleton",
    "shares_nonsingleton_anchor",
    "passes_orphan_fdr",
    "passes_independent_filter",
    "independent_filter_decision",
]

logging.getLogger().setLevel(logging.WARNING)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--dots-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def atomic_write_table(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    compression: dict[str, Any] | None = None
    if path.suffix == ".gz":
        compression = {"method": "gzip", "compresslevel": 1, "mtime": 0}
    frame.to_csv(temporary, sep="\t", index=False, compression=compression)
    temporary.replace(path)


def atomic_write_json(payload: dict[str, Any], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().isin({"true", "1", "yes"})


def canonical_bedpe(frame: pd.DataFrame) -> pd.DataFrame:
    output = frame.copy()
    for column in ["start1", "end1", "start2", "end2"]:
        output[column] = pd.to_numeric(output[column], errors="raise").astype(np.int64)
    swap = output["start1"].gt(output["start2"])
    if swap.any():
        left = output.loc[swap, ["chrom1", "start1", "end1"]].copy()
        output.loc[swap, ["chrom1", "start1", "end1"]] = output.loc[
            swap, ["chrom2", "start2", "end2"]
        ].to_numpy()
        output.loc[swap, ["chrom2", "start2", "end2"]] = left.to_numpy()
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
) -> pd.DataFrame:
    """Use the exact production 224-context/112-core geometry and availability gate."""
    if frame.empty:
        return frame.copy()
    working = canonical_bedpe(frame)
    bin1 = working["start1"].to_numpy(np.int64) // resolution
    bin2 = working["start2"].to_numpy(np.int64) // resolution
    distance = bin2 - bin1
    working = working.loc[(distance > 0) & (distance < maximum)].reset_index(drop=True)
    if working.empty:
        return working
    working["sample_id"] = sample_id
    working = working.drop_duplicates(["sample_id", *BEDPE], keep="first").reset_index(drop=True)
    bin1 = working["start1"].to_numpy(np.int64) // resolution
    bin2 = working["start2"].to_numpy(np.int64) // resolution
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
            if np.any(mask):
                part = working.loc[mask].copy()
                part["core_row_start_bin"] = row_start[mask]
                part["offset_bins"] = offset[mask]
                candidates.append(part)
    if not candidates:
        return working.iloc[:0].copy()
    expanded = pd.concat(candidates, ignore_index=True)
    lookup_columns = [
        "patch_id",
        "core_row_start_bin",
        "offset_bins",
        "context_row_start_bin",
        "context_row_end_bin",
        "context_col_start_bin",
        "context_col_end_bin",
        "core_row_end_bin",
        "core_col_start_bin",
        "core_col_end_bin",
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
    expanded = expanded.loc[inside].drop_duplicates(
        ["patch_id", "sample_id", *BEDPE], keep="first"
    )
    expanded = expanded.merge(
        assignment_lookup[["patch_id", "sample_id", "cluster_id", "available"]],
        on=["patch_id", "sample_id"],
        how="left",
        validate="many_to_one",
    )
    if expanded["cluster_id"].isna().any() or expanded["available"].isna().any():
        raise RuntimeError(f"Missing patch assignment for {sample_id}")
    expanded = expanded.loc[as_bool(expanded["available"])].copy()
    return expanded.drop(columns=["_bin1", "_bin2"])


def cluster_coordinates(frame: pd.DataFrame, radius: int) -> pd.DataFrame:
    coordinates = frame.sort_values(BEDPE, kind="stable").reset_index(drop=True).copy()
    if len(coordinates) == 1:
        coordinates["c_label"] = 0
        coordinates["c_size"] = 1
        return coordinates
    clustered = clust_2D_pixels(
        coordinates,
        threshold_cluster=radius,
        bin1_id_name="start1",
        bin2_id_name="start2",
    )
    coordinates["c_label"] = clustered["c_label"].to_numpy(np.int64)
    coordinates["c_size"] = clustered["c_size"].to_numpy(np.int64)
    return coordinates


def component_table(frame: pd.DataFrame, radius: int, resolution: int, threshold: float) -> pd.DataFrame:
    unique = frame.drop_duplicates(BEDPE, keep="first").copy()
    clustered = cluster_coordinates(unique, radius)
    rows: list[dict[str, Any]] = []
    for label, component in clustered.groupby("c_label", sort=False):
        ranked = component.copy()
        ranked["_score"] = pd.to_numeric(
            ranked["balanced_observed"], errors="coerce"
        ).fillna(-np.inf)
        ranked = ranked.sort_values(
            ["_score", *BEDPE],
            ascending=[False, True, True, True, True, True, True],
            kind="stable",
        )
        representative = ranked.iloc[0]
        qvalues = component[Q_COLUMNS].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        qsums = np.sum(qvalues, axis=1)
        finite_qsums = qsums[np.isfinite(qsums)]
        rows.append(
            {
                "c_label": int(label),
                **{column: representative[column] for column in BEDPE},
                "component_start1": int(component["start1"].min()),
                "component_end1": int(component["end1"].max()),
                "component_start2": int(component["start2"].min()),
                "component_end2": int(component["end2"].max()),
                "n_enriched_coordinates": int(len(component)),
                "representative_balanced_observed": float(
                    representative["balanced_observed"]
                ),
                "orphan_qsum": float(np.min(finite_qsums)) if len(finite_qsums) else np.nan,
            }
        )
    components = pd.DataFrame(rows)
    components["unionloops_singleton"] = (
        components["component_end1"] - components["component_start1"] == resolution
    ) & (
        components["component_end2"] - components["component_start2"] == resolution
    )
    components["shares_nonsingleton_anchor"] = False
    nonsingletons = components.loc[~components["unionloops_singleton"]]
    for index in components.index[components["unionloops_singleton"]]:
        row = components.loc[index]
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
        components.loc[index, "shares_nonsingleton_anchor"] = bool((left | right).any())
    components.loc[~components["unionloops_singleton"], "shares_nonsingleton_anchor"] = True
    components["passes_orphan_fdr"] = pd.to_numeric(
        components["orphan_qsum"], errors="coerce"
    ).le(threshold)
    singleton_keep = (
        components["unionloops_singleton"]
        & components["shares_nonsingleton_anchor"]
        & components["passes_orphan_fdr"]
    )
    components["passes_independent_filter"] = (
        ~components["unionloops_singleton"] | singleton_keep
    )
    components["independent_filter_decision"] = np.select(
        [
            ~components["unionloops_singleton"],
            singleton_keep,
            components["unionloops_singleton"] & ~components["shares_nonsingleton_anchor"],
        ],
        [
            "nonsingleton_keep",
            "singleton_keep_orphan_fdr",
            "singleton_drop_no_shared_anchor",
        ],
        default="singleton_drop_orphan_fdr",
    )
    return components


def component_table_batch(
    frame: pd.DataFrame,
    radius: int,
    resolution: int,
    threshold: float,
) -> pd.DataFrame:
    """Cluster many patches with fewer BIRCH calls, exactly preserving results.

    Small patches are packed into chunks containing at most 50 input pixels,
    equal to sklearn BIRCH's default branching factor.  Such a chunk cannot
    split its root node.  Each patch receives a 1-Gb coordinate translation,
    so cross-patch merging is impossible and within-patch distances/order are
    unchanged.  Patches with >50 pixels are run alone with the official
    function.  This retains the exact per-patch BIRCH partition while reducing
    estimator initialization overhead.
    """
    if frame.empty:
        return pd.DataFrame()
    unique = frame.drop_duplicates(["patch_id", *BEDPE], keep="first").copy()
    unique["patch_id"] = unique["patch_id"].astype(str)
    unique = unique.sort_values(["patch_id", *BEDPE], kind="stable").reset_index(drop=True)
    patch_indices = [
        group.index.to_numpy(np.int64)
        for _, group in unique.groupby("patch_id", sort=False, observed=True)
    ]
    chunks: list[list[np.ndarray]] = []
    current: list[np.ndarray] = []
    current_size = 0
    for indices in patch_indices:
        if len(indices) > 50:
            if current:
                chunks.append(current)
                current = []
                current_size = 0
            chunks.append([indices])
        else:
            if current and current_size + len(indices) > 50:
                chunks.append(current)
                current = []
                current_size = 0
            current.append(indices)
            current_size += len(indices)
    if current:
        chunks.append(current)

    unique["c_label"] = -1
    unique["c_size"] = -1
    for patch_groups in chunks:
        indices = np.concatenate(patch_groups)
        current_frame = unique.loc[indices].copy()
        encoded_start1 = pd.Series(index=current_frame.index, dtype=np.int64)
        encoded_start2 = pd.Series(index=current_frame.index, dtype=np.int64)
        for code, group_indices in enumerate(patch_groups):
            group = current_frame.loc[group_indices]
            encoded_start1.loc[group_indices] = (
                group["start1"].to_numpy(np.int64)
                - int(group["start1"].min())
                + code * PATCH_STRIDE_BP
            )
            encoded_start2.loc[group_indices] = (
                group["start2"].to_numpy(np.int64)
                - int(group["start2"].min())
                + code * PATCH_STRIDE_BP
            )
        current_frame["_encoded_start1"] = encoded_start1.astype(np.int64)
        current_frame["_encoded_start2"] = encoded_start2.astype(np.int64)
        if len(current_frame) == 1:
            labels = np.zeros(1, dtype=np.int64)
            sizes = np.ones(1, dtype=np.int64)
        else:
            clustered = clust_2D_pixels(
                current_frame,
                threshold_cluster=radius,
                bin1_id_name="_encoded_start1",
                bin2_id_name="_encoded_start2",
            )
            labels = clustered["c_label"].to_numpy(np.int64)
            sizes = clustered["c_size"].to_numpy(np.int64)
        unique.loc[current_frame.index, "c_label"] = labels
        unique.loc[current_frame.index, "c_size"] = sizes
    if unique["c_label"].lt(0).any():
        raise RuntimeError("Internal error: unclustered independent pixel")

    rows: list[dict[str, Any]] = []
    for (patch_id, label), component in unique.groupby(
        ["patch_id", "c_label"], sort=False, observed=True
    ):
        ranked = component.copy()
        ranked["_score"] = pd.to_numeric(
            ranked["balanced_observed"], errors="coerce"
        ).fillna(-np.inf)
        ranked = ranked.sort_values(
            ["_score", *BEDPE],
            ascending=[False, True, True, True, True, True, True],
            kind="stable",
        )
        representative = ranked.iloc[0]
        qvalues = component[Q_COLUMNS].apply(pd.to_numeric, errors="coerce").to_numpy(float)
        qsums = np.sum(qvalues, axis=1)
        finite_qsums = qsums[np.isfinite(qsums)]
        rows.append(
            {
                "patch_id": str(patch_id),
                "c_label": int(label),
                **{column: representative[column] for column in BEDPE},
                "component_start1": int(component["start1"].min()),
                "component_end1": int(component["end1"].max()),
                "component_start2": int(component["start2"].min()),
                "component_end2": int(component["end2"].max()),
                "n_enriched_coordinates": int(len(component)),
                "representative_balanced_observed": float(
                    representative["balanced_observed"]
                ),
                "orphan_qsum": (
                    float(np.min(finite_qsums)) if len(finite_qsums) else np.nan
                ),
            }
        )
    components = pd.DataFrame(rows)
    if components.empty:
        return components
    components["unionloops_singleton"] = (
        components["component_end1"] - components["component_start1"] == resolution
    ) & (
        components["component_end2"] - components["component_start2"] == resolution
    )
    components["shares_nonsingleton_anchor"] = False
    # The corrected singleton filter is patch-local.  Running it separately by
    # patch prevents an anchor in another context from rescuing a singleton.
    for _, patch_components in components.groupby("patch_id", sort=False, observed=True):
        nonsingletons = patch_components.loc[~patch_components["unionloops_singleton"]]
        singleton_indices = patch_components.index[patch_components["unionloops_singleton"]]
        for index in singleton_indices:
            row = components.loc[index]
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
            components.loc[index, "shares_nonsingleton_anchor"] = bool((left | right).any())
        components.loc[nonsingletons.index, "shares_nonsingleton_anchor"] = True
    components["passes_orphan_fdr"] = pd.to_numeric(
        components["orphan_qsum"], errors="coerce"
    ).le(threshold)
    singleton_keep = (
        components["unionloops_singleton"]
        & components["shares_nonsingleton_anchor"]
        & components["passes_orphan_fdr"]
    )
    components["passes_independent_filter"] = (
        ~components["unionloops_singleton"] | singleton_keep
    )
    components["independent_filter_decision"] = np.select(
        [
            ~components["unionloops_singleton"],
            singleton_keep,
            components["unionloops_singleton"] & ~components["shares_nonsingleton_anchor"],
        ],
        [
            "nonsingleton_keep",
            "singleton_keep_orphan_fdr",
            "singleton_drop_no_shared_anchor",
        ],
        default="singleton_drop_orphan_fdr",
    )
    return components


def representative_in_core(row: pd.Series, patch: pd.Series, resolution: int) -> bool:
    bin1 = int(row.start1) // resolution
    bin2 = int(row.start2) // resolution
    return bool(
        int(patch.core_row_start_bin) <= bin1 < int(patch.core_row_end_bin)
        and int(patch.core_col_start_bin) <= bin2 < int(patch.core_col_end_bin)
    )


def independent_loop_id(sample_id: str, patch_id: str, start1: int, start2: int) -> str:
    value = f"{sample_id}\0{patch_id}\0{start1}\0{start2}"
    return "independent_" + hashlib.sha1(value.encode()).hexdigest()[:18]


def process_chromosome(
    chrom: str,
    patches: pd.DataFrame,
    assignments: pd.DataFrame,
    required_pairs: pd.DataFrame,
    sample_ids: list[str],
    dots_dir: Path,
    config: dict[str, Any],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    resolution = int(config["resolution"])
    core = int(config["core_bins"])
    halo = int(config["halo_bins"])
    maximum = int(config["max_distance_bins"])
    radius = int(config["dots_clustering_radius"])
    threshold = float(config["orphan_fdr_threshold"])
    patch_by_id = patches.set_index("patch_id", drop=False)
    output_rows: list[dict[str, Any]] = []
    n_context_rows = 0
    n_components = 0
    decision_counts: dict[str, int] = {}
    required_by_sample = {
        str(sample_id): set(frame["patch_id"].astype(str))
        for sample_id, frame in required_pairs.groupby("sample_id", sort=False)
    }
    for completed, sample_id in enumerate(sample_ids, 1):
        required_patch_ids = required_by_sample.get(sample_id, set())
        if not required_patch_ids:
            continue
        pixel_path = dots_dir / "pixels" / sample_id / f"{chrom}.enriched_pixels.tsv.gz"
        frame = pd.read_csv(pixel_path, sep="\t")
        sample_assignments = assignments.loc[
            assignments["sample_id"].eq(sample_id),
            ["patch_id", "sample_id", "cluster_id", "available"],
        ]
        expanded = expand_sample_pixels_to_contexts(
            frame,
            sample_id,
            patches,
            sample_assignments,
            resolution,
            core,
            halo,
            maximum,
        )
        n_context_rows += len(expanded)
        if expanded.empty:
            continue
        expanded = expanded.loc[expanded["patch_id"].astype(str).isin(required_patch_ids)].copy()
        if expanded.empty:
            continue
        cluster_counts = expanded.groupby("patch_id", observed=True)["cluster_id"].nunique()
        if cluster_counts.gt(1).any():
            bad_patch = str(cluster_counts.index[cluster_counts.gt(1)][0])
            raise RuntimeError(f"Non-unique DTC assignment for {sample_id}, {bad_patch}")
        cluster_by_patch = (
            expanded.groupby("patch_id", observed=True)["cluster_id"].first().astype(str).to_dict()
        )
        components = component_table_batch(expanded, radius, resolution, threshold)
        n_components += len(components)
        for patch_id, patch_components in components.groupby(
            "patch_id", sort=False, observed=True
        ):
            patch = patch_by_id.loc[str(patch_id)]
            for row in patch_components.itertuples(index=False):
                decision = str(row.independent_filter_decision)
                decision_counts[decision] = decision_counts.get(decision, 0) + 1
                row_series = pd.Series(row._asdict())
                if not representative_in_core(row_series, patch, resolution):
                    continue
                output_rows.append(
                    {
                        "independent_loop_id": independent_loop_id(
                            sample_id, str(patch_id), int(row.start1), int(row.start2)
                        ),
                        "sample_id": sample_id,
                        "patch_id": str(patch_id),
                        "cluster_id": str(cluster_by_patch[str(patch_id)]),
                        **{column: getattr(row, column) for column in BEDPE},
                        "n_enriched_coordinates": int(row.n_enriched_coordinates),
                        "representative_balanced_observed": float(
                            row.representative_balanced_observed
                        ),
                        "unionloops_singleton": bool(row.unionloops_singleton),
                        "shares_nonsingleton_anchor": bool(row.shares_nonsingleton_anchor),
                        "passes_orphan_fdr": bool(row.passes_orphan_fdr),
                        "passes_independent_filter": bool(row.passes_independent_filter),
                        "independent_filter_decision": decision,
                    }
                )
        if completed % 25 == 0 or completed == len(sample_ids):
            print(
                f"[support classes] {chrom} independent samples {completed}/{len(sample_ids)}",
                flush=True,
            )
    output = pd.DataFrame(output_rows, columns=INDEPENDENT_COLUMNS)
    qc = {
        "chrom": chrom,
        "n_context_sample_pixel_rows": int(n_context_rows),
        "n_independent_components": int(n_components),
        "n_core_owned_independent_components": int(len(output)),
        "n_retained_independent_calls": int(
            output["passes_independent_filter"].sum() if len(output) else 0
        ),
        "decision_counts": decision_counts,
    }
    return output, qc


def load_group_evidence(run_dir: Path, valid_loop_ids: set[str]) -> pd.DataFrame:
    pieces: list[pd.DataFrame] = []
    for index, chunk in enumerate(
        pd.read_csv(
            run_dir / "loops" / "group_loop_evidence.tsv.gz",
            sep="\t",
            usecols=[
                "group_loop_id",
                "patch_id",
                "cluster_id",
                "sample_id",
                "pixel_chrom1",
                "pixel_start1",
                "pixel_end1",
                "pixel_chrom2",
                "pixel_start2",
                "pixel_end2",
                "balanced_observed",
            ],
            chunksize=400_000,
        ),
        1,
    ):
        chunk = chunk.loc[chunk["group_loop_id"].astype(str).isin(valid_loop_ids)].copy()
        if not chunk.empty:
            pieces.append(chunk)
        if index % 10 == 0:
            print(f"[support classes] evidence chunks scanned: {index}", flush=True)
    if not pieces:
        raise RuntimeError("No group-loop evidence found for the passing catalog")
    evidence = pd.concat(pieces, ignore_index=True)
    evidence["balanced_observed"] = pd.to_numeric(
        evidence["balanced_observed"], errors="coerce"
    )
    return evidence


def match_single_map_components(
    loops: pd.DataFrame,
    independent_components: pd.DataFrame,
    evidence: pd.DataFrame,
) -> pd.DataFrame:
    association_columns = [
        "group_loop_id",
        "patch_id",
        "cluster_id",
        "chrom1",
        "start1",
        "start2",
        "n_cluster_samples",
        "n_supporting_samples",
        "supporting_samples",
        "unionloops_filter_decision",
    ]
    associations = loops[association_columns].copy()
    associations["sample_id"] = associations["supporting_samples"].astype(str).str.split("&")
    associations = associations.explode("sample_id", ignore_index=True)
    observed = associations.groupby("group_loop_id")["sample_id"].nunique()
    expected = loops.set_index("group_loop_id")["n_supporting_samples"].astype(int)
    if not observed.reindex(expected.index).eq(expected).all():
        raise RuntimeError("supporting_samples does not match n_supporting_samples")
    own_pixels = evidence.copy()
    own_pixels["_score"] = own_pixels["balanced_observed"].fillna(-np.inf)
    own_pixels = own_pixels.sort_values(
        ["group_loop_id", "sample_id", "_score", "pixel_start1", "pixel_start2"],
        ascending=[True, True, False, True, True],
        kind="stable",
    ).drop_duplicates(["group_loop_id", "sample_id"], keep="first")
    associations = associations.merge(
        own_pixels[
            [
                "group_loop_id",
                "sample_id",
                "pixel_start1",
                "pixel_start2",
                "balanced_observed",
            ]
        ],
        on=["group_loop_id", "sample_id"],
        how="left",
        validate="one_to_one",
    )
    if associations[["pixel_start1", "pixel_start2"]].isna().any().any():
        raise RuntimeError("Missing own significant-pixel evidence for a supporting sample")

    # Official comparison: assign each conventional representative to the
    # pooled enriched-pixel component by exact coordinate membership. The
    # 20-kb value defines the BIRCH components; it is not a second distance
    # threshold between two already-selected representative coordinates.
    pooled_coordinates = evidence[
        [
            "group_loop_id",
            "patch_id",
            "cluster_id",
            "pixel_chrom1",
            "pixel_start1",
            "pixel_end1",
            "pixel_chrom2",
            "pixel_start2",
            "pixel_end2",
        ]
    ].drop_duplicates()
    pooled_coordinates = pooled_coordinates.rename(
        columns={
            "pixel_chrom1": "chrom1",
            "pixel_start1": "start1",
            "pixel_end1": "end1",
            "pixel_chrom2": "chrom2",
            "pixel_start2": "start2",
            "pixel_end2": "end2",
        }
    )
    mapped = independent_components.merge(
        pooled_coordinates,
        on=["patch_id", "cluster_id", *BEDPE],
        how="inner",
        validate="many_to_many",
    )
    mapped["passes_independent_filter"] = as_bool(mapped["passes_independent_filter"])
    mapped["_score"] = pd.to_numeric(
        mapped["representative_balanced_observed"], errors="coerce"
    ).fillna(-np.inf)
    mapped = mapped.sort_values(
        [
            "group_loop_id",
            "sample_id",
            "passes_independent_filter",
            "_score",
            "start1",
            "start2",
        ],
        ascending=[True, True, False, False, True, True],
        kind="stable",
    )
    mapped_lookup = {
        (str(group_loop_id), str(sample_id)): frame.copy()
        for (group_loop_id, sample_id), frame in mapped.groupby(
            ["group_loop_id", "sample_id"], sort=False, observed=True
        )
    }
    records: list[dict[str, Any]] = []
    for completed, (sample_id, sample_associations) in enumerate(
        associations.groupby("sample_id", sort=False), 1
    ):
        for row in sample_associations.itertuples(index=False):
            candidates = mapped_lookup.get((str(row.group_loop_id), str(sample_id)))
            if candidates is None:
                retained = None
                prefilter = None
            else:
                passing = candidates.loc[candidates["passes_independent_filter"]]
                retained = passing.iloc[0] if len(passing) else None
                prefilter = candidates.iloc[0]
            is_independent = retained is not None
            before = retained if is_independent else prefilter
            paired_before = before is not None
            before_start1 = int(before.start1) if paired_before else np.nan
            before_start2 = int(before.start2) if paired_before else np.nan
            if is_independent:
                component_status = "retained_final_in_pooled_component"
                before_definition = "retained conventional centroid in pooled component"
            elif paired_before:
                component_status = "prefilter_only_in_pooled_component"
                before_definition = "pre-filter conventional centroid in pooled component"
            else:
                component_status = "no_prefilter_centroid_in_pooled_component"
                before_definition = "unavailable"
            records.append(
                {
                    "association_id": f"{sample_id}|{row.group_loop_id}",
                    "association_class": "Independent" if is_independent else "Rescued",
                    "sample_id": str(sample_id),
                    "group_loop_id": str(row.group_loop_id),
                    "patch_id": str(row.patch_id),
                    "cluster_id": str(row.cluster_id),
                    "chrom1": str(row.chrom1),
                    "before_start1": before_start1,
                    "before_start2": before_start2,
                    "after_start1": int(row.start1),
                    "after_start2": int(row.start2),
                    "before_coordinate_definition": before_definition,
                    "official_component_match_status": component_status,
                    "paired_before_available": paired_before,
                    "matched_independent_loop_id": (
                        str(before.independent_loop_id) if paired_before else ""
                    ),
                    "matched_independent_filter_decision": (
                        str(before.independent_filter_decision) if paired_before else ""
                    ),
                    "own_input_start1": int(row.pixel_start1),
                    "own_input_start2": int(row.pixel_start2),
                    "own_input_balanced_observed": float(row.balanced_observed),
                    "n_cluster_samples": int(row.n_cluster_samples),
                    "n_supporting_samples": int(row.n_supporting_samples),
                    "supporting_samples": str(row.supporting_samples),
                    "unionloops_filter_decision": str(row.unionloops_filter_decision),
                    "coordinate_changed": (
                        bool(
                            before_start1 != int(row.start1)
                            or before_start2 != int(row.start2)
                        )
                        if paired_before
                        else np.nan
                    ),
                    "anchor_shift_linf_bp": (
                        int(
                            max(
                                abs(before_start1 - int(row.start1)),
                                abs(before_start2 - int(row.start2)),
                            )
                        )
                        if paired_before
                        else np.nan
                    ),
                }
            )
        if completed % 20 == 0:
            print(f"[support classes] matched samples: {completed}", flush=True)
    output = pd.DataFrame(records)
    if output.duplicated(["sample_id", "group_loop_id"]).any():
        raise RuntimeError("Duplicate supporting map of a loop")
    return output


def main() -> None:
    args = parse_args()
    run_dir = args.run_dir.resolve()
    dots_dir = args.dots_dir.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    component_path = output_dir / "single_map_components.tsv.gz"
    independent_path = output_dir / "single_map_calls.tsv.gz"
    association_path = output_dir / "support_classes.tsv.gz"
    qc_path = output_dir / "support_classes_qc.json"
    config = json.loads((run_dir / "effective_config.json").read_text())
    previous = json.loads(qc_path.read_text()) if qc_path.is_file() else {}
    if (
        not args.force
        and component_path.is_file()
        and independent_path.is_file()
        and association_path.is_file()
        and previous.get("status") == "pass"
        and previous.get("analysis_version") == ANALYSIS_VERSION
        and previous.get("run_config_sha256") == config.get("config_sha256")
    ):
        print("[support classes] reuse the finished tables", flush=True)
        return

    manifest = pd.read_csv(run_dir / "sample_manifest.tsv", sep="\t")
    sample_ids = manifest["sample_id"].astype(str).tolist()
    patches = pd.read_csv(run_dir / "patch_manifest.tsv", sep="\t")
    assignments = pd.read_csv(run_dir / "cluster_assignments.tsv.gz", sep="\t")
    loops = pd.read_csv(run_dir / "loops" / "group_loops_unionloops_pass.bedpe", sep="\t")
    required_pairs = loops[["chrom1", "patch_id", "supporting_samples"]].copy()
    required_pairs["sample_id"] = required_pairs["supporting_samples"].astype(str).str.split("&")
    required_pairs = required_pairs.explode("sample_id", ignore_index=True)
    required_pairs = required_pairs[["chrom1", "patch_id", "sample_id"]].drop_duplicates()
    chromosomes = list(config["chromosomes"])
    independent_parts: list[pd.DataFrame] = []
    chromosome_qc: list[dict[str, Any]] = []

    def submit_payload(chromosome: str):
        return (
            chromosome,
            patches.loc[patches["chrom"].eq(chromosome)].copy(),
            assignments.loc[assignments["chrom"].eq(chromosome)].copy(),
            required_pairs.loc[required_pairs["chrom1"].eq(chromosome)].copy(),
            sample_ids,
            dots_dir,
            config,
        )

    with concurrent.futures.ProcessPoolExecutor(
        max_workers=max(1, min(int(args.workers), len(chromosomes)))
    ) as executor:
        futures = {
            executor.submit(process_chromosome, *submit_payload(chrom)): chrom
            for chrom in chromosomes
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            chrom = futures[future]
            frame, qc = future.result()
            independent_parts.append(frame)
            chromosome_qc.append(qc)
            print(
                f"[support classes] single-map calls {completed}/{len(chromosomes)}: {chrom}",
                flush=True,
            )
    independent_components = pd.concat(independent_parts, ignore_index=True)
    independent_components = independent_components.sort_values(
        ["sample_id", "chrom1", "patch_id", "start1", "start2"], kind="stable"
    ).reset_index(drop=True)
    if independent_components["independent_loop_id"].duplicated().any():
        raise RuntimeError("Duplicate independent_loop_id")
    atomic_write_table(independent_components, component_path)
    independent = independent_components.loc[
        as_bool(independent_components["passes_independent_filter"])
    ].copy()
    atomic_write_table(independent, independent_path)

    evidence = load_group_evidence(run_dir, set(loops["group_loop_id"].astype(str)))
    support = match_single_map_components(
        loops,
        independent_components,
        evidence,
    )
    support = support.sort_values(
        ["sample_id", "association_class", "group_loop_id"], kind="stable"
    ).reset_index(drop=True)

    singleton_loop_ids = set(
        loops.loc[loops["n_cluster_samples"].astype(int).eq(1), "group_loop_id"].astype(str)
    )
    singleton_support = support.loc[support["group_loop_id"].isin(singleton_loop_ids)]
    singleton_rescued = int(singleton_support["association_class"].eq("Rescued").sum())
    if singleton_rescued:
        raise RuntimeError(
            f"{singleton_rescued} loops of single-map local groups are labelled Rescued"
        )
    atomic_write_table(support, association_path)

    counts = support["association_class"].value_counts().to_dict()
    qc = {
        "status": "pass",
        "analysis_version": ANALYSIS_VERSION,
        "run_config_sha256": config["config_sha256"],
        "definition": (
            "a supporting map is Independent when the representative of one of its retained single-map calls "
            "is a pixel of the pooled cluster of the loop; otherwise it is Rescued"
        ),
        "non_supporting_dtc_members_included": False,
        "coordinate_radius_used_for_classification": False,
        "pooled_component_radius_bp": int(config["dots_clustering_radius"]),
        "n_independent_prefilter_components": int(len(independent_components)),
        "n_independent_calls": int(len(independent)),
        "n_strict_associations": int(len(support)),
        "n_independent_associations": int(counts.get("Independent", 0)),
        "n_rescued_associations": int(counts.get("Rescued", 0)),
        "rescued_fraction": float(counts.get("Rescued", 0) / len(support)),
        "n_true_dtc_singleton_associations": int(len(singleton_support)),
        "n_true_dtc_singleton_rescued": singleton_rescued,
        "chromosome_qc": sorted(chromosome_qc, key=lambda row: chromosomes.index(row["chrom"])),
    }
    atomic_write_json(qc, qc_path)
    print(
        "[support classes] PASS "
        f"independent={counts.get('Independent', 0):,} "
        f"rescued={counts.get('Rescued', 0):,} "
        f"fraction={qc['rescued_fraction']:.2%}",
        flush=True,
    )


if __name__ == "__main__":
    main()
