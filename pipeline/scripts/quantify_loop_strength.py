#!/usr/bin/env python3
"""Measure the strength of each loop in its supporting maps (center 3 x 3 O/E over the mean of three corners)."""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import multiprocessing
import os
import time
import warnings
from pathlib import Path

import bioframe
import cooler
import cooltools
import h5py
import numpy as np
import pandas as pd

from pipeline_common import atomic_write_json, atomic_write_table


BEDPE_COLUMNS = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
STRENGTH_CACHE_VERSION = "group_unionloops_contributor_support_only_v3.2"
_STRENGTH_CONTEXT: dict | None = None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--enriched-dir", type=Path, required=True)
    parser.add_argument("--loop-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sample-workers", type=int, default=12)
    parser.add_argument("--nproc-per-sample", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def make_arms(current: cooler.Cooler, assembly: str, chromosomes: list[str]) -> pd.DataFrame:
    chromsizes = bioframe.fetch_chromsizes(assembly)
    centromeres = bioframe.fetch_centromeres(assembly)
    arms = bioframe.make_chromarms(chromsizes, centromeres)
    return arms.loc[
        arms["chrom"].isin(chromosomes) & arms["chrom"].isin(current.chromnames)
    ].reset_index(drop=True)


def quantify_matrix(matrix: np.ndarray) -> float:
    size = matrix.shape[0]
    midpoint = size // 2
    center_window = matrix[
        midpoint - 1 : midpoint + 2, midpoint - 1 : midpoint + 2
    ]
    center = (
        float(np.nanmean(center_window))
        if np.isfinite(center_window).any()
        else np.nan
    )
    neighbor_size = int(np.ceil(0.3 * size) // 2 * 2 + 1)
    background_windows = [
        matrix[:neighbor_size, :neighbor_size],
        matrix[:neighbor_size, size - neighbor_size :],
        matrix[size - neighbor_size :, size - neighbor_size :],
    ]
    backgrounds = np.asarray(
        [
            float(np.nanmean(values)) if np.isfinite(values).any() else np.nan
            for values in background_windows
        ],
        dtype=float,
    )
    denominator = float(np.nanmean(backgrounds)) if np.isfinite(backgrounds).any() else np.nan
    if not np.isfinite(center) or not np.isfinite(denominator) or denominator == 0:
        return np.nan
    return float(center / denominator)


def strength_cache_valid(
    path: Path, n_loops: int, config_hash: str, loop_fingerprint: str
) -> bool:
    if not path.is_file():
        return False
    try:
        with np.load(path, allow_pickle=False) as cache:
            return (
                cache["strength"].shape == (n_loops,)
                and str(cache["config_sha256"]) == config_hash
                and str(cache["loop_fingerprint"]) == loop_fingerprint
                and str(cache["cache_version"]) == STRENGTH_CACHE_VERSION
            )
    except Exception:
        return False


def quantify_sample(
    record: dict,
    loops_records: list[dict],
    annotated_indices: list[int],
    config: dict,
    enriched_dir: str,
    output_dir: str,
    nproc: int,
    force: bool,
    loop_fingerprint: str,
) -> dict:
    warnings.filterwarnings("ignore", category=FutureWarning, module=r"cooltools\..*")
    started = time.time()
    sample_id = str(record["sample_id"])
    output_path = Path(output_dir) / "per_sample" / f"{sample_id}.strength.npz"
    output_path.parent.mkdir(parents=True, exist_ok=True)
    all_loops = pd.DataFrame(loops_records)
    config_hash = str(config["config_sha256"])
    if not force and strength_cache_valid(
        output_path, len(all_loops), config_hash, loop_fingerprint
    ):
        return {
            "sample_id": sample_id,
            "status": "pass",
            "reused": True,
            "output_path": str(output_path),
            "n_loops": len(all_loops),
            "n_annotated_loops": len(annotated_indices),
            "elapsed_seconds": time.time() - started,
        }
    if all_loops.empty:
        strength = np.empty(0, dtype=np.float32)
    elif not annotated_indices:
        strength = np.full(len(all_loops), np.nan, dtype=np.float32)
    else:
        loops = all_loops.iloc[annotated_indices].reset_index(drop=True)
        current = cooler.Cooler(str(record["uri"]))
        chromosomes = [str(value) for value in config["chromosomes"]]
        arms = make_arms(current, str(config["assembly"]), chromosomes)
        expected_path = (
            Path(enriched_dir) / "expected" / f"{sample_id}.expected_cis.tsv.gz"
        )
        expected = pd.read_csv(expected_path, sep="\t")
        stack = cooltools.pileup(
            current,
            loops[BEDPE_COLUMNS],
            view_df=arms,
            expected_df=expected,
            flank=int(config["loop_strength_flank"]),
            clr_weight_name="weight",
            nproc=max(1, int(nproc)),
        )
        if stack.ndim != 3:
            raise RuntimeError(f"Unexpected pileup rank for {sample_id}: {stack.shape}")
        if stack.shape[0] == len(loops) and stack.shape[1] == stack.shape[2]:
            matrices = stack
        elif stack.shape[-1] == len(loops) and stack.shape[0] == stack.shape[1]:
            matrices = np.moveaxis(stack, -1, 0)
        else:
            raise RuntimeError(
                f"Cannot identify feature axis for {sample_id}: "
                f"pileup={stack.shape}, loops={len(loops)}"
            )
        selected_strength = np.asarray(
            [quantify_matrix(matrix) for matrix in matrices],
            dtype=np.float32,
        )
        strength = np.full(len(all_loops), np.nan, dtype=np.float32)
        strength[np.asarray(annotated_indices, dtype=np.int64)] = selected_strength
    temporary = output_path.with_name(output_path.name + ".tmp.npz")
    np.savez(
        temporary,
        strength=strength,
        config_sha256=np.asarray(config_hash),
        loop_fingerprint=np.asarray(loop_fingerprint),
        cache_version=np.asarray(STRENGTH_CACHE_VERSION),
    )
    temporary.replace(output_path)
    return {
        "sample_id": sample_id,
        "status": "pass",
        "reused": False,
        "output_path": str(output_path),
        "n_loops": len(all_loops),
        "n_annotated_loops": len(annotated_indices),
        "n_finite": int(np.isfinite(strength).sum()),
        "elapsed_seconds": time.time() - started,
    }


def initialize_strength_worker(context: dict) -> None:
    global _STRENGTH_CONTEXT
    _STRENGTH_CONTEXT = context


def quantify_sample_from_context(
    record: dict, annotated_indices: list[int], force: bool
) -> dict:
    if _STRENGTH_CONTEXT is None:
        raise RuntimeError("Strength worker was not initialized")
    context = _STRENGTH_CONTEXT
    return quantify_sample(
        record,
        context["loop_records"],
        annotated_indices,
        context["config"],
        context["enriched_dir"],
        context["output_dir"],
        context["nproc"],
        force,
        context["loop_fingerprint"],
    )


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    loops_path = args.loop_dir / "group_loops_unionloops_pass.bedpe"
    try:
        loops = pd.read_csv(loops_path, sep="\t")
    except pd.errors.EmptyDataError:
        loops = pd.DataFrame(columns=BEDPE_COLUMNS + ["group_loop_id"])
    support_path = args.loop_dir / "sample_loop_support.tsv.gz"
    if not support_path.is_file():
        raise RuntimeError("Support-only table required. Legacy sample_loop_annotations is membership, not calls.")
    annotations = pd.read_csv(support_path, sep="\t")
    records = manifest.to_dict("records")
    loop_records = loops.to_dict("records")
    fingerprint_columns = BEDPE_COLUMNS + ["group_loop_id", "patch_id", "cluster_id"]
    fingerprint_payload = loops.reindex(columns=fingerprint_columns).to_csv(
        sep="\t", index=False
    ).encode() + annotations[["sample_id", "group_loop_id"]].sort_values(
        ["sample_id", "group_loop_id"], kind="stable"
    ).to_csv(sep="\t", index=False).encode()
    loop_fingerprint = hashlib.sha256(fingerprint_payload).hexdigest()
    loop_index = {
        loop_id: index
        for index, loop_id in enumerate(loops.get("group_loop_id", pd.Series(dtype=str)).astype(str))
    }
    annotated_indices_by_sample = {
        str(sample_id): sorted(
            loop_index[loop_id]
            for loop_id in frame["group_loop_id"].astype(str).unique()
        )
        for sample_id, frame in annotations.groupby("sample_id", sort=False)
    }
    workers = max(1, min(int(args.sample_workers), len(records), os.cpu_count() or 1))
    nproc = max(1, int(args.nproc_per_sample))
    rows = []
    worker_context = {
        "loop_records": loop_records,
        "config": config,
        "enriched_dir": str(args.enriched_dir),
        "output_dir": str(args.output_dir),
        "nproc": nproc,
        "loop_fingerprint": loop_fingerprint,
    }
    # The loop catalog can be large. Fork shares it copy-on-write; sending it as
    # an argument with every one of 135 tasks needlessly serializes it 135 times.
    mp_context = multiprocessing.get_context("fork")
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers,
        mp_context=mp_context,
        initializer=initialize_strength_worker,
        initargs=(worker_context,),
    ) as executor:
        futures = {
            executor.submit(
                quantify_sample_from_context,
                record,
                annotated_indices_by_sample.get(str(record["sample_id"]), []),
                args.force,
            ): str(record["sample_id"])
            for record in records
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            row = future.result()
            rows.append(row)
            print(
                f"[strength] {completed}/{len(futures)} {row['sample_id']} "
                f"elapsed={row['elapsed_seconds']:.1f}s",
                flush=True,
            )
    sample_ids = manifest["sample_id"].astype(str).tolist()
    columns = []
    for sample_id in sample_ids:
        with np.load(
            args.output_dir / "per_sample" / f"{sample_id}.strength.npz",
            allow_pickle=False,
        ) as cache:
            columns.append(np.asarray(cache["strength"], dtype=np.float32))
    matrix = np.stack(columns, axis=1) if columns else np.empty((len(loops), 0), dtype=np.float32)
    matrix_path = args.output_dir / "group_loop_sample_strength.h5"
    temporary = matrix_path.with_name(matrix_path.name + ".tmp")
    with h5py.File(temporary, "w") as handle:
        handle.create_dataset(
            "strength",
            data=matrix,
            dtype=np.float32,
            chunks=True if matrix.size else None,
            compression="lzf" if matrix.size else None,
        )
        handle.create_dataset(
            "finite_mask",
            data=np.isfinite(matrix),
            dtype=np.bool_,
            chunks=True if matrix.size else None,
            compression="lzf" if matrix.size else None,
        )
        string_type = h5py.string_dtype(encoding="utf-8")
        handle.create_dataset(
            "group_loop_id",
            data=np.asarray(
                loops.get("group_loop_id", pd.Series(dtype=str)).astype(str).tolist(),
                dtype=object,
            ),
            dtype=string_type,
        )
        handle.create_dataset(
            "sample_id", data=np.asarray(sample_ids, dtype=object), dtype=string_type
        )
        handle.attrs["config_sha256"] = str(config["config_sha256"])
        handle.attrs["loop_fingerprint"] = loop_fingerprint
        handle.attrs["cache_version"] = STRENGTH_CACHE_VERSION
        handle.attrs["annotation_semantics"] = "contributor_support_only"
    temporary.replace(matrix_path)
    strength_rows = pd.DataFrame(rows).sort_values("sample_id")
    atomic_write_table(strength_rows, args.result_dir / "loop_strength_qc.tsv")
    atomic_write_table(strength_rows, args.output_dir / "strength_qc.tsv")
    atomic_write_table(
        loops.reindex(columns=["group_loop_id", "patch_id", "cluster_id"] + BEDPE_COLUMNS),
        args.output_dir / "loop_metadata.tsv",
    )
    atomic_write_table(
        manifest[
            [
                "sample_id", "source", "biological_group", "cell_type_or_description",
                "tissue", "treatment", "contact_sum_verified",
                "finite_positive_weight_fraction",
            ]
        ],
        args.output_dir / "sample_metadata.tsv",
    )
    qc = {
        "status": "pass",
        "shape": [int(value) for value in matrix.shape],
        "n_finite": int(np.isfinite(matrix).sum()),
        "n_nonfinite": int((~np.isfinite(matrix)).sum()),
        "n_sample_loop_annotations": int(len(annotations)),
        "annotation_semantics": "contributor_support_only",
        "n_supporting_associations": int(len(annotations)),
        "output_path": str(matrix_path),
        "loop_fingerprint": loop_fingerprint,
    }
    atomic_write_json(args.result_dir / "loop_strength_stage_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
