#!/usr/bin/env python3
"""Write the zero-filled O/E window of every map and region, with chromosome-wide expected values."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import time
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd

from pipeline_common import atomic_write_json, atomic_write_table, file_sha256


OE_CACHE_VERSION = "polaris3mb_chromosome_wide_oe_zero_filled_v3"  # balanced dense blocks; split pixel rows are summed


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def balanced_band_and_expected(
    current: cooler.Cooler, chrom: str, max_distance: int, block_bins: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    chrom_lo, chrom_hi = current.extent(chrom)
    n_bins = int(chrom_hi - chrom_lo)
    weights = current.bins()[chrom_lo:chrom_hi]["weight"].to_numpy(dtype=np.float64)
    valid = np.isfinite(weights) & (weights > 0)
    band = np.zeros((n_bins, max_distance + 1), dtype=np.float32)
    sums = np.zeros(max_distance + 1, dtype=np.float64)
    counts = np.zeros(max_distance + 1, dtype=np.int64)
    # Dense balanced blocks from cooler's own matrix reader, i.e. clr.matrix(balance=True).fetch(chrom) taken block by
    # block to bound memory. Some source mcools (4DN 5-kb levels made by cooler 0.7/0.8 zoomify) store one pixel as two
    # rows; the dense reader sums them, which is the cooler semantics.
    selector = current.matrix(balance=True, sparse=False)
    for row_lo in range(0, n_bins, block_bins):
        row_hi = min(n_bins, row_lo + block_bins)
        col_hi = min(n_bins, row_hi + max_distance)
        block = selector[
            chrom_lo + row_lo : chrom_lo + row_hi,
            chrom_lo + row_lo : chrom_lo + col_hi,
        ]
        row, col = np.nonzero(np.isfinite(block) & (block != 0))
        bin1 = row.astype(np.int64) + row_lo
        bin2 = col.astype(np.int64) + row_lo
        distance = bin2 - bin1
        keep = (distance >= 0) & (distance <= max_distance) & valid[bin1] & valid[bin2]
        if not keep.any():
            continue
        balanced = block[row[keep], col[keep]]
        bin1 = bin1[keep]
        distance = distance[keep]
        band[bin1, distance] = balanced.astype(np.float32)
        sums += np.bincount(distance, weights=balanced, minlength=max_distance + 1)[
            : max_distance + 1
        ]
        counts += np.bincount(distance, minlength=max_distance + 1)[: max_distance + 1]
    expected = np.full(max_distance + 1, np.nan, dtype=np.float64)
    np.divide(sums, counts, out=expected, where=counts > 0)
    return band, valid, expected, counts


def extract_patch(
    band: np.ndarray,
    valid: np.ndarray,
    expected: np.ndarray,
    row_start: int,
    col_start: int,
    window: int,
) -> np.ndarray:
    row = row_start + np.arange(window, dtype=np.int64)[:, None]
    col = col_start + np.arange(window, dtype=np.int64)[None, :]
    in_bounds = (row >= 0) & (row < len(valid)) & (col >= 0) & (col < len(valid))
    row_clip = np.clip(row, 0, len(valid) - 1)
    col_clip = np.clip(col, 0, len(valid) - 1)
    lower = np.minimum(row_clip, col_clip)
    distance = np.abs(col_clip - row_clip)
    denominator = expected[distance]
    usable = (
        in_bounds
        & valid[row_clip]
        & valid[col_clip]
        & np.isfinite(denominator)
        & (denominator != 0)
    )
    output = np.zeros((window, window), dtype=np.float32)
    np.divide(band[lower, distance], denominator, out=output, where=usable)
    np.nan_to_num(output, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    return output



def cache_valid(
    path: Path,
    sample_id: str,
    chrom: str,
    accepted_config_hashes: set[str],
    patches_hash: str,
    n_patches: int,
    window: int,
) -> bool:
    if not path.is_file():
        return False
    try:
        with h5py.File(path, "r") as handle:
            return (
                handle.attrs.get("status") == "pass"
                and handle.attrs.get("cache_version") == OE_CACHE_VERSION
                and handle.attrs.get("sample_id") == sample_id
                and handle.attrs.get("chrom") == chrom
                and str(handle.attrs.get("config_sha256")) in accepted_config_hashes
                and handle.attrs.get("patch_manifest_sha256") == patches_hash
                and handle["oe"].shape == (n_patches, window, window)
                and handle["oe"].dtype == np.float32
                and handle["zero_fraction"].shape == (n_patches,)
            )
    except Exception:
        return False


def extract_task(
    record: dict,
    chrom: str,
    patch_records: list[dict],
    config: dict,
    cache_dir: str,
    patches_hash: str,
    force: bool,
) -> dict:
    started = time.time()
    sample_id = str(record["sample_id"])
    output = Path(cache_dir) / sample_id / f"{chrom}.h5"
    output.parent.mkdir(parents=True, exist_ok=True)
    n_patches = len(patch_records)
    window = int(config["window_bins"])
    config_hash = str(config["config_sha256"])
    accepted_config_hashes = {config_hash}
    if not force and cache_valid(
        output, sample_id, chrom, accepted_config_hashes, patches_hash, n_patches, window,
    ):
        with h5py.File(output, "r") as handle:
            return {
                "sample_id": sample_id,
                "chrom": chrom,
                "status": "pass",
                "reused": True,
                "cache_version": str(handle.attrs["cache_version"]),
                "n_patches": n_patches,
                "n_available_patches": int(handle.attrs["n_available_patches"]),
                "zero_norm_patch_count": int(handle.attrs["zero_norm_patch_count"]),
                "output_path": str(output),
                "output_size_bytes": output.stat().st_size,
                "elapsed_seconds": time.time() - started,
            }

    current = cooler.Cooler(str(record["uri"]))
    band, valid, expected, counts = balanced_band_and_expected(
        current,
        chrom,
        int(config["expected_max_distance_bins"]),
        int(config["expected_block_bins"]),
    )
    temporary = output.with_name(output.name + ".tmp")
    if temporary.exists():
        temporary.unlink()
    zeros = np.empty(n_patches, dtype=np.float32)
    norms = np.empty(n_patches, dtype=np.float32)
    asymmetry = np.full(n_patches, np.nan, dtype=np.float32)
    compression = str(config.get("oe_compression", "lzf"))
    chunk_patches = max(1, int(config.get("oe_chunk_patches", 1)))
    with h5py.File(temporary, "w") as handle:
        dataset = handle.create_dataset(
            "oe",
            shape=(n_patches, window, window),
            dtype=np.float32,
            chunks=(min(chunk_patches, max(1, n_patches)), window, window),
            compression=compression,
            shuffle=True,
        )
        for index, patch in enumerate(patch_records):
            matrix = extract_patch(
                band,
                valid,
                expected,
                int(patch["context_row_start_bin"]),
                int(patch["context_col_start_bin"]),
                window,
            )
            dataset[index] = matrix
            zeros[index] = 1.0 - float(np.count_nonzero(matrix)) / matrix.size
            norms[index] = float(np.linalg.norm(matrix.ravel().astype(np.float64)))
            if int(patch["offset_bins"]) > 0:
                asymmetry[index] = float(np.mean(np.abs(matrix - matrix.T)))
        handle.create_dataset("zero_fraction", data=zeros, dtype=np.float32)
        handle.create_dataset("norm", data=norms, dtype=np.float32)
        handle.create_dataset("asymmetry", data=asymmetry, dtype=np.float32)
        handle.create_dataset("expected", data=expected, dtype=np.float64)
        handle.create_dataset("expected_counts", data=counts, dtype=np.int64)
        handle.create_dataset(
            "patch_index",
            data=np.asarray([int(item["patch_index"]) for item in patch_records], dtype=np.int64),
        )
        available = (zeros <= float(config["polaris_max_zero_fraction"])) & (norms > 0)
        handle.attrs.update(
            {
                "status": "pass",
                "cache_version": OE_CACHE_VERSION,
                "sample_id": sample_id,
                "chrom": chrom,
                "config_sha256": config_hash,
                "patch_manifest_sha256": patches_hash,
                "n_available_patches": int(available.sum()),
                "zero_norm_patch_count": int((norms <= 0).sum()),
            }
        )
    temporary.replace(output)
    positive_counts = counts[counts > 0]
    return {
        "sample_id": sample_id,
        "chrom": chrom,
        "status": "pass",
        "reused": False,
        "reuse_reason": "recomputed_v3",
        "cache_version": OE_CACHE_VERSION,
        "n_patches": n_patches,
        "n_available_patches": int(available.sum()),
        "available_patch_fraction": float(available.mean()),
        "zero_norm_patch_count": int((norms <= 0).sum()),
        "zero_fraction_median": float(np.median(zeros)),
        "zero_fraction_p90": float(np.percentile(zeros, 90)),
        "missing_expected_distance_count": int(((counts == 0) | ~np.isfinite(expected)).sum()),
        "minimum_positive_expected_count": int(positive_counts.min()) if len(positive_counts) else 0,
        "median_offdiagonal_asymmetry": float(np.nanmedian(asymmetry)),
        "output_path": str(output),
        "output_size_bytes": output.stat().st_size,
        "elapsed_seconds": time.time() - started,
    }


def main() -> None:
    args = parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    patches = pd.read_csv(args.result_dir / "patch_manifest.tsv", sep="\t")
    patches_hash = file_sha256(args.result_dir / "patch_manifest.tsv")
    tasks = []
    for chrom, frame in patches.groupby("chrom", sort=False):
        patch_records = frame.sort_values("chrom_patch_index").to_dict("records")
        for record in manifest.to_dict("records"):
            tasks.append((record, str(chrom), patch_records))
    workers = max(1, min(int(args.workers), len(tasks), os.cpu_count() or 1))
    rows: list[dict] = []
    print(f"[oe] tasks={len(tasks)} workers={workers}", flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(
                extract_task,
                record,
                chrom,
                patch_records,
                config,
                str(args.cache_dir),
                patches_hash,
                args.force,
            ): (str(record["sample_id"]), chrom)
            for record, chrom, patch_records in tasks
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            row = future.result()
            rows.append(row)
            print(
                f"[oe] {completed}/{len(futures)} {row['sample_id']} {row['chrom']} "
                f"reused={row['reused']} elapsed={row['elapsed_seconds']:.1f}s",
                flush=True,
            )
    frame = pd.DataFrame(rows).sort_values(["sample_id", "chrom"])
    if len(frame) != len(tasks) or not frame["status"].eq("pass").all():
        raise RuntimeError("O/E cache stage is incomplete")
    atomic_write_table(frame, args.result_dir / "oe_extraction_qc.tsv")
    qc = {
        "status": "pass",
        "cache_version": OE_CACHE_VERSION,
        "n_tasks": int(len(frame)),
        "n_samples": int(len(manifest)),
        "n_patches": int(len(patches)),
        "cache_size_bytes": int(frame["output_size_bytes"].sum()),
        "n_reused": int(frame["reused"].sum()),
        "patch_manifest_sha256": patches_hash,
        "config_sha256": str(config["config_sha256"]),
    }
    atomic_write_json(args.result_dir / "oe_stage_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
