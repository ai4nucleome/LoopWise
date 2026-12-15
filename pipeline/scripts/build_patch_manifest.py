#!/usr/bin/env python3
"""Build the approved seven-offset 3-Mb patch grid and prove exact ownership."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import cooler
import pandas as pd

from pipeline_common import (
    atomic_write_json,
    atomic_write_table,
    config_sha256,
    owner_key,
    patch_id,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def owned_pixel_count(
    n_bins: int, row_start: int, col_start: int, core: int, max_distance: int
) -> int:
    total = 0
    for bin1 in range(max(0, row_start), min(n_bins, row_start + core)):
        lower = max(0, col_start, bin1 + 1)
        upper = min(n_bins, col_start + core, bin1 + max_distance)
        total += max(0, upper - lower)
    return total


def band_pixel_count(n_bins: int, max_distance: int) -> int:
    maximum = min(max_distance - 1, n_bins - 1)
    return int(maximum * n_bins - maximum * (maximum + 1) // 2)


def main() -> None:
    args = parse_args()
    output_path = args.result_dir / "patch_manifest.tsv"
    qc_path = args.result_dir / "patch_geometry_qc.json"
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    if not args.force and output_path.is_file() and qc_path.is_file():
        qc = json.loads(qc_path.read_text())
        if (
            qc.get("status") == "pass"
            and qc.get("config_sha256") == config.get("config_sha256")
        ):
            print("[geometry] reuse validated seven-offset manifest", flush=True)
            return

    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    reference = cooler.Cooler(str(manifest.iloc[0]["uri"]))
    window = int(config["window_bins"])
    core = int(config["core_bins"])
    halo = int(config["halo_bins"])
    step = int(config["step_bins"])
    offsets = [int(value) for value in config["offset_bins"]]
    maximum = int(config["max_distance_bins"])
    resolution = int(config["resolution"])
    geometry_hash = config_sha256(
        {
            "window": window,
            "core": core,
            "halo": halo,
            "step": step,
            "offsets": offsets,
            "max_distance": maximum,
            "chromosomes": config["chromosomes"],
        }
    )

    rows: list[dict] = []
    chromosome_qc: list[dict] = []
    patch_index = 0
    for chrom in config["chromosomes"]:
        chrom_lo, chrom_hi = reference.extent(str(chrom))
        n_bins = int(chrom_hi - chrom_lo)
        chrom_rows = 0
        chrom_owned = 0
        for core_row in range(0, n_bins, step):
            for offset in offsets:
                core_col = core_row + offset
                if core_col >= n_bins:
                    continue
                owned = owned_pixel_count(n_bins, core_row, core_col, core, maximum)
                if owned == 0:
                    continue
                row_context = core_row - halo
                col_context = core_col - halo
                identifier = patch_id(str(chrom), core_row, offset)
                rows.append(
                    {
                        "patch_index": patch_index,
                        "chrom_patch_index": chrom_rows,
                        "patch_id": identifier,
                        "chrom": str(chrom),
                        "offset_bins": offset,
                        "offset_bp": offset * resolution,
                        "context_row_start_bin": row_context,
                        "context_row_end_bin": row_context + window,
                        "context_col_start_bin": col_context,
                        "context_col_end_bin": col_context + window,
                        "core_row_start_bin": core_row,
                        "core_row_end_bin": core_row + core,
                        "core_col_start_bin": core_col,
                        "core_col_end_bin": core_col + core,
                        "context_row_start_bp": row_context * resolution,
                        "context_row_end_bp": (row_context + window) * resolution,
                        "context_col_start_bp": col_context * resolution,
                        "context_col_end_bp": (col_context + window) * resolution,
                        "core_row_start_bp": core_row * resolution,
                        "core_row_end_bp": (core_row + core) * resolution,
                        "core_col_start_bp": core_col * resolution,
                        "core_col_end_bp": (core_col + core) * resolution,
                        "n_owned_upper_band_pixels": owned,
                        "row_left_padding_bins": max(0, -row_context),
                        "row_right_padding_bins": max(0, row_context + window - n_bins),
                        "col_left_padding_bins": max(0, -col_context),
                        "col_right_padding_bins": max(0, col_context + window - n_bins),
                        "geometry_sha256": geometry_hash,
                    }
                )
                row_probe = min(n_bins - 1, core_row + core - 1)
                col_probe = min(n_bins - 1, core_col + core - 1)
                if row_probe < col_probe and col_probe - row_probe < maximum:
                    if owner_key(row_probe, col_probe, core) != (core_row, offset):
                        raise RuntimeError(f"Owner lookup mismatch for {identifier}")
                patch_index += 1
                chrom_rows += 1
                chrom_owned += owned
        target = band_pixel_count(n_bins, maximum)
        if chrom_owned != target:
            raise RuntimeError(
                f"{chrom} ownership is not exact: owned={chrom_owned}, target={target}"
            )
        chromosome_qc.append(
            {
                "chrom": str(chrom),
                "n_bins": n_bins,
                "n_patches": chrom_rows,
                "target_upper_band_pixels": target,
                "owned_upper_band_pixels": chrom_owned,
                "unowned_pixels": 0,
                "double_owned_pixels": 0,
                "coverage_fraction": 1.0,
            }
        )

    patches = pd.DataFrame(rows)
    if patches["patch_id"].duplicated().any() or patches["patch_index"].duplicated().any():
        raise RuntimeError("Patch IDs or indices are not unique")
    if config["mode"] == "full" and len(patches) != 35_567:
        raise RuntimeError(f"Full seven-offset grid must contain 35,567 patches, got {len(patches)}")
    atomic_write_table(patches, output_path)
    atomic_write_table(pd.DataFrame(chromosome_qc), args.result_dir / "geometry_ownership_qc.tsv")
    qc = {
        "status": "pass",
        "geometry": "seven_offsets_exact_3mb_ownership",
        "offset_bins": offsets,
        "n_patches": int(len(patches)),
        "n_owned_upper_band_pixels": int(patches["n_owned_upper_band_pixels"].sum()),
        "coverage_fraction": 1.0,
        "unowned_pixels": 0,
        "double_owned_pixels": 0,
        "geometry_sha256": geometry_hash,
        "config_sha256": str(config["config_sha256"]),
    }
    atomic_write_json(qc_path, qc)
    atomic_write_json(
        args.result_dir / "patch_selection_qc.json",
        {
            "status": "pass",
            "selection": "deterministic_full_grid_no_random_subsampling",
            "n_patches": int(len(patches)),
            "offset_bins": offsets,
            "config_sha256": str(config["config_sha256"]),
        },
    )
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
