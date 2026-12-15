#!/usr/bin/env python3
"""Run 3-Mb significant-pixel calling once per real map."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import traceback
from pathlib import Path

import pandas as pd

from dots_common import call_sample
from pipeline_common import atomic_write_json, atomic_write_table


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sample-workers", type=int, default=8)
    parser.add_argument("--nproc-per-sample", type=int, default=8)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    records = manifest.to_dict("records")
    chromosomes = [str(value) for value in config["chromosomes"]]
    distance = int(config["max_loci_separation"])
    workers = max(1, min(int(args.sample_workers), len(records), os.cpu_count() or 1))
    nproc = max(1, int(args.nproc_per_sample))
    if workers * nproc > (os.cpu_count() or 1):
        raise ValueError("dots sample_workers*nproc exceeds logical CPUs")
    rows = []
    failures = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(
                call_sample,
                record,
                config,
                str(args.output_dir),
                chromosomes,
                distance,
                nproc,
                args.force,
            ): str(record["sample_id"])
            for record in records
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            sample_id = futures[future]
            try:
                row = future.result()
                rows.append(row)
                print(
                    f"[dots] {completed}/{len(futures)} {sample_id} "
                    f"tested={row['n_tested_pixels']} significant={row['n_significant_pixels']} "
                    f"elapsed={row['elapsed_seconds']:.1f}s",
                    flush=True,
                )
            except Exception as error:
                failures.append(
                    {
                        "sample_id": sample_id,
                        "error_type": type(error).__name__,
                        "error_message": str(error),
                        "traceback": "".join(
                            traceback.format_exception(type(error), error, error.__traceback__)
                        ),
                    }
                )
                print(f"[dots failed] {sample_id}: {error}", flush=True)
    table = pd.DataFrame(rows).sort_values("sample_id")
    failure_table = pd.DataFrame(
        failures, columns=["sample_id", "error_type", "error_message", "traceback"]
    )
    atomic_write_table(table, args.result_dir / "enriched_pixel_qc.tsv")
    atomic_write_table(failure_table, args.result_dir / "enriched_pixel_failures.tsv")
    qc = {
        "status": "pass" if not failures and len(table) == len(records) else "failed",
        "n_samples_expected": len(records),
        "n_samples_completed": len(table),
        "n_samples_failed": len(failures),
        "total_tested_pixels": int(table["n_tested_pixels"].sum()) if len(table) else 0,
        "total_significant_pixels": int(table["n_significant_pixels"].sum()) if len(table) else 0,
        "minimum_significant_pixels": int(table["n_significant_pixels"].min()) if len(table) else 0,
        "maximum_significant_pixels": int(table["n_significant_pixels"].max()) if len(table) else 0,
        "max_loci_separation": distance,
    }
    atomic_write_json(args.result_dir / "enriched_pixel_stage_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)
    if failures:
        raise RuntimeError("Full dots failed for some samples; successful outputs are resumable")


if __name__ == "__main__":
    main()
