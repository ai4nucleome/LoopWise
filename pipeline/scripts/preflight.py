#!/usr/bin/env python3
"""Freeze the configured real-map input cohort and validate every 5-kb Cooler."""

from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from pathlib import Path

import cooler
import cooltools
import h5py
import numpy as np
import pandas as pd
import scipy

from pipeline_common import (
    atomic_write_json,
    atomic_write_table,
    config_sha256,
    ensure_free_space,
    load_config,
    source_tree_fingerprint,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--hic-data-dir", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--durable-root", type=Path, required=True)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def convergence_attribute(path: Path, resolution: int) -> tuple[bool, bool | None, object]:
    dataset_path = f"/resolutions/{resolution}/bins/weight"
    with h5py.File(path, "r") as handle:
        if dataset_path not in handle:
            return False, None, None
        attributes = handle[dataset_path].attrs
        if "converged" not in attributes:
            return False, None, None
        value = attributes["converged"]
    if isinstance(value, np.ndarray) and value.size == 1:
        value = value.item()
    if isinstance(value, np.generic):
        value = value.item()
    return True, bool(value), value


def balance_qc_verdict(
    metadata_row: object,
    attribute_present: bool,
    converged: bool | None,
    raw_converged: object,
) -> tuple[bool, str, str]:
    """Validate balance without rewriting legacy Cooler metadata.

    An explicit false Cooler attribute is always fatal.  A missing attribute is
    accepted only through a documented, accession-level official-QC record in
    the cohort metadata; this is deliberately data-driven rather than an
    accession whitelist in pipeline code.
    """
    if attribute_present:
        if converged is True:
            return True, "stored_converged_attribute", "local bins/weight converged=True"
        return False, "stored_converged_attribute", f"local attribute={raw_converged!r}"

    status = str(getattr(metadata_row, "balance_qc_status", "")).strip()
    source = str(getattr(metadata_row, "balance_qc_evidence_source", "")).strip()
    url = str(getattr(metadata_row, "balance_qc_evidence_url", "")).strip()
    reason = str(getattr(metadata_row, "balance_qc_reason", "")).strip()
    approved = status == "pass_official_legacy" and bool(source and url and reason)
    detail = f"{source}; {reason}; {url}" if approved else "missing documented official legacy QC"
    return approved, "official_legacy_metadata", detail


def main() -> None:
    args = parse_args()
    started = time.time()
    args.result_dir.mkdir(parents=True, exist_ok=True)
    args.durable_root.mkdir(parents=True, exist_ok=True)
    config = load_config(args.config)
    chromosomes = list(config["chromosomes"])

    metadata = pd.read_csv(args.metadata, sep="\t", dtype={"sample_id": str})
    if metadata["sample_id"].duplicated().any():
        raise RuntimeError("The sample table contains duplicate sample IDs")
    metadata = metadata.sort_values(["source", "sample_id"]).reset_index(drop=True)
    expected = int(config["expected_sample_count"])
    if len(metadata) != expected:
        raise RuntimeError(f"Expected exactly {expected} real maps, found {len(metadata)}")

    if not metadata["assembly"].astype(str).eq("GRCh38").all():
        raise RuntimeError("Input cohort is not uniformly GRCh38")
    if not metadata["assay"].astype(str).str.contains("bulk genome-wide Hi-C", case=False).all():
        raise RuntimeError("Input cohort is not uniformly bulk genome-wide Hi-C")
    if not metadata["protocol"].astype(str).str.contains("in situ Hi-C", case=False).all():
        raise RuntimeError("Input cohort is not uniformly in situ Hi-C")

    resolution = int(config["resolution"])
    records: list[dict] = []
    reference_sizes: np.ndarray | None = None
    for row in metadata.itertuples(index=False):
        symlink_path = args.hic_data_dir / str(row.relative_path)
        realpath = symlink_path.resolve(strict=True)
        uri = f"{symlink_path}::/resolutions/{resolution}"
        current = cooler.Cooler(uri)
        if int(current.binsize) != resolution:
            raise RuntimeError(f"Unexpected resolution for {row.sample_id}")
        missing_chroms = sorted(set(chromosomes).difference(current.chromnames))
        if missing_chroms:
            raise RuntimeError(f"{row.sample_id} lacks {missing_chroms}")
        contact_sum = int(current.info.get("sum", 0))
        if contact_sum < int(config["minimum_total_contacts"]):
            raise RuntimeError(f"{row.sample_id} is below 300M: {contact_sum}")
        weights = current.bins()[:]["weight"].to_numpy(dtype=np.float64)
        valid = np.isfinite(weights) & (weights > 0)
        if not valid.any():
            raise RuntimeError(f"{row.sample_id} has no positive finite weights")
        attribute_present, converged, raw_converged = convergence_attribute(
            realpath, resolution
        )
        balance_ok, balance_basis, balance_detail = balance_qc_verdict(
            row, attribute_present, converged, raw_converged
        )
        if not balance_ok:
            raise RuntimeError(
                f"Stored balance did not converge: {realpath}::/resolutions/{resolution}; "
                f"attribute_present={attribute_present}; attribute={raw_converged!r}; "
                f"basis={balance_basis}; detail={balance_detail}"
            )
        chromsizes = current.chromsizes.loc[chromosomes].to_numpy(dtype=np.int64)
        if reference_sizes is None:
            reference_sizes = chromsizes
        elif not np.array_equal(chromsizes, reference_sizes):
            raise RuntimeError(f"Chromosome axis mismatch for {row.sample_id}")
        records.append(
            {
                **row._asdict(),
                "symlink_path": str(symlink_path),
                "mcool_realpath": str(realpath),
                "uri": uri,
                "contact_sum_verified": contact_sum,
                "file_size_bytes": realpath.stat().st_size,
                "file_mtime_ns": realpath.stat().st_mtime_ns,
                "finite_positive_weight_fraction": float(valid.mean()),
                "n_finite_positive_weights": int(valid.sum()),
                "balance_converged_verified": True,
                "balance_converged_attribute_present": bool(attribute_present),
                "balance_converged_attribute": raw_converged,
                "balance_qc_basis_verified": balance_basis,
                "balance_qc_detail_verified": balance_detail,
            }
        )

    manifest = pd.DataFrame(records)
    fingerprint = config_sha256(
        {
            "samples": manifest[
                [
                    "sample_id",
                    "mcool_realpath",
                    "file_size_bytes",
                    "file_mtime_ns",
                    "contact_sum_verified",
                ]
            ].to_dict("records")
        }
    )
    pipeline_root = Path(__file__).resolve().parents[1]
    tree_fingerprint = source_tree_fingerprint(pipeline_root)
    effective = {
        **config,
        "mode": "full",
        "chromosomes": chromosomes,
        "sample_ids": manifest["sample_id"].astype(str).tolist(),
        "n_samples": int(len(manifest)),
        "input_fingerprint": fingerprint,
        "cooltools_version": str(cooltools.__version__),
        "durable_root": str(args.durable_root),
        "v3_source_tree_fingerprint": tree_fingerprint,
    }
    effective["config_sha256"] = config_sha256(effective)
    software = {
        "python": sys.version,
        "platform": platform.platform(),
        "cooler": cooler.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "h5py": h5py.__version__,
        "v3_source_tree_fingerprint": tree_fingerprint,
    }
    durable_free = ensure_free_space(
        args.durable_root,
        float(config["durable_min_free_gib"]),
    )
    result_free = ensure_free_space(
        args.result_dir,
        float(config["result_min_free_gib"]),
    )
    atomic_write_table(manifest, args.result_dir / "sample_manifest.tsv")
    atomic_write_table(
        manifest[
            [
                "sample_id",
                "source",
                "contact_sum_verified",
                "finite_positive_weight_fraction",
                "balance_converged_verified",
                "balance_converged_attribute_present",
                "balance_qc_basis_verified",
                "balance_qc_detail_verified",
                "mcool_realpath",
            ]
        ],
        args.result_dir / "input_preflight_qc.tsv",
    )
    atomic_write_json(args.result_dir / "software_versions.json", software)
    atomic_write_json(
        args.result_dir / "source_fingerprint.json",
        {
            "v3_source_tree_fingerprint": tree_fingerprint,
            "input_fingerprint": fingerprint,
            "config_sha256": effective["config_sha256"],
        },
    )
    atomic_write_json(args.result_dir / "effective_config.json", effective)
    qc = {
        "status": "pass",
        "mode": "full",
        "n_samples": int(len(manifest)),
        "chromosomes": chromosomes,
        "input_fingerprint": fingerprint,
        "coverage_min": int(manifest["contact_sum_verified"].min()),
        "coverage_median": float(manifest["contact_sum_verified"].median()),
        "coverage_max": int(manifest["contact_sum_verified"].max()),
        "durable_free_gib": durable_free,
        "result_filesystem_free_gib": result_free,
        "elapsed_seconds": time.time() - started,
    }
    atomic_write_json(args.result_dir / "preflight_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
