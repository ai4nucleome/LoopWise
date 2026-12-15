#!/usr/bin/env python3
"""Self-contained sample-level wrappers around the unchanged dots engine."""

from __future__ import annotations

import json
import time
from pathlib import Path

import bioframe
import cooler
import cooltools
import pandas as pd

from dots_engine import ENGINE_VERSION, call_dots_instrumented
from pipeline_common import atomic_write_json


def make_arms(
    current: cooler.Cooler, assembly: str, chromosomes: list[str]
) -> pd.DataFrame:
    chromsizes = bioframe.fetch_chromsizes(assembly)
    centromeres = bioframe.fetch_centromeres(assembly)
    arms = bioframe.make_chromarms(chromsizes, centromeres)
    arms = arms.loc[
        arms["chrom"].isin(chromosomes) & arms["chrom"].isin(current.chromnames)
    ].reset_index(drop=True)
    if set(arms["chrom"]) != set(chromosomes):
        raise RuntimeError(
            f"Could not construct arms for {sorted(set(chromosomes).difference(arms['chrom']))}"
        )
    return arms


def output_valid(
    root: Path,
    sample_id: str,
    chromosomes: list[str],
    accepted_config_hashes: set[str],
    distance: int,
) -> bool:
    meta_path = root / "metadata" / f"{sample_id}.json"
    if not meta_path.is_file():
        return False
    try:
        meta = json.loads(meta_path.read_text())
        if not (
            meta.get("status") == "pass"
            and str(meta.get("config_sha256")) in accepted_config_hashes
            and int(meta.get("max_loci_separation", -1)) == int(distance)
            and meta.get("engine_version") == ENGINE_VERSION
        ):
            return False
        for chrom in chromosomes:
            path = root / "pixels" / sample_id / f"{chrom}.enriched_pixels.tsv.gz"
            if not path.is_file():
                return False
        return True
    except Exception:
        return False


def call_sample(
    record: dict,
    config: dict,
    output_root: str,
    chromosomes: list[str],
    distance: int,
    nproc: int,
    force: bool,
) -> dict:
    started = time.time()
    root = Path(output_root)
    sample_id = str(record["sample_id"])
    config_hash = str(config["config_sha256"])
    accepted_config_hashes = {config_hash}
    if not force and output_valid(
        root, sample_id, chromosomes, accepted_config_hashes, distance
    ):
        meta = json.loads((root / "metadata" / f"{sample_id}.json").read_text())
        meta["reused"] = True
        meta["elapsed_seconds_current"] = time.time() - started
        return meta

    current = cooler.Cooler(str(record["uri"]))
    arms = make_arms(current, str(config["assembly"]), chromosomes)
    expected = cooltools.expected_cis(
        current,
        view_df=arms,
        clr_weight_name="weight",
        chunksize=10_000_000,
        nproc=max(1, int(nproc)),
    )
    enriched, engine_qc = call_dots_instrumented(
        current,
        expected,
        arms,
        max_loci_separation=int(distance),
        max_nans_tolerated=int(config["max_nans_tolerated"]),
        lambda_bin_fdr=float(config["lambda_bin_fdr"]),
        tile_size=int(config["dots_tile_size"]),
        nproc=max(1, int(nproc)),
    )
    enriched["condition"] = sample_id
    expected_path = root / "expected" / f"{sample_id}.expected_cis.tsv.gz"
    expected_path.parent.mkdir(parents=True, exist_ok=True)
    expected_tmp = expected_path.with_name(expected_path.name + ".tmp")
    gzip_options = {"method": "gzip", "compresslevel": 1, "mtime": 0}
    expected.to_csv(expected_tmp, sep="\t", index=False, compression=gzip_options)
    expected_tmp.replace(expected_path)
    output_bytes = 0
    per_chromosome = {}
    for chrom in chromosomes:
        output_path = root / "pixels" / sample_id / f"{chrom}.enriched_pixels.tsv.gz"
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_tmp = output_path.with_name(output_path.name + ".tmp")
        frame = enriched.loc[enriched["chrom1"].eq(chrom)].copy()
        frame.to_csv(output_tmp, sep="\t", index=False, compression=gzip_options)
        output_tmp.replace(output_path)
        output_bytes += output_path.stat().st_size
        per_chromosome[str(chrom)] = int(len(frame))
    meta = {
        "status": "pass",
        "sample_id": sample_id,
        "config_sha256": config_hash,
        "engine_version": ENGINE_VERSION,
        "cooltools_version": str(cooltools.__version__),
        "chromosomes": chromosomes,
        "max_loci_separation": int(distance),
        "n_enriched_pixels": int(len(enriched)),
        "enriched_pixels_by_chromosome": per_chromosome,
        "coverage_total_contacts": int(record["contact_sum_verified"]),
        "finite_positive_weight_fraction": float(record["finite_positive_weight_fraction"]),
        "expected_path": str(expected_path),
        "output_size_bytes": int(output_bytes),
        "reused": False,
        **engine_qc,
        "elapsed_seconds": time.time() - started,
    }
    metadata_path = root / "metadata" / f"{sample_id}.json"
    atomic_write_json(metadata_path, meta)
    return meta
