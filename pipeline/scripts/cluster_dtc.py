#!/usr/bin/env python3
"""Run frozen average-linkage DTC and emit explicit singleton fallback provenance."""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from dynamicTreeCut import cutreeHybrid
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_samples

from pipeline_common import (
    atomic_write_json,
    atomic_write_table,
    canonicalize_dtc_labels,
    file_sha256,
    stable_cluster_id,
)


_SIMILARITY: np.ndarray | None = None
_AVAILABLE: np.ndarray | None = None
_CONFIG: dict | None = None
DTC_VERSION = "average_dtc_gaussian_sigma1_pam_mcs2_v3"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--similarity-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=48)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def initialize_worker(similarity_path: str, available_path: str, config: dict) -> None:
    global _SIMILARITY, _AVAILABLE, _CONFIG
    _SIMILARITY = np.load(similarity_path, mmap_mode="r")
    _AVAILABLE = np.load(available_path, mmap_mode="r")
    _CONFIG = config


def cluster_patch(index: int) -> tuple[int, np.ndarray]:
    assert _SIMILARITY is not None and _AVAILABLE is not None and _CONFIG is not None
    available = np.asarray(_AVAILABLE[index], dtype=bool)
    output = np.zeros(available.size, dtype=np.int16)
    indices = np.flatnonzero(available)
    if indices.size < 2:
        return index, output
    similarity = np.asarray(_SIMILARITY[index][np.ix_(indices, indices)], dtype=np.float64)
    if not np.isfinite(similarity).all():
        raise RuntimeError(f"Non-finite available similarity at patch {index}")
    distance = np.clip(1.0 - similarity, 0.0, 2.0)
    np.fill_diagonal(distance, 0.0)
    if indices.size == 2:
        raw = np.ones(2, dtype=int)
    else:
        tree = linkage(squareform(distance, checks=True), method="average")
        reference_height = float(tree[0, 2])
        cut_height = 0.99 * (float(tree[:, 2].max()) - reference_height) + reference_height
        result = cutreeHybrid(
            tree,
            distM=distance,
            cutHeight=cut_height,
            minClusterSize=int(_CONFIG["dtc_min_cluster_size"]),
            deepSplit=int(_CONFIG["dtc_deep_split"]),
            pamStage=bool(_CONFIG["dtc_pam_stage"]),
            pamRespectsDendro=bool(_CONFIG["dtc_pam_respects_dendro"]),
            verbose=0,
        )
        raw = result["labels"] if isinstance(result, dict) else result
    output[indices] = canonicalize_dtc_labels(np.asarray(raw)).astype(np.int16)
    return index, output


def labels_valid(
    path: Path,
    meta_path: Path,
    shape: tuple[int, int],
    config_hash: str,
    similarity_metadata_sha256: str,
) -> bool:
    if not path.is_file() or not meta_path.is_file():
        return False
    try:
        labels = np.load(path, mmap_mode="r")
        meta = json.loads(meta_path.read_text())
        return (
            labels.shape == shape
            and labels.dtype == np.int16
            and meta.get("status") == "pass"
            and meta.get("dtc_version") == DTC_VERSION
            and meta.get("config_sha256") == config_hash
            and meta.get("similarity_metadata_sha256") == similarity_metadata_sha256
        )
    except Exception:
        return False


def medoid_geometry(
    similarity: np.ndarray,
    labels: np.ndarray,
    available: np.ndarray,
    sample_ids: list[str],
) -> tuple[dict[int, dict], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = len(labels)
    own = np.full(n, np.nan, dtype=float)
    nearest = np.full(n, np.nan, dtype=float)
    margin = np.full(n, np.nan, dtype=float)
    silhouettes = np.full(n, np.nan, dtype=float)
    geometry: dict[int, dict] = {}
    dtc_labels = sorted(set(labels[available]).difference({0}))
    medoids: dict[int, int] = {}
    for label in dtc_labels:
        indices = np.flatnonzero((labels == label) & available)
        local = similarity[np.ix_(indices, indices)]
        medoid = int(indices[int(np.nanargmax(np.nanmean(local, axis=1)))])
        medoids[label] = medoid
        own[indices] = similarity[indices, medoid]
    for label in dtc_labels:
        indices = np.flatnonzero((labels == label) & available)
        others = [medoid for other, medoid in medoids.items() if other != label]
        if others:
            nearest[indices] = np.nanmax(similarity[np.ix_(indices, others)], axis=1)
            margin[indices] = own[indices] - nearest[indices]
    available_indices = np.flatnonzero(available)
    if len(dtc_labels) >= 2 and len(dtc_labels) < len(available_indices):
        distance = np.clip(1.0 - similarity[np.ix_(available_indices, available_indices)], 0, 2)
        try:
            silhouettes[available_indices] = silhouette_samples(
                distance, labels[available_indices], metric="precomputed"
            )
        except ValueError:
            pass
    for label in dtc_labels:
        indices = np.flatnonzero((labels == label) & available)
        local = similarity[np.ix_(indices, indices)]
        pairs = local[np.triu_indices(len(indices), 1)] if len(indices) > 1 else np.asarray([])
        local_margins = margin[indices]
        finite_margins = local_margins[np.isfinite(local_margins)]
        geometry[label] = {
            "cluster_label": int(label),
            "cluster_size": int(len(indices)),
            "medoid_sample_id": sample_ids[medoids[label]],
            "within_cosine_mean": float(np.mean(pairs)) if len(pairs) else math.nan,
            "within_cosine_median": float(np.median(pairs)) if len(pairs) else math.nan,
            "within_cosine_p10": float(np.percentile(pairs, 10)) if len(pairs) else math.nan,
            "within_cosine_minimum": float(np.min(pairs)) if len(pairs) else math.nan,
            "margin_mean": float(np.mean(finite_margins)) if len(finite_margins) else math.nan,
            "negative_margin_fraction": (
                float(np.mean(finite_margins < 0)) if len(finite_margins) else math.nan
            ),
        }
    return geometry, own, nearest, margin, silhouettes


def main() -> None:
    args = parse_args()
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    if not (
        config["linkage"] == "average"
        and int(config["dtc_deep_split"]) == 2
        and int(config["dtc_min_cluster_size"]) == 2
        and config.get("dtc_pam_stage") is True
        and config.get("dtc_pam_respects_dendro") is True
        and config.get("similarity_transform") == "gaussian_sigma1_zero_filled_full224"
    ):
        raise RuntimeError(
            "Production DTC must use Gaussian sigma=1 cosine, average linkage, "
            "deepSplit=2, MCS=2, and PAM=True"
        )
    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    patches = pd.read_csv(args.result_dir / "patch_manifest.tsv", sep="\t")
    sample_ids = manifest["sample_id"].astype(str).tolist()
    workers = max(1, min(int(args.workers), os.cpu_count() or 1))
    assignment_path = args.result_dir / "cluster_assignments.tsv.gz"
    sample_geometry_path = args.result_dir / "sample_geometry.tsv.gz"
    assignment_tmp = assignment_path.with_name(assignment_path.name + ".tmp")
    sample_tmp = sample_geometry_path.with_name(sample_geometry_path.name + ".tmp")
    metric_rows: list[dict] = []
    cluster_rows: list[dict] = []
    wrote_assign_header = False
    wrote_sample_header = False
    with gzip.open(assignment_tmp, "wt", compresslevel=1) as assignment_handle, gzip.open(
        sample_tmp, "wt", compresslevel=1
    ) as sample_handle:
        for chrom, chrom_patches in patches.groupby("chrom", sort=False):
            chrom_patches = chrom_patches.sort_values("chrom_patch_index").reset_index(drop=True)
            similarity_path = args.similarity_dir / f"{chrom}.similarity.npy"
            available_path = args.similarity_dir / f"{chrom}.available.npy"
            similarity_meta_path = args.similarity_dir / f"{chrom}.metadata.json"
            labels_path = args.similarity_dir / f"{chrom}.dtc_labels.npy"
            labels_meta = args.similarity_dir / f"{chrom}.dtc_labels.json"
            if not similarity_meta_path.is_file():
                raise FileNotFoundError(similarity_meta_path)
            similarity_meta = json.loads(similarity_meta_path.read_text())
            if not (
                similarity_meta.get("status") == "pass"
                and similarity_meta.get("config_sha256") == config["config_sha256"]
                and similarity_meta.get("similarity_transform")
                == "gaussian_sigma1_zero_filled_full224"
            ):
                raise RuntimeError(f"Unapproved similarity cache for {chrom}")
            similarity_metadata_sha256 = file_sha256(similarity_meta_path)
            similarity = np.load(similarity_path, mmap_mode="r")
            available = np.load(available_path, mmap_mode="r")
            shape = available.shape
            if args.force or not labels_valid(
                labels_path,
                labels_meta,
                shape,
                str(config["config_sha256"]),
                similarity_metadata_sha256,
            ):
                labels = np.zeros(shape, dtype=np.int16)
                with concurrent.futures.ProcessPoolExecutor(
                    max_workers=min(workers, len(chrom_patches)),
                    initializer=initialize_worker,
                    initargs=(str(similarity_path), str(available_path), config),
                ) as executor:
                    for completed, (index, values) in enumerate(
                        executor.map(cluster_patch, range(len(chrom_patches)), chunksize=8), 1
                    ):
                        labels[index] = values
                        if completed % 100 == 0 or completed == len(chrom_patches):
                            print(f"[dtc] {chrom} {completed}/{len(chrom_patches)}", flush=True)
                labels_tmp = labels_path.with_name(labels_path.name + ".tmp.npy")
                np.save(labels_tmp, labels, allow_pickle=False)
                labels_tmp.replace(labels_path)
                atomic_write_json(
                    labels_meta,
                    {
                        "status": "pass",
                        "dtc_version": DTC_VERSION,
                        "config_sha256": str(config["config_sha256"]),
                        "similarity_metadata_sha256": similarity_metadata_sha256,
                        "shape": list(shape),
                    },
                )
            else:
                labels = np.load(labels_path, mmap_mode="r")
                print(f"[dtc] reuse {chrom}", flush=True)

            for local_index, patch in chrom_patches.iterrows():
                local_available = np.asarray(available[local_index], dtype=bool)
                raw_labels = np.asarray(labels[local_index], dtype=int)
                local_similarity = np.asarray(similarity[local_index], dtype=float)
                geometry, own, nearest, margins, silhouettes = medoid_geometry(
                    local_similarity, raw_labels, local_available, sample_ids
                )
                final_labels = raw_labels.copy()
                next_label = int(final_labels.max()) + 1
                statuses = np.empty(len(sample_ids), dtype=object)
                n_available = int(local_available.sum())
                for sample_index in range(len(sample_ids)):
                    if not local_available[sample_index]:
                        final_labels[sample_index] = next_label
                        next_label += 1
                        statuses[sample_index] = "fallback_unavailable_singleton"
                    elif n_available < 2:
                        final_labels[sample_index] = next_label
                        next_label += 1
                        statuses[sample_index] = "fallback_insufficient_comparators_singleton"
                    else:
                        cluster_size = int(np.sum(raw_labels == raw_labels[sample_index]))
                        statuses[sample_index] = "dtc_singleton" if cluster_size == 1 else "dtc_cluster"
                label_to_id = {}
                for label in sorted(set(final_labels)):
                    members = [sample_ids[i] for i in np.flatnonzero(final_labels == label)]
                    label_to_id[label] = stable_cluster_id(str(patch.patch_id), members)
                    if label in geometry:
                        cluster_rows.append(
                            {
                                "patch_index": int(patch.patch_index),
                                "patch_id": str(patch.patch_id),
                                "chrom": str(chrom),
                                "offset_bins": int(patch.offset_bins),
                                "cluster_id": label_to_id[label],
                                "assignment_status": "dtc",
                                **geometry[label],
                            }
                        )
                    else:
                        cluster_rows.append(
                            {
                                "patch_index": int(patch.patch_index),
                                "patch_id": str(patch.patch_id),
                                "chrom": str(chrom),
                                "offset_bins": int(patch.offset_bins),
                                "cluster_id": label_to_id[label],
                                "assignment_status": str(statuses[np.flatnonzero(final_labels == label)[0]]),
                                "cluster_label": int(label),
                                "cluster_size": 1,
                                "medoid_sample_id": members[0],
                            }
                        )
                assignment = pd.DataFrame(
                    {
                        "patch_index": int(patch.patch_index),
                        "patch_id": str(patch.patch_id),
                        "chrom": str(chrom),
                        "chrom_patch_index": int(patch.chrom_patch_index),
                        "offset_bins": int(patch.offset_bins),
                        "sample_id": sample_ids,
                        "available": local_available,
                        "assignment_status": statuses,
                        "cluster_label": final_labels,
                        "cluster_id": [label_to_id[value] for value in final_labels],
                        "cosine_to_medoid": own,
                        "nearest_other_medoid_cosine": nearest,
                        "margin": margins,
                        "silhouette": silhouettes,
                    }
                )
                assignment.to_csv(
                    assignment_handle, sep="\t", index=False, header=not wrote_assign_header
                )
                wrote_assign_header = True
                assignment[
                    [
                        "patch_index", "patch_id", "sample_id", "cluster_id",
                        "cosine_to_medoid", "nearest_other_medoid_cosine", "margin", "silhouette",
                    ]
                ].to_csv(sample_handle, sep="\t", index=False, header=not wrote_sample_header)
                wrote_sample_header = True
                sizes = assignment.groupby("cluster_id").size().to_numpy(dtype=int)
                dtc_geometry = [value for value in geometry.values()]
                within = [value["within_cosine_mean"] for value in dtc_geometry if np.isfinite(value["within_cosine_mean"])]
                metric_rows.append(
                    {
                        "patch_index": int(patch.patch_index),
                        "patch_id": str(patch.patch_id),
                        "chrom": str(chrom),
                        "offset_bins": int(patch.offset_bins),
                        "n_available_samples": n_available,
                        "n_fallback_samples": int((~local_available).sum()) + int(n_available < 2) * n_available,
                        "n_clusters_total": int(len(sizes)),
                        "n_dtc_clusters": int(len(geometry)),
                        "largest_cluster_fraction_all_samples": float(sizes.max() / len(sample_ids)),
                        "singleton_sample_fraction_all_samples": float(sizes[sizes == 1].sum() / len(sample_ids)),
                        "within_cluster_cosine_mean": float(np.mean(within)) if within else math.nan,
                        "negative_margin_fraction": float(np.mean(margins[np.isfinite(margins)] < 0)) if np.isfinite(margins).any() else math.nan,
                    }
                )
    assignment_tmp.replace(assignment_path)
    sample_tmp.replace(sample_geometry_path)
    metrics = pd.DataFrame(metric_rows).sort_values("patch_index")
    clusters = pd.DataFrame(cluster_rows).sort_values(["patch_index", "cluster_label"])
    atomic_write_table(metrics, args.result_dir / "patch_cluster_metrics.tsv")
    atomic_write_table(clusters, args.result_dir / "cluster_geometry.tsv.gz")
    qc = {
        "status": "pass",
        "dtc_version": DTC_VERSION,
        "linkage": "average",
        "dtc_deep_split": int(config["dtc_deep_split"]),
        "dtc_min_cluster_size": int(config["dtc_min_cluster_size"]),
        "dtc_pam_stage": bool(config["dtc_pam_stage"]),
        "dtc_pam_respects_dendro": bool(config["dtc_pam_respects_dendro"]),
        "similarity_transform": str(config["similarity_transform"]),
        "n_patches": int(len(metrics)),
        "n_samples": int(len(sample_ids)),
        "mean_fallback_sample_fraction": float(
            (metrics["n_fallback_samples"] / len(sample_ids)).mean()
        ),
        "mean_largest_cluster_fraction": float(metrics["largest_cluster_fraction_all_samples"].mean()),
        "mean_dtc_clusters": float(metrics["n_dtc_clusters"].mean()),
    }
    atomic_write_json(args.result_dir / "clustering_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
