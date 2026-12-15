#!/usr/bin/env python3
"""Build Gaussian-smoothed full-context O/E cosine using the Polaris 90% rule."""

from __future__ import annotations

import argparse
import concurrent.futures
from contextlib import ExitStack
import json
import multiprocessing
import os
from pathlib import Path
import subprocess

import h5py
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

from pipeline_common import atomic_write_json, atomic_write_table, config_sha256, file_sha256


SIMILARITY_VERSION = "polaris_gaussian_sigma1_zero_filled_full224_cosine_v3"
SIMILARITY_EXECUTION_VERSION = "chromosome_parallel_gaussian_batched_gpu_v2"
_SIMILARITY_DEVICE = "cpu"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--oe-dir", type=Path, required=True)
    parser.add_argument("--similarity-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument(
        "--devices",
        default="auto",
        help="auto, cpu, or comma-separated physical CUDA device IDs",
    )
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def discover_cuda_devices() -> list[str]:
    """Select idle, sufficiently roomy GPUs without initializing CUDA in the parent."""
    try:
        output = subprocess.check_output(
            [
                "nvidia-smi",
                "--query-gpu=index,memory.free,utilization.gpu",
                "--format=csv,noheader,nounits",
            ],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        return []
    devices = []
    for line in output.splitlines():
        fields = [field.strip() for field in line.split(",")]
        if len(fields) != 3:
            continue
        try:
            device, free_mib, utilization = fields[0], int(fields[1]), int(fields[2])
        except ValueError:
            continue
        if free_mib >= 12_000 and utilization <= 20:
            devices.append(device)
    return devices


def resolve_devices(requested: str, workers: int) -> list[str]:
    if requested.strip().lower() == "cpu":
        return ["cpu"] * workers
    if requested.strip().lower() == "auto":
        detected = discover_cuda_devices()
        return detected[:workers] if detected else ["cpu"] * workers
    devices = [value.strip() for value in requested.split(",") if value.strip()]
    if not devices:
        raise ValueError("--devices must be auto, cpu, or CUDA IDs")
    return devices[:workers]


def initialize_worker(device_queue) -> None:
    global _SIMILARITY_DEVICE
    physical_device = str(device_queue.get())
    if physical_device == "cpu":
        _SIMILARITY_DEVICE = "cpu"
        return
    os.environ["CUDA_VISIBLE_DEVICES"] = physical_device
    _SIMILARITY_DEVICE = "cuda:0"


def cosine_batch(
    values: np.ndarray,
    batch_available: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Return dense cosine for the batch and the recomputed positive-norm mask.

    Unavailable rows are included in the batched GEMM only to make the operation
    GPU-efficient. They are masked before anything is written, so the scientific
    output is identical to computing each patch's available subset separately.
    """
    if values.ndim != 3 or batch_available.shape != values.shape[:2]:
        raise ValueError(
            f"Cosine batch shape mismatch: values={values.shape}, "
            f"available={batch_available.shape}"
        )
    if _SIMILARITY_DEVICE == "cpu":
        norms = np.linalg.norm(values, axis=2)
        positive = np.isfinite(norms) & (norms > 0)
        safe_norms = np.where(positive, norms, 1.0).astype(np.float32, copy=False)
        normalized = values / safe_norms[:, :, None]
        similarity = np.matmul(normalized, np.swapaxes(normalized, 1, 2))
        return np.clip(similarity, -1.0, 1.0), positive

    import torch

    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    tensor = torch.from_numpy(values).to(_SIMILARITY_DEVICE)
    norms = torch.linalg.vector_norm(tensor, dim=2)
    positive_tensor = torch.isfinite(norms) & norms.gt(0)
    safe_norms = torch.where(positive_tensor, norms, torch.ones_like(norms))
    tensor = tensor / safe_norms.unsqueeze(2)
    similarity = torch.bmm(tensor, tensor.transpose(1, 2)).clamp_(-1.0, 1.0)
    output = similarity.cpu().numpy()
    positive = positive_tensor.cpu().numpy()
    del tensor, norms, positive_tensor, safe_norms, similarity
    return output, positive


def gaussian_smooth_oe_batch(values: np.ndarray, config: dict) -> np.ndarray:
    """Apply the frozen paper-analysis transform without smoothing across patches."""
    if values.ndim != 3:
        raise ValueError(f"Expected patch,row,column array; found {values.shape}")
    matrices = np.asarray(values, dtype=np.float32).copy()
    np.nan_to_num(matrices, copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    return gaussian_filter(
        matrices,
        sigma=(
            0.0,
            float(config["similarity_gaussian_sigma"]),
            float(config["similarity_gaussian_sigma"]),
        ),
        mode=str(config["similarity_gaussian_mode"]),
        cval=float(config["similarity_gaussian_cval"]),
        truncate=float(config["similarity_gaussian_truncate"]),
    )


def cache_valid(
    similarity_path: Path,
    available_path: Path,
    zero_path: Path,
    metadata_path: Path,
    n_patches: int,
    n_samples: int,
    config_hash: str,
    patches_hash: str,
) -> bool:
    if not all(path.is_file() for path in (similarity_path, available_path, zero_path, metadata_path)):
        return False
    try:
        metadata = json.loads(metadata_path.read_text())
        similarity = np.load(similarity_path, mmap_mode="r")
        available = np.load(available_path, mmap_mode="r")
        zero = np.load(zero_path, mmap_mode="r")
        return (
            metadata.get("status") == "pass"
            and metadata.get("cache_version") == SIMILARITY_VERSION
            and metadata.get("config_sha256") == config_hash
            and metadata.get("patch_manifest_sha256") == patches_hash
            and similarity.shape == (n_patches, n_samples, n_samples)
            and similarity.dtype == np.float32
            and available.shape == (n_patches, n_samples)
            and available.dtype == np.bool_
            and zero.shape == (n_patches, n_samples)
            and zero.dtype == np.float32
        )
    except Exception:
        return False


def oe_fingerprint(paths: list[Path]) -> str:
    return config_sha256(
        {
            "files": [
                {"path": str(path), "size": path.stat().st_size, "mtime_ns": path.stat().st_mtime_ns}
                for path in paths
            ]
        }
    )


def build_chromosome(
    chrom: str,
    chrom_patches: pd.DataFrame,
    sample_ids: list[str],
    config: dict,
    oe_dir: Path,
    similarity_dir: Path,
    patches_hash: str,
    batch_size: int,
    force: bool,
) -> dict:
    n_patches = len(chrom_patches)
    n_samples = len(sample_ids)
    similarity_path = similarity_dir / f"{chrom}.similarity.npy"
    available_path = similarity_dir / f"{chrom}.available.npy"
    zero_path = similarity_dir / f"{chrom}.zero_fraction.npy"
    metadata_path = similarity_dir / f"{chrom}.metadata.json"
    config_hash = str(config["config_sha256"])
    if not force and cache_valid(
        similarity_path,
        available_path,
        zero_path,
        metadata_path,
        n_patches,
        n_samples,
        config_hash,
        patches_hash,
    ):
        metadata = json.loads(metadata_path.read_text())
        metadata["reused"] = True
        print(f"[similarity] reuse {chrom}", flush=True)
        return metadata

    oe_paths = [oe_dir / sample_id / f"{chrom}.h5" for sample_id in sample_ids]
    missing = [str(path) for path in oe_paths if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing O/E caches for {chrom}: {missing[:5]}")
    temporary = similarity_path.with_name(similarity_path.name + ".tmp.npy")
    if temporary.exists():
        temporary.unlink()
    similarity_out = np.lib.format.open_memmap(
        temporary,
        mode="w+",
        dtype=np.float32,
        shape=(n_patches, n_samples, n_samples),
    )
    similarity_out[:] = np.nan
    similarity_means = np.full(n_patches, np.nan, dtype=np.float32)
    batch_size = max(1, int(batch_size))
    threshold = float(config["polaris_max_zero_fraction"])
    with ExitStack() as stack:
        handles = [stack.enter_context(h5py.File(path, "r")) for path in oe_paths]
        for handle, sample_id in zip(handles, sample_ids):
            if handle.attrs.get("sample_id") != sample_id or handle["oe"].shape[0] != n_patches:
                raise RuntimeError(f"O/E cache contract mismatch for {sample_id} {chrom}")
        zero_fraction = np.stack(
            [np.asarray(handle["zero_fraction"], dtype=np.float32) for handle in handles],
            axis=1,
        )
        cached_norms = np.stack(
            [np.asarray(handle["norm"], dtype=np.float32) for handle in handles],
            axis=1,
        )
        available = (
            (zero_fraction <= threshold)
            & np.isfinite(cached_norms)
            & (cached_norms > 0)
        )
        for start in range(0, n_patches, batch_size):
            end = min(n_patches, start + batch_size)
            batch_available = available[start:end]
            union_indices = np.flatnonzero(batch_available.any(axis=0))
            if union_indices.size < 2:
                continue
            feature_count = int(config["window_bins"]) ** 2
            values = np.empty(
                (end - start, len(union_indices), feature_count), dtype=np.float32
            )
            for local_sample, sample_index in enumerate(union_indices):
                matrices = gaussian_smooth_oe_batch(
                    np.asarray(
                        handles[int(sample_index)]["oe"][start:end], dtype=np.float32
                    ),
                    config,
                )
                values[:, local_sample] = matrices.reshape(end - start, -1)
            batch_similarity, positive = cosine_batch(
                values, batch_available[:, union_indices]
            )
            for local, patch_index in enumerate(range(start, end)):
                local_available = batch_available[local, union_indices] & positive[local]
                unavailable_after_norm = union_indices[
                    batch_available[local, union_indices] & ~positive[local]
                ]
                if unavailable_after_norm.size:
                    available[patch_index, unavailable_after_norm] = False
                local_positions = np.flatnonzero(local_available)
                indices = union_indices[local_positions]
                if indices.size < 2:
                    continue
                local_similarity = batch_similarity[local][
                    np.ix_(local_positions, local_positions)
                ]
                np.fill_diagonal(local_similarity, 1.0)
                similarity_out[patch_index][np.ix_(indices, indices)] = local_similarity
                pair_values = local_similarity[np.triu_indices(len(indices), 1)]
                similarity_means[patch_index] = float(np.mean(pair_values))
            if end == n_patches or end % max(256, batch_size) == 0:
                print(
                    f"[similarity:{_SIMILARITY_DEVICE}] {chrom} {end}/{n_patches}",
                    flush=True,
                )
    similarity_out.flush()
    del similarity_out
    temporary.replace(similarity_path)
    available_tmp = available_path.with_name(available_path.name + ".tmp.npy")
    zero_tmp = zero_path.with_name(zero_path.name + ".tmp.npy")
    np.save(available_tmp, available, allow_pickle=False)
    np.save(zero_tmp, zero_fraction, allow_pickle=False)
    available_tmp.replace(available_path)
    zero_tmp.replace(zero_path)
    counts = available.sum(axis=1)
    finite_similarity_means = similarity_means[np.isfinite(similarity_means)]
    metadata = {
        "status": "pass",
        "cache_version": SIMILARITY_VERSION,
        "execution_version": SIMILARITY_EXECUTION_VERSION,
        "compute_device": _SIMILARITY_DEVICE,
        "batch_size": int(batch_size),
        "feature_policy": "zero_filled_then_gaussian_sigma1_full_224x224_no_triangle_no_symmetrization",
        "similarity_transform": str(config["similarity_transform"]),
        "gaussian_sigma": [0.0, float(config["similarity_gaussian_sigma"]),
                           float(config["similarity_gaussian_sigma"])],
        "gaussian_mode": str(config["similarity_gaussian_mode"]),
        "gaussian_cval": float(config["similarity_gaussian_cval"]),
        "gaussian_truncate": float(config["similarity_gaussian_truncate"]),
        "invalid_value_policy": "zero_before_smoothing",
        "availability_policy": "zero_fraction_le_0.90_and_positive_norm",
        "chrom": chrom,
        "n_patches": n_patches,
        "n_samples": n_samples,
        "minimum_available_samples": int(counts.min()),
        "median_available_samples": float(np.median(counts)),
        "maximum_available_samples": int(counts.max()),
        "mean_pairwise_similarity": (
            float(np.mean(finite_similarity_means))
            if len(finite_similarity_means)
            else None
        ),
        "config_sha256": config_hash,
        "patch_manifest_sha256": patches_hash,
        "oe_cache_fingerprint": oe_fingerprint(oe_paths),
        "reused": False,
    }
    atomic_write_json(metadata_path, metadata)
    return metadata


def main() -> None:
    args = parse_args()
    args.similarity_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    if not (
        config.get("similarity_transform") == "gaussian_sigma1_zero_filled_full224"
        and float(config.get("similarity_gaussian_sigma", -1)) == 1.0
        and config.get("similarity_gaussian_mode") == "constant"
        and float(config.get("similarity_gaussian_cval", -1)) == 0.0
        and float(config.get("similarity_gaussian_truncate", -1)) == 4.0
    ):
        raise RuntimeError(
            "Effective config is not the approved zero-filled Gaussian sigma=1 similarity"
        )
    manifest_path = args.result_dir / "sample_manifest.tsv"
    patches_path = args.result_dir / "patch_manifest.tsv"
    manifest = pd.read_csv(manifest_path, sep="\t")
    patches = pd.read_csv(patches_path, sep="\t")
    patches_hash = file_sha256(patches_path)
    sample_ids = manifest["sample_id"].astype(str).tolist()
    grouped = [
        (str(chrom), frame.sort_values("chrom_patch_index").reset_index(drop=True))
        for chrom, frame in patches.groupby("chrom", sort=False)
    ]
    workers = max(1, min(int(args.workers), len(grouped), os.cpu_count() or 1))
    devices = resolve_devices(str(args.devices), workers)
    workers = min(workers, len(devices))
    print(
        f"[similarity] execution={SIMILARITY_EXECUTION_VERSION} workers={workers} "
        f"devices={','.join(devices)} batch_size={args.batch_size}",
        flush=True,
    )
    manager = multiprocessing.Manager()
    device_queue = manager.Queue()
    for device in devices:
        device_queue.put(device)
    metadata_by_chrom: dict[str, dict] = {}
    context = multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers,
        mp_context=context,
        initializer=initialize_worker,
        initargs=(device_queue,),
    ) as executor:
        futures = {
            executor.submit(
                build_chromosome,
                chrom,
                frame,
                sample_ids,
                config,
                args.oe_dir,
                args.similarity_dir,
                patches_hash,
                int(args.batch_size),
                args.force,
            ): chrom
            for chrom, frame in grouped
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            chrom = futures[future]
            try:
                metadata_by_chrom[chrom] = future.result()
            except Exception as error:
                raise RuntimeError(f"Similarity failed for {chrom}: {error}") from error
            print(
                f"[similarity] chromosome {completed}/{len(grouped)} complete: {chrom}",
                flush=True,
            )
    manager.shutdown()
    metadata_rows = [metadata_by_chrom[chrom] for chrom, _ in grouped]
    patch_rows = []
    sample_available = np.zeros(len(sample_ids), dtype=np.int64)
    for chrom, frame in grouped:
        available = np.load(args.similarity_dir / f"{chrom}.available.npy", mmap_mode="r")
        zero = np.load(args.similarity_dir / f"{chrom}.zero_fraction.npy", mmap_mode="r")
        sample_available += np.asarray(available.sum(axis=0), dtype=np.int64)
        for index, patch in frame.iterrows():
            patch_rows.append(
                {
                    "patch_index": int(patch.patch_index),
                    "patch_id": str(patch.patch_id),
                    "chrom": str(chrom),
                    "offset_bins": int(patch.offset_bins),
                    "n_available_samples": int(available[index].sum()),
                    "available_sample_fraction": float(available[index].mean()),
                    "zero_fraction_median": float(np.median(zero[index])),
                    "zero_fraction_p90": float(np.percentile(zero[index], 90)),
                    "zero_fraction_maximum": float(np.max(zero[index])),
                }
            )
    patch_qc = pd.DataFrame(patch_rows).sort_values("patch_index")
    atomic_write_table(patch_qc, args.result_dir / "patch_sparsity.tsv.gz")
    atomic_write_table(
        pd.DataFrame(
            {
                "sample_id": sample_ids,
                "n_available_patches": sample_available,
                "available_patch_fraction": sample_available / len(patches),
            }
        ),
        args.result_dir / "sample_local_usability.tsv",
    )
    qc = {
        "status": "pass",
        "cache_version": SIMILARITY_VERSION,
        "execution_version": SIMILARITY_EXECUTION_VERSION,
        "workers": int(workers),
        "devices": devices,
        "batch_size": int(args.batch_size),
        "similarity_transform": str(config["similarity_transform"]),
        "gaussian_sigma": float(config["similarity_gaussian_sigma"]),
        "n_chromosomes": len(metadata_rows),
        "n_patches": int(len(patches)),
        "n_samples": int(len(sample_ids)),
        "mean_available_sample_fraction": float(patch_qc["available_sample_fraction"].mean()),
        "fraction_patches_with_at_least_two_samples": float(
            patch_qc["n_available_samples"].ge(2).mean()
        ),
        "config_sha256": str(config["config_sha256"]),
        "patch_manifest_sha256": patches_hash,
    }
    atomic_write_json(args.result_dir / "similarity_stage_qc.json", qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
