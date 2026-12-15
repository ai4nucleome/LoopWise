#!/usr/bin/env python3
"""Publish independent patch/DTC-group UnionLoops calls without locus merging.

Stage 6 has already completed the full UnionLoops operation, including the
corrected singleton filter, inside every patch/DTC group. This stage only
concatenates chromosome files and publishes sample calls only for contributors.
Group membership is separate provenance, never a call. It never merges exact
coordinates, performs radius matching, runs BIRCH, or chooses another peak.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import io
import json
import os
from pathlib import Path

import pandas as pd

from pipeline_common import atomic_write_json, atomic_write_table, file_sha256


PUBLISH_VERSION = "preserve_patch_dtc_group_calls_v3.2_support"
BEDPE = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--loop-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def write_sample_annotation(
    sample_id: str, sample: pd.DataFrame, output_dir: Path
) -> str:
    atomic_write_table(
        sample,
        output_dir / f"{sample_id}.group_unionloops_annotations.bedpe.gz",
    )
    return sample_id


def bedpe_first(frame: pd.DataFrame) -> pd.DataFrame:
    if frame.empty:
        return frame.reset_index(drop=True)
    return frame.loc[:, BEDPE + [column for column in frame if column not in BEDPE]].reset_index(drop=True)


def build_sample_annotations(
    passing: pd.DataFrame, evidence: pd.DataFrame
) -> pd.DataFrame:
    """Legacy membership expansion; NOT a sample-call table. Compatibility only."""
    columns = [
        "sample_id", *BEDPE, "group_loop_id", "patch_id", "cluster_id",
        "sample_has_significant_pixel_evidence", "n_cluster_samples",
        "n_supporting_samples", "cluster_samples", "supporting_samples",
        "unionloops_filter_decision", "annotation_source",
    ]
    if passing.empty:
        return pd.DataFrame(columns=columns)
    annotations = passing[[
        "group_loop_id", "patch_id", "cluster_id", *BEDPE,
        "cluster_samples", "supporting_samples", "n_cluster_samples",
        "n_supporting_samples", "unionloops_filter_decision",
    ]].copy()
    annotations["sample_id"] = annotations["cluster_samples"].astype(str).str.split("&")
    annotations = annotations.explode("sample_id", ignore_index=True)
    annotations = annotations.loc[annotations["sample_id"].astype(str).ne("")].copy()
    supporting_pairs = evidence[["group_loop_id", "sample_id"]].drop_duplicates()
    supporting_pairs["sample_has_significant_pixel_evidence"] = True
    annotations = annotations.merge(
        supporting_pairs,
        on=["group_loop_id", "sample_id"],
        how="left",
        validate="one_to_one",
    )
    annotations["sample_has_significant_pixel_evidence"] = annotations[
        "sample_has_significant_pixel_evidence"
    ].eq(True)
    annotations["annotation_source"] = "dtc_group_unionloops"
    return annotations[columns].sort_values(
        ["sample_id", "chrom1", "start1", "start2", "patch_id", "cluster_id"],
        kind="stable",
    ).reset_index(drop=True)


def build_support_associations(passing: pd.DataFrame, evidence: pd.DataFrame) -> pd.DataFrame:
    """One call per actual contributor, not per DTC-group member."""
    pairs = evidence[["group_loop_id", "sample_id"]].drop_duplicates()
    pairs = pairs.loc[pairs.group_loop_id.isin(passing.group_loop_id)]
    out = pairs.merge(passing, on="group_loop_id", validate="many_to_one")
    out["sample_has_significant_pixel_evidence"] = True
    out["annotation_source"] = "pooled_component_contributor"
    return bedpe_first(out).sort_values(["sample_id", "group_loop_id"], kind="stable").reset_index(drop=True)


def build_group_membership(passing: pd.DataFrame) -> pd.DataFrame:
    """Membership is not a loop call; no call class or strength is published here."""
    out = passing[["group_loop_id", "patch_id", "cluster_id", "cluster_samples", "supporting_samples"]].copy()
    out["sample_id"] = out.cluster_samples.str.split("&")
    out = out.explode("sample_id", ignore_index=True)
    out = out.loc[out.sample_id.notna() & out.sample_id.ne("")].copy()
    out["is_supporting"] = [sid in str(support).split("&") for sid, support in zip(out.sample_id, out.supporting_samples)]
    return out.drop(columns=["cluster_samples", "supporting_samples"])


def write_group_membership(frame: pd.DataFrame, path: Path) -> None:
    """Atomic provenance TSV. Readers must use pandas.read_csv(..., comment='#')."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with gzip.GzipFile(filename=str(temporary), mode="wb", mtime=0) as raw:
        with io.TextIOWrapper(raw, encoding="utf-8") as handle:
            handle.write("# membership is not a loop call\n")
            frame.to_csv(handle, sep="\t", index=False)
    temporary.replace(path)


def main() -> None:
    args = parse_args()
    args.loop_dir.mkdir(parents=True, exist_ok=True)
    config = json.loads((args.result_dir / "effective_config.json").read_text())
    if config.get("catalog_consolidation_mode") != "none_preserve_patch_dtc_group_calls":
        raise RuntimeError("Effective config does not authorize group-call publication")
    index_path = args.loop_dir / "group_unionloops_index.tsv"
    index_hash = file_sha256(index_path)
    qc_path = args.result_dir / "group_catalog_qc.json"
    required = [
        args.loop_dir / "group_loops_all.bedpe",
        args.loop_dir / "group_loops_unionloops_pass.bedpe",
        args.loop_dir / "group_loops_shared2.bedpe",
        args.loop_dir / "group_loop_evidence.tsv.gz",
        args.loop_dir / "sample_loop_annotations.tsv.gz",
        args.loop_dir / "sample_loop_support.tsv.gz",
        args.loop_dir / "group_membership.tsv.gz",
    ]
    if not args.force and qc_path.is_file() and all(path.is_file() for path in required):
        old = json.loads(qc_path.read_text())
        if (
            old.get("status") == "pass"
            and old.get("publish_version") == PUBLISH_VERSION
            and old.get("config_sha256") == config["config_sha256"]
            and old.get("group_unionloops_index_sha256") == index_hash
        ):
            print("[publish-groups] reuse validated group annotations", flush=True)
            return

    index = pd.read_csv(index_path, sep="\t")
    loop_frames = [pd.read_csv(path, sep="\t") for path in index["group_loops_path"]]
    evidence_frames = [pd.read_csv(path, sep="\t") for path in index["group_evidence_path"]]
    loops = pd.concat(loop_frames, ignore_index=True) if loop_frames else pd.DataFrame()
    evidence = pd.concat(evidence_frames, ignore_index=True) if evidence_frames else pd.DataFrame()
    if len(loops) and loops["group_loop_id"].duplicated().any():
        raise RuntimeError("group_loop_id must be globally unique")
    if len(evidence) and not set(evidence["group_loop_id"]).issubset(set(loops["group_loop_id"])):
        raise RuntimeError("Evidence references an unknown group loop")

    passing = loops.loc[loops["passes_unionloops_filter"]].copy()
    shared2 = passing.loc[passing["n_supporting_samples"].ge(2)].copy()
    loops = bedpe_first(loops.sort_values(["chrom1", "start1", "start2", "patch_id", "cluster_id"], kind="stable"))
    passing = bedpe_first(passing.sort_values(["chrom1", "start1", "start2", "patch_id", "cluster_id"], kind="stable"))
    shared2 = bedpe_first(shared2.sort_values(["chrom1", "start1", "start2", "patch_id", "cluster_id"], kind="stable"))
    annotations = build_sample_annotations(passing, evidence)
    support = build_support_associations(passing, evidence)
    membership = build_group_membership(passing)

    atomic_write_table(loops, args.loop_dir / "group_loops_all.bedpe")
    atomic_write_table(passing, args.loop_dir / "group_loops_unionloops_pass.bedpe")
    atomic_write_table(shared2, args.loop_dir / "group_loops_shared2.bedpe")
    atomic_write_table(evidence, args.loop_dir / "group_loop_evidence.tsv.gz")
    atomic_write_table(annotations, args.loop_dir / "sample_loop_annotations.tsv.gz")
    atomic_write_table(support, args.loop_dir / "sample_loop_support.tsv.gz")
    write_group_membership(membership, args.loop_dir / "group_membership.tsv.gz")

    manifest = pd.read_csv(args.result_dir / "sample_manifest.tsv", sep="\t")
    per_sample_dir = args.loop_dir / "per_sample_annotations"
    sample_ids = manifest["sample_id"].astype(str).tolist()
    annotations_by_sample = {
        str(sample_id): frame.reset_index(drop=True)
        for sample_id, frame in support.groupby("sample_id", sort=False)
    }
    empty = support.iloc[:0].copy()
    workers = max(1, min(int(args.workers), len(sample_ids), os.cpu_count() or 1))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(
                write_sample_annotation,
                sample_id,
                annotations_by_sample.get(sample_id, empty),
                per_sample_dir,
            ): sample_id
            for sample_id in sample_ids
        }
        for completed, future in enumerate(concurrent.futures.as_completed(futures), 1):
            future.result()
            if completed % 20 == 0 or completed == len(futures):
                print(
                    f"[publish-groups] per-sample files {completed}/{len(futures)}",
                    flush=True,
                )

    coordinate_sizes = (
        loops.groupby(BEDPE, observed=True).size() if len(loops) else pd.Series(dtype=int)
    )
    qc = {
        "status": "pass",
        "publish_version": PUBLISH_VERSION,
        "catalog_consolidation_mode": "none_preserve_patch_dtc_group_calls",
        "cross_group_coordinate_consolidation_performed": False,
        "radius_matching_performed": False,
        "second_birch_pass_performed": False,
        "representative_reselection_performed": False,
        "primary_output": "group_loops_unionloops_pass.bedpe",
        "n_group_loops_all": int(len(loops)),
        "n_group_loops_unionloops_pass": int(len(passing)),
        "n_group_loops_shared2": int(len(shared2)),
        "n_exact_coordinate_groups_with_multiple_group_calls": int((coordinate_sizes > 1).sum()),
        "n_group_calls_participating_in_exact_coordinate_duplicates": int(coordinate_sizes[coordinate_sizes > 1].sum()),
        "n_group_loop_evidence_rows": int(len(evidence)),
        "n_sample_loop_annotations": int(len(annotations)),
        "sample_loop_annotations_semantics": "legacy_membership_expansion",
        "legacy_annotations_are_calls": False,
        "n_supporting_associations": int(len(support)),
        "n_group_membership_rows": int(len(membership)),
        "group_membership_semantics": "provenance_not_loop_calls",
        "group_membership_tsv_comment_prefix": "#",
        "per_sample_annotation_semantics": "contributor_support_only",
        "n_per_sample_annotation_files": int(len(manifest)),
        "per_sample_write_workers": int(workers),
        "config_sha256": str(config["config_sha256"]),
        "group_unionloops_index_sha256": index_hash,
    }
    atomic_write_json(qc_path, qc)
    print(json.dumps(qc, indent=2), flush=True)


if __name__ == "__main__":
    main()
