#!/usr/bin/env python3
"""Reject a resumed run when the active cohort differs from its frozen manifest."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    args = parser.parse_args()
    if not args.manifest.is_file():
        raise RuntimeError(
            f"Cannot resume: frozen manifest is missing: {args.manifest}. Start from Stage 0."
        )
    active = pd.read_csv(args.metadata, sep="\t", dtype={"sample_id": str})
    frozen = pd.read_csv(args.manifest, sep="\t", dtype={"sample_id": str})
    active_ids = set(active["sample_id"])
    frozen_ids = set(frozen["sample_id"])
    if active_ids != frozen_ids:
        raise RuntimeError(
            "Cannot resume with a changed cohort. "
            f"active_only={sorted(active_ids - frozen_ids)}, "
            f"frozen_only={sorted(frozen_ids - active_ids)}. "
            "Restart from Stage 0 so that all stages use one sample axis."
        )
    print(f"[resume-check] cohort matches frozen manifest: {len(active_ids)} samples", flush=True)


if __name__ == "__main__":
    main()
