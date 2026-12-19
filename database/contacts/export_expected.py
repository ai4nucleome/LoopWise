#!/usr/bin/env python
"""Export the stored chromosome-wide expected vectors from the O/E caches of the pipeline run into one file. They are needed to compute O/E from the source Hi-C maps. Values are copied unchanged."""
import argparse
import os

import h5py
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

RUN = str(paths.RUN)
parser = argparse.ArgumentParser()
parser.add_argument("--output", default=str(paths.EXPECTED))
args = parser.parse_args()
cfg = settings.run_config()
root = cfg["durable_root"]
man = pd.read_csv(f"{RUN}/sample_manifest.tsv", sep="\t")
chroms = settings.chromosomes()
n_distances = int(cfg["expected_max_distance_bins"]) + 1
out = np.full((len(man), len(chroms), n_distances), np.nan, dtype=np.float64)
for i, sid in enumerate(man.sample_id):
    for j, c in enumerate(chroms):
        with h5py.File(f"{root}/oe/{sid}/{c}.h5", "r") as h:
            assert h.attrs["status"] == "pass" and h.attrs["sample_id"] == sid and h.attrs["chrom"] == c
            e = h["expected"][:]
            assert e.shape == (n_distances,)
            out[i, j] = e
os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
with h5py.File(args.output + ".tmp", "w") as h:
    h["expected"] = out
    h["sample_id"] = man.sample_id.to_numpy().astype("S")
    h["chrom"] = np.array(chroms, dtype="S")
    h.attrs["source"] = "production O/E caches (durable_root/oe/<sample>/<chrom>.h5, dataset 'expected'), copied unchanged"
    h.attrs["definition"] = ("chromosome-wide mean balanced contact per diagonal over valid observed pixels, "
                             f"distances 0..{n_distances - 1} bins ({settings.resolution()} bp)")
    h.attrs["release"] = settings.RELEASE
os.replace(args.output + ".tmp", args.output)
print("ok", out.shape, int(np.isnan(out).sum()), "NaN entries")
