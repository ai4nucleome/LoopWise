#!/usr/bin/env python
"""Export the stored chromosome-wide 5-kb expected vectors (896 distances) from the production O/E
caches into one file. They are needed to compute O/E from the source Hi-C maps. Values are copied unchanged."""
import json
import argparse
import os

import h5py
import numpy as np
import pandas as pd
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

RUN = str(paths.RUN)
parser = argparse.ArgumentParser()
parser.add_argument("--output", default=str(paths.EXPECTED))
args = parser.parse_args()
cfg = json.load(open(f"{RUN}/effective_config.json"))
root = cfg["durable_root"]
man = pd.read_csv(f"{RUN}/sample_manifest.tsv", sep="\t")
chroms = [f"chr{i}" for i in range(1, 23)]
out = np.full((len(man), 22, 896), np.nan, dtype=np.float64)
for i, sid in enumerate(man.sample_id):
    for j, c in enumerate(chroms):
        with h5py.File(f"{root}/oe/{sid}/{c}.h5", "r") as h:
            assert h.attrs["status"] == "pass" and h.attrs["sample_id"] == sid and h.attrs["chrom"] == c
            e = h["expected"][:]
            assert e.shape == (896,)
            out[i, j] = e
os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
with h5py.File(args.output + ".tmp", "w") as h:
    h["expected"] = out
    h["sample_id"] = man.sample_id.to_numpy().astype("S")
    h["chrom"] = np.array(chroms, dtype="S")
    h.attrs["source"] = "production O/E caches (durable_root/oe/<sample>/<chrom>.h5, dataset 'expected'), copied unchanged"
    h.attrs["definition"] = ("chromosome-wide mean balanced contact per diagonal over valid observed pixels, "
                             "distances 0..895 bins (5 kb)")
    h.attrs["release"] = paths.RELEASE
os.replace(args.output + ".tmp", args.output)
print("ok", out.shape, int(np.isnan(out).sum()), "NaN entries")
