"""Shared helpers for the LoopWise annotation layers.

Loop anchors are exact 5-kb bins, so a point at 0-based position p lies in anchor bin p // 5000 and an interval
[s, e) touches bins s // 5000 … (e - 1) // 5000. Only bins that are loop anchors (core.anchor) are kept.
"""
import csv
import io
import json
import os
import time
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

import numpy as np
import pandas as pd
import psycopg

RAW = str(paths.RAW)
VALIDATION = str(paths.VALIDATION)
DSN = paths.DSN
BACKGROUNDS = str(paths.BACKGROUNDS)
BIN = 5000
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def connect():
    return psycopg.connect(DSN)


def anchors(conn) -> pd.DataFrame:
    a = pd.DataFrame(conn.execute("select anchor_id, chrom, start from core.anchor").fetchall(),
                     columns=["anchor_id", "chrom", "start"])
    a["bin"] = a.start // BIN
    return a


def anchor_key(chrom: pd.Series, binv: pd.Series) -> pd.Series:
    return chrom.astype(str) + ":" + (binv * BIN).astype(int).astype(str) + "-" + ((binv + 1) * BIN).astype(int).astype(str)


def points_to_anchors(df: pd.DataFrame, anchor_ids: set, chrom="chrom", pos0="pos0") -> pd.DataFrame:
    """Keep rows whose 0-based position lies in a loop anchor; adds anchor_id."""
    k = anchor_key(df[chrom], df[pos0] // BIN)
    m = k.isin(anchor_ids)
    out = df[m].copy()
    out["anchor_id"] = k[m].to_numpy()
    return out


def intervals_to_anchors(df: pd.DataFrame, anchor_ids: set, chrom="chrom", start="start", end="end") -> pd.DataFrame:
    """Explode intervals over the 5-kb bins they overlap; keep loop anchors; adds anchor_id and overlap_bp."""
    b0 = (df[start] // BIN).to_numpy()
    b1 = ((df[end] - 1) // BIN).to_numpy()
    n = (b1 - b0 + 1).clip(min=1)
    idx = np.repeat(np.arange(len(df)), n)
    off = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
    bins = b0[idx] + off
    ex = df.iloc[idx].reset_index(drop=True)
    ex["_bin"] = bins
    ex["anchor_id"] = anchor_key(ex[chrom], ex["_bin"]).to_numpy()
    ex = ex[ex.anchor_id.isin(anchor_ids)].copy()
    ex["overlap_bp"] = (np.minimum(ex[end], (ex._bin + 1) * BIN) - np.maximum(ex[start], ex._bin * BIN)).astype(int)
    return ex.drop(columns="_bin")


def copy(conn, table: str, df: pd.DataFrame):
    df = df.copy()
    for c in [c for c in df.columns if not pd.api.types.is_numeric_dtype(df[c]) and not pd.api.types.is_bool_dtype(df[c])]:
        df[c] = df[c].map(lambda v: v if not isinstance(v, str) else v.replace("\\", "\\\\").replace("\r", " ").replace("\n", " ").replace("\t", " ").strip())
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", header=False, index=False, na_rep="\\N", quoting=csv.QUOTE_NONE)
    buf.seek(0)
    cols = ", ".join(f'"{c}"' for c in df.columns)
    with conn.cursor().copy(f"COPY {table} ({cols}) FROM STDIN") as cp:
        while chunk := buf.read(1 << 24):
            cp.write(chunk)
    print(f"  loaded {table}: {len(df):,}", flush=True)


def report(name: str, rep: dict):
    os.makedirs(VALIDATION, exist_ok=True)
    rep["generated"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(rep, open(f"{VALIDATION}/annot_{name}.json", "w"), indent=1, default=str)
    print(json.dumps(rep, indent=1, default=str)[:3000], flush=True)


def norm(s: str) -> str:
    return "".join(ch for ch in str(s).lower() if ch.isalnum())
