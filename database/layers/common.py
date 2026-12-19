"""Shared helpers for the LoopWise annotation layers.

Loop anchors are single bins of size BIN (the resolution of the pipeline run), so a point at 0-based position p lies in
anchor bin p // BIN and an interval [s, e) touches bins s // BIN … (e - 1) // BIN. Only bins that are loop anchors
(core.anchor) are kept.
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
import settings  # noqa: E402

import numpy as np
import pandas as pd
import psycopg

VALIDATION = str(paths.VALIDATION)
DSN = paths.DSN
BIN = settings.resolution()
CHROMS = settings.chromosomes()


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
    """Explode intervals over the bins they overlap; keep loop anchors; adds anchor_id and overlap_bp."""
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


def load_matches(conn, resource: str, prefix: str, names: pd.DataFrame) -> dict:
    """Match the maps to the samples of an external resource by the names in metadata/external_matches.tsv.

    names has the columns external_id and external_name. Writes annot.<prefix>_map (one row per map and external ID)
    and annot.<prefix>_background (its union over the maps of a biosample group); returns counts for the report.
    """
    wanted = settings.external_matches(resource)
    m = wanted.merge(names, on="external_name")
    id_column = {"sedb": "sedb_sample", "remap": "biotype"}[prefix]
    copy(conn, f"annot.{prefix}_map", m.rename(columns={"external_id": id_column, "external_name": "match_term"})[
        ["sample_id", id_column, "match_term", "match_level"]])
    level = ", min(match_level)" if prefix == "sedb" else ""
    conn.execute(f"""INSERT INTO annot.{prefix}_background
        SELECT {id_column}, background_id, min(match_term){level}
        FROM annot.{prefix}_map JOIN core.sample USING (sample_id) GROUP BY {id_column}, background_id""")
    per_group = dict(conn.execute(f"SELECT background_id, count(*) FROM annot.{prefix}_background GROUP BY 1 ORDER BY 1").fetchall())
    return {"maps_with_match": int(m.sample_id.nunique()), "biosample_groups_with_match": len(per_group),
            "matches_per_biosample_group": per_group, "match_levels": m.match_level.value_counts().to_dict(),
            "names_not_found": sorted(set(wanted.external_name) - set(names.external_name))}


def check_names(resource: str, rep: dict):
    """Stop the build when a name in external_matches.tsv does not exist in the resource."""
    if rep["names_not_found"]:
        raise SystemExit(f"{resource} has no entry for {rep['names_not_found']}; correct {paths.EXTERNAL_MATCHES}")
