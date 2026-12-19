#!/usr/bin/env python3
"""Readable loop and local-group names (format G01834_L03).

Adds the table core.loop_name and writes <derived>/loop_names.tsv.gz. Nothing in core.loop or any other table
is changed; group_loop_id stays the internal key and provenance ID.

Order (deterministic, genomic):
  * Local groups that own >= 1 primary loop are numbered G00001.. in order of
    (chromosome, min start1, min start2 of their loops, cluster_id). Chromosomes are in the order of the run.
  * Loops inside a group are numbered L01.. in order of (start1, start2, group_loop_id).
  * loop_name = f"{group_name}_L{k:02d}".

Usage:  python database/db/add_loop_names.py [--dsn ...]
"""
import argparse
import os

import pandas as pd
import psycopg
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

OUT = str(paths.DERIVED / "loop_names.tsv.gz")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dsn", default=paths.DSN)
    a = ap.parse_args()
    with psycopg.connect(a.dsn) as conn:
        L = pd.DataFrame(conn.execute("select loop_idx, group_loop_id, cluster_id, chrom, start1, start2 from core.loop").fetchall(),
                         columns=["loop_idx", "group_loop_id", "cluster_id", "chrom", "start1", "start2"])
        expected = conn.execute("select count(*) from core.loop").fetchone()[0]
        assert len(L) == expected and L.group_loop_id.is_unique
        L["cn"] = L.chrom.map({c: i for i, c in enumerate(settings.chromosomes())})
        assert L.cn.notna().all()
        g = L.groupby("cluster_id").agg(cn=("cn", "first"), s1=("start1", "min"), s2=("start2", "min")).reset_index()
        assert (L.groupby("cluster_id").cn.nunique() == 1).all()
        g = g.sort_values(["cn", "s1", "s2", "cluster_id"]).reset_index(drop=True)
        width = max(5, len(str(len(g))))
        g["group_name"] = [f"G{i + 1:0{width}d}" for i in range(len(g))]
        L = L.merge(g[["cluster_id", "group_name"]], on="cluster_id", validate="many_to_one")
        L = L.sort_values(["group_name", "start1", "start2", "group_loop_id"])
        L["k"] = L.groupby("group_name").cumcount() + 1
        L["loop_name"] = L.group_name + "_L" + L.k.map(lambda k: f"{k:02d}")
        assert L.loop_name.is_unique
        out = L[["loop_idx", "group_loop_id", "loop_name", "group_name", "cluster_id"]].sort_values("loop_idx")

        conn.execute("drop table if exists core.loop_name")
        conn.execute("""create table core.loop_name (
            loop_idx integer primary key, group_loop_id text not null unique, loop_name text not null unique,
            group_name text not null, cluster_id text not null)""")
        with conn.cursor().copy("copy core.loop_name (loop_idx, group_loop_id, loop_name, group_name, cluster_id) from stdin") as cp:
            for r in out.itertuples(index=False):
                cp.write_row(tuple(r))
        conn.execute("create index on core.loop_name (group_name)")
        conn.execute("create index on core.loop_name (cluster_id)")
        conn.execute("comment on table core.loop_name is 'Readable names (G#####_L##); group_loop_id remains the internal key'")
        n = conn.execute("select count(*), count(distinct group_name) from core.loop_name").fetchone()
        assert n[0] == expected, n
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    out.to_csv(OUT, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"named {n[0]:,} loops in {n[1]:,} local groups; wrote {OUT}")


if __name__ == "__main__":
    main()
