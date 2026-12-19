#!/usr/bin/env python
"""Import patch geometry and local-group assignments into schema `core`
(used by the loop record and the browser's pixel-to-local-group navigation).

Sources (read-only): patch_manifest.tsv (one row per patch), cluster_assignments.tsv.gz (one row per patch and map,
including cosine_to_medoid, margin and silhouette). Nothing is recomputed.
"""
import io, json, time
import numpy as np
import pandas as pd
import psycopg
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

RUN = str(paths.RUN)
VALIDATION = str(paths.VALIDATION)
DSN = paths.DSN

SQL = """
-- Fresh staging group import only; never replace existing tables.
CREATE TABLE core.patch (
  patch_index integer PRIMARY KEY, chrom_patch_index integer NOT NULL, patch_id text UNIQUE NOT NULL,
  chrom text NOT NULL, offset_bins smallint NOT NULL,
  context_row_start_bin integer NOT NULL, context_row_end_bin integer NOT NULL,
  context_col_start_bin integer NOT NULL, context_col_end_bin integer NOT NULL,
  core_row_start_bin integer NOT NULL, core_row_end_bin integer NOT NULL,
  core_col_start_bin integer NOT NULL, core_col_end_bin integer NOT NULL,
  n_owned_upper_band_pixels integer NOT NULL
);
CREATE TABLE core.patch_member (
  patch_index integer NOT NULL, sample_idx smallint NOT NULL, available boolean NOT NULL,
  assignment_status text NOT NULL, cluster_label smallint, cluster_id text NOT NULL,
  cosine_to_medoid real, nearest_other_medoid_cosine real, margin real, silhouette real,
  PRIMARY KEY (patch_index, sample_idx)
);
"""


def copy(cur, table, df):
    buf = io.StringIO()
    df.to_csv(buf, sep="\t", header=False, index=False, na_rep="\\N")
    buf.seek(0)
    cols = ", ".join(f'"{c}"' for c in df.columns)
    with cur.copy(f"COPY core.{table} ({cols}) FROM STDIN") as cp:
        while chunk := buf.read(1 << 24):
            cp.write(chunk)
    print(f"loaded {table}: {len(df):,}", flush=True)


def main():
    t0 = time.time()
    conn = psycopg.connect(DSN)
    cur = conn.cursor()
    if cur.execute("select to_regclass('core.patch_member')").fetchone()[0] is not None:
        raise RuntimeError("Refusing to replace existing groups; use the cloned-database migration")
    cur.execute(SQL)
    pm = pd.read_csv(f"{RUN}/patch_manifest.tsv", sep="\t")
    n_patches = json.loads((paths.RUN / "patch_geometry_qc.json").read_text())["n_patches"]
    assert len(pm) == n_patches and pm.patch_id.is_unique
    cols = ["patch_index", "chrom_patch_index", "patch_id", "chrom", "offset_bins", "context_row_start_bin",
            "context_row_end_bin", "context_col_start_bin", "context_col_end_bin", "core_row_start_bin",
            "core_row_end_bin", "core_col_start_bin", "core_col_end_bin", "n_owned_upper_band_pixels"]
    copy(cur, "patch", pm[cols])
    sidx = dict(cur.execute("select sample_id, sample_idx from core.sample").fetchall())
    ca = pd.read_csv(f"{RUN}/cluster_assignments.tsv.gz", sep="\t")
    assert len(ca) == n_patches * len(sidx), len(ca)
    ca["sample_idx"] = ca.sample_id.map(sidx)
    assert ca.sample_idx.notna().all()
    ca["sample_idx"] = ca.sample_idx.astype(np.int16)
    ca["available"] = ca.available.astype(str).str.lower().eq("true")
    copy(cur, "patch_member", ca[["patch_index", "sample_idx", "available", "assignment_status", "cluster_label",
                                  "cluster_id", "cosine_to_medoid", "nearest_other_medoid_cosine", "margin",
                                  "silhouette"]])
    conn.commit()
    conn.autocommit = True
    for s in ["CREATE INDEX ON core.patch (chrom, core_row_start_bin, core_col_start_bin)",
              "CREATE INDEX ON core.patch_member (cluster_id)", "ANALYZE core.patch", "ANALYZE core.patch_member"]:
        cur.execute(s)
    cur.execute("""CREATE VIEW core.loop_group_member AS
        SELECT l.loop_idx,m.sample_idx,m.cosine_to_medoid,m.margin,
            EXISTS(SELECT 1 FROM core.loop_support s WHERE s.loop_idx=l.loop_idx AND s.sample_idx=m.sample_idx) is_supporting
        FROM core.loop l JOIN core.patch_member m ON m.cluster_id=l.cluster_id""")
    # contract: every primary loop's cluster exists with exactly n_group_members rows
    bad = cur.execute("""select count(*) from core.loop l join (select cluster_id, count(*) n from core.patch_member
                         group by cluster_id) m using (cluster_id) where m.n <> l.n_group_members""").fetchone()[0]
    missing = cur.execute("""select count(*) from core.loop l where not exists
                             (select 1 from core.patch_member m where m.cluster_id = l.cluster_id)""").fetchone()[0]
    # contract: every loop member row is a member of that cluster
    notmember = cur.execute("""select count(*) from core.loop_support s join core.loop l using (loop_idx)
                               left join core.patch_member m on m.cluster_id = l.cluster_id and m.sample_idx = s.sample_idx
                               where m.sample_idx is null""").fetchone()[0]
    rep = dict(patches=len(pm), members=len(ca), loop_clusters_size_mismatch=bad, loop_clusters_missing=missing,
               loop_members_not_in_cluster=notmember, seconds=round(time.time() - t0))
    rep["pass"] = bad == 0 and missing == 0 and notmember == 0
    json.dump(rep, open(f"{VALIDATION}/import_groups.json", "w"), indent=1)
    print(rep, flush=True)
    sys.exit(0 if rep["pass"] else 1)


if __name__ == "__main__":
    main()
