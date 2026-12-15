#!/usr/bin/env python
"""Annotation layer: transcription-factor binding at loop anchors (ReMap 2022, non-redundant peaks per TF and biotype, hg38).

The nr file has one peak per row with name "TF:biotype1,biotype2,…". It is streamed in chunks; only peaks touching a
loop anchor are kept.
Tables (schema annot):
  anchor_tf(anchor_id, tf, n_biotypes, biotypes)       — reference TF binding (any biotype)
  remap_background(biotype, background_id, match_term) — biotypes matched by name to our 44 backgrounds
"""
import pandas as pd

from common import AUTOSOMES, BACKGROUNDS, RAW, anchors, connect, copy, intervals_to_anchors, norm, report

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.anchor_tf, annot.remap_background;
CREATE TABLE annot.anchor_tf (anchor_id text, tf text, n_biotypes integer, biotypes text);
CREATE TABLE annot.remap_background (biotype text, background_id text, match_term text);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    ids = set(anchors(conn).anchor_id)
    agg = {}
    n_rows = n_kept = 0
    for ch in pd.read_csv(f"{RAW}/remap/remap2022_nr_macs2_hg38_v1_0.bed.gz", sep="\t", header=None, usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "name"], chunksize=4_000_000):
        n_rows += len(ch)
        ch = ch[ch.chrom.isin(AUTOSOMES)]
        x = intervals_to_anchors(ch, ids)
        n_kept += len(x)
        tf = x.name.str.split(":", n=1)
        x = x.assign(tf=tf.str[0], bt=tf.str[1].fillna(""))
        for (a, t), bts in x.groupby(["anchor_id", "tf"]).bt:
            s = agg.setdefault((a, t), set())
            for b in bts:
                s.update(b.split(","))
        print(f"  {n_rows:,} rows read, {len(agg):,} anchor–TF pairs", flush=True)
    rows = [(a, t, len(b), ",".join(sorted(b))) for (a, t), b in agg.items()]
    df = pd.DataFrame(rows, columns=["anchor_id", "tf", "n_biotypes", "biotypes"])
    copy(conn, "annot.anchor_tf", df)
    conn.execute("CREATE INDEX ON annot.anchor_tf (anchor_id)")
    conn.execute("CREATE INDEX ON annot.anchor_tf (tf)")
    # biotype → background matching
    bts = sorted({b for v in agg.values() for b in v if b})
    bg = pd.read_csv(BACKGROUNDS, sep="\t")
    m = []
    for _, r in bg.iterrows():
        for t in [t for t in str(r.match_terms).split(";") if t and t != "nan"]:
            nt = norm(t)
            if len(nt) < 3:
                continue
            for b in bts:
                if norm(b) == nt or norm(b) == nt + "cells":
                    m.append((b, r.background_id, t))
    mb = pd.DataFrame(m, columns=["biotype", "background_id", "match_term"]).drop_duplicates(["biotype", "background_id"])
    copy(conn, "annot.remap_background", mb)
    conn.execute("ANALYZE annot.anchor_tf")
    conn.commit()
    q = lambda s: conn.execute(s).fetchone()[0]
    rep = {"nr_peaks_read": n_rows, "peak_anchor_overlaps": n_kept, "anchor_tf_pairs": len(df), "anchors_with_tf": int(df.anchor_id.nunique()),
           "fraction_anchors_with_any_tf": round(df.anchor_id.nunique() / len(ids), 4), "tfs": int(df.tf.nunique()), "biotypes": len(bts),
           "anchors_with_CTCF": q("select count(distinct anchor_id) from annot.anchor_tf where tf='CTCF'"),
           "anchors_with_RAD21": q("select count(distinct anchor_id) from annot.anchor_tf where tf='RAD21'"),
           "loops_with_CTCF_both_anchors": q("""select count(*) from core.loop l where exists (select 1 from annot.anchor_tf t where t.anchor_id=l.anchor1_id and t.tf='CTCF')
                                                and exists (select 1 from annot.anchor_tf t where t.anchor_id=l.anchor2_id and t.tf='CTCF')"""),
           "biotypes_matched_to_backgrounds": len(mb), "backgrounds_with_matched_biotypes": int(mb.background_id.nunique()),
           "matched": mb.groupby("background_id").biotype.apply(list).to_dict()}
    rep["pass"] = rep["anchor_tf_pairs"] > 0
    report("remap", rep)


if __name__ == "__main__":
    main()
