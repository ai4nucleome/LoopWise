#!/usr/bin/env python
"""Annotation layer: transcription-factor binding at loop anchors (ReMap, non-redundant peaks per TF and biotype, hg38).

The nr file has one peak per row with name "TF:biotype1,biotype2,…". It is streamed in chunks; only peaks touching a
loop anchor are kept.
Tables (schema annot):
  anchor_tf(anchor_id, tf, n_biotypes, biotypes)       — reference TF binding (any biotype)
  remap_map(sample_id, biotype, match_term, match_level) — biotypes matched to each Hi-C map by the names in
                                                         metadata/external_matches.tsv
  remap_background(biotype, background_id, match_term) — union of these matches per biosample group
"""
import pandas as pd

from common import CHROMS, anchors, check_names, connect, copy, intervals_to_anchors, load_matches, report
import settings  # noqa: E402  (database/ is on sys.path via common)

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.anchor_tf, annot.remap_map, annot.remap_background;
CREATE TABLE annot.anchor_tf (anchor_id text, tf text, n_biotypes integer, biotypes text);
CREATE TABLE annot.remap_map (sample_id text REFERENCES core.sample(sample_id), biotype text, match_term text, match_level text,
  PRIMARY KEY (sample_id, biotype));
CREATE TABLE annot.remap_background (biotype text, background_id text, match_term text);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    ids = set(anchors(conn).anchor_id)
    agg = {}
    n_rows = n_kept = 0
    for ch in pd.read_csv(settings.source_path("remap"), sep="\t", header=None, usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "name"], chunksize=4_000_000):
        n_rows += len(ch)
        ch = ch[ch.chrom.isin(CHROMS)]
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
    bts = sorted({b for v in agg.values() for b in v if b})
    matches = load_matches(conn, settings.REMAP, "remap", pd.DataFrame({"external_id": bts, "external_name": bts}))
    conn.execute("ANALYZE annot.anchor_tf")
    conn.commit()
    q = lambda s: conn.execute(s).fetchone()[0]
    rep = {"nr_peaks_read": n_rows, "peak_anchor_overlaps": n_kept, "anchor_tf_pairs": len(df), "anchors_with_tf": int(df.anchor_id.nunique()),
           "fraction_anchors_with_any_tf": round(df.anchor_id.nunique() / len(ids), 4), "tfs": int(df.tf.nunique()), "biotypes": len(bts),
           "anchors_with_CTCF": q("select count(distinct anchor_id) from annot.anchor_tf where tf='CTCF'"),
           "anchors_with_RAD21": q("select count(distinct anchor_id) from annot.anchor_tf where tf='RAD21'"),
           "loops_with_CTCF_both_anchors": q("""select count(*) from core.loop l where exists (select 1 from annot.anchor_tf t where t.anchor_id=l.anchor1_id and t.tf='CTCF')
                                                and exists (select 1 from annot.anchor_tf t where t.anchor_id=l.anchor2_id and t.tf='CTCF')"""),
           **matches}
    rep["pass"] = rep["anchor_tf_pairs"] > 0
    report("remap", rep)
    check_names(settings.REMAP, rep)


if __name__ == "__main__":
    main()
