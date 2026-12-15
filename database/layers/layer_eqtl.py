#!/usr/bin/env python
"""Annotation layer: fine-mapped eQTLs (eQTL Catalogue r7, GTEx v8 SuSiE credible sets, 49 tissues).

Variant IDs are chr_pos_ref_alt with 1-based GRCh38 positions → pos0 = pos - 1.
Tables (schema annot):
  eqtl(variant_id, rsid, chrom, pos0, anchor_id, gene_id, tissue, cs_id, cs_size, pip, pvalue, beta)
      — credible-set variants located in a loop anchor (all eGenes)
  loop_eqtl(group_loop_id, gene_id, symbol, variant_id, rsid, tissue, pip, variant_anchor_side)
      — loop-supported eQTL: variant in one anchor, its eGene's promoter (TSS ± 2 kb) on the opposite anchor of the same loop
"""
import glob
import os
import re

import pandas as pd

from common import AUTOSOMES, RAW, anchors, connect, copy, points_to_anchors, report

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.eqtl, annot.loop_eqtl;
CREATE TABLE annot.eqtl (variant_id text, rsid text, chrom text, pos0 integer, anchor_id text, gene_id text, tissue text,
  cs_id text, cs_size integer, pip real, pvalue double precision, beta real);
CREATE TABLE annot.loop_eqtl (group_loop_id text, gene_id text, symbol text, variant_id text, rsid text, tissue text, pip real,
  variant_anchor_side smallint);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    ids = set(anchors(conn).anchor_id)
    files = sorted(f for f in glob.glob(f"{RAW}/eqtl/gtex_credible_sets/*.credible_sets.tsv.gz"))
    rep = {"files": len(files), "rows_total": 0, "rows_autosomal": 0}
    keep = []
    for f in files:
        tissue = re.sub(r"^QTD\d+_", "", os.path.basename(f).replace(".credible_sets.tsv.gz", ""))
        d = pd.read_csv(f, sep="\t", usecols=["molecular_trait_id", "cs_id", "variant", "rsid", "cs_size", "pip", "pvalue", "beta"])
        rep["rows_total"] += len(d)
        parts = d.variant.str.split("_", expand=True)
        d["chrom"] = parts[0]
        d["pos0"] = parts[1].astype(int) - 1
        d = d[d.chrom.isin(AUTOSOMES)]
        rep["rows_autosomal"] += len(d)
        d = points_to_anchors(d, ids)
        d["tissue"] = tissue
        keep.append(d)
        print(f"  {tissue}: {len(d):,} in anchors", flush=True)
    e = pd.concat(keep, ignore_index=True)
    e = e.rename(columns={"variant": "variant_id", "molecular_trait_id": "gene_id"})
    e["gene_id"] = e.gene_id.str.split(".").str[0]
    rep["rows_in_loop_anchors"] = len(e)
    rep["fraction_rows_in_anchors"] = round(len(e) / max(1, rep["rows_autosomal"]), 4)
    copy(conn, "annot.eqtl", e[["variant_id", "rsid", "chrom", "pos0", "anchor_id", "gene_id", "tissue", "cs_id", "cs_size", "pip", "pvalue", "beta"]])
    conn.execute("CREATE INDEX ON annot.eqtl (anchor_id)")
    conn.execute("CREATE INDEX ON annot.eqtl (gene_id)")
    conn.execute("ANALYZE annot.eqtl")
    conn.execute("""INSERT INTO annot.loop_eqtl
      select l.group_loop_id, gl.gene_id, g.symbol, e.variant_id, e.rsid, e.tissue, e.pip, 1
      from annot.eqtl e join core.loop l on l.anchor1_id = e.anchor_id
      join core.loop_gene_link gl on gl.loop_idx = l.loop_idx and gl.relation = 'promoter' and gl.gene_anchor_side = 2
      join core.gene g on g.gene_id = gl.gene_id where split_part(gl.gene_id, '.', 1) = e.gene_id
      union all
      select l.group_loop_id, gl.gene_id, g.symbol, e.variant_id, e.rsid, e.tissue, e.pip, 2
      from annot.eqtl e join core.loop l on l.anchor2_id = e.anchor_id
      join core.loop_gene_link gl on gl.loop_idx = l.loop_idx and gl.relation = 'promoter' and gl.gene_anchor_side = 1
      join core.gene g on g.gene_id = gl.gene_id where split_part(gl.gene_id, '.', 1) = e.gene_id""")
    for s in ["CREATE INDEX ON annot.loop_eqtl (group_loop_id)", "CREATE INDEX ON annot.loop_eqtl (gene_id)", "CREATE INDEX ON annot.loop_eqtl (rsid)", "ANALYZE annot.loop_eqtl"]:
        conn.execute(s)
    conn.commit()
    q = lambda s: conn.execute(s).fetchone()[0]
    rep["loop_eqtl_rows"] = q("select count(*) from annot.loop_eqtl")
    rep["loop_eqtl_variant_gene_pairs"] = q("select count(*) from (select distinct variant_id, gene_id from annot.loop_eqtl) x")
    rep["loop_eqtl_pairs_pip_ge_0_5"] = q("select count(*) from (select distinct variant_id, gene_id from annot.loop_eqtl where pip >= 0.5) x")
    rep["loops_with_loop_eqtl"] = q("select count(distinct group_loop_id) from annot.loop_eqtl")
    rep["genes_with_loop_eqtl"] = q("select count(distinct gene_id) from annot.loop_eqtl")
    rep["tissues"] = q("select count(distinct tissue) from annot.loop_eqtl")
    # spot check: 200 random loop_eqtl rows re-derived from raw coordinates
    rows = conn.execute("""select group_loop_id, gene_id, variant_id, variant_anchor_side from annot.loop_eqtl order by md5(variant_id || gene_id || tissue) limit 200""").fetchall()
    bad = 0
    for lid, gid, vid, side in rows:
        chrom, pos1 = vid.split("_")[0], int(vid.split("_")[1])
        l = conn.execute("select chrom, start1, end1, start2, end2 from core.loop where group_loop_id=%s", (lid,)).fetchone()
        g = conn.execute("select promoter_start, promoter_end from core.gene where gene_id=%s", (gid,)).fetchone()
        va = (l[1], l[2]) if side == 1 else (l[3], l[4])
        ga = (l[3], l[4]) if side == 1 else (l[1], l[2])
        ok = chrom == l[0] and va[0] <= pos1 - 1 < va[1] and g[0] < ga[1] and g[1] > ga[0]
        bad += not ok
    rep["spot_check_rows"] = len(rows)
    rep["spot_check_failures"] = bad
    rep["example_MYC"] = conn.execute("select count(*), count(distinct tissue) from annot.loop_eqtl where symbol='MYC'").fetchone()
    rep["pass"] = bad == 0 and rep["loop_eqtl_rows"] > 0
    report("eqtl", rep)


if __name__ == "__main__":
    main()
