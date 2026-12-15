#!/usr/bin/env python
"""Annotation layer: GWAS Catalog variants at loop anchors and variant → candidate target gene links.

Source: NHGRI-EBI GWAS Catalog, associations with ontology annotation (full release file in raw_annotations/gwas).
Positions: CHR_ID / CHR_POS are GRCh38, 1-based → pos0 = CHR_POS - 1. Autosomes only; multi-SNP haplotype rows
(CHR_ID containing ';' or 'x') are skipped and counted.

Tables (schema annot):
  gwas_assoc(rsid, chrom, pos0, trait, efo_id, reported_trait, pvalue, pvalue_mlog, or_beta, risk_allele, mapped_gene,
             pubmed, study_accession)                       — all usable autosomal associations
  gwas_variant(rsid, chrom, pos0, anchor_id, n_assoc, n_traits) — variants located in a loop anchor
  trait(efo_id, trait, n_assoc, n_variants, n_anchor_variants)
  variant_gene(rsid, gene_id, group_loop_id, variant_anchor_side) — variant in anchor X of a loop, gene promoter in the
             opposite anchor of the same loop (candidate link, not proof of regulation)
"""
import re
import zipfile

import pandas as pd

from common import AUTOSOMES, RAW, anchors, connect, copy, points_to_anchors, report

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.gwas_assoc, annot.gwas_variant, annot.trait, annot.variant_gene;
CREATE TABLE annot.gwas_assoc (rsid text, chrom text, pos0 integer, trait text, efo_id text, reported_trait text,
  pvalue double precision, pvalue_mlog real, or_beta text, risk_allele text, mapped_gene text, pubmed text, study_accession text);
CREATE TABLE annot.gwas_variant (rsid text PRIMARY KEY, chrom text, pos0 integer, anchor_id text, n_assoc integer, n_traits integer);
CREATE TABLE annot.trait (efo_id text PRIMARY KEY, trait text, n_assoc integer, n_variants integer, n_anchor_variants integer);
CREATE TABLE annot.variant_gene (rsid text, gene_id text, group_loop_id text, variant_anchor_side smallint);
"""


def split_traits(g, rep):
    """One row per mapped trait. Trait names can contain commas, so the IDs in MAPPED_TRAIT_URI define the traits."""
    g = g.copy()
    g["text"] = g.MAPPED_TRAIT.fillna("").str.strip()
    g["ids"] = g.MAPPED_TRAIT_URI.fillna("").map(
        lambda s: [u.strip().rstrip("/").rsplit("/", 1)[-1] for u in re.split(r",\s*", s) if u.strip()] or [None])
    names = g.text.str.split(r",\s+")
    single = g.ids.str.len() == 1
    aligned = ~single & (g.ids.str.len() == names.str.len())
    # name of an ID, taken from the associations that are mapped to this ID only
    label = g[single].assign(efo_id=g.ids.str[0]).groupby("efo_id").text.agg(lambda s: s.value_counts().index[0]).to_dict()

    def resolve(text, ids):
        rest, out = text, {}
        for i in sorted((i for i in ids if i in label), key=lambda i: -len(label[i])):
            out[i] = label[i]
            rest = rest.replace(label[i], "", 1)
        missing = [i for i in ids if i not in out]
        for i in missing:   # one unknown name is what is left of the text; otherwise keep the full text
            out[i] = re.sub(r"^[\s,]+|[\s,]+$", "", rest) if len(missing) == 1 else text
        return [out[i] for i in ids]

    g["trait"] = [[t] if s else n if a else resolve(t, i) for t, i, n, s, a in zip(g.text, g.ids, names, single, aligned)]
    rep["rows_names_resolved_by_id"] = int((~single & ~aligned).sum())
    g = g.explode(["ids", "trait"]).rename(columns={"ids": "efo_id"})
    rep["rows_without_trait_id"] = int(g.efo_id.isna().sum())
    return g


def main():
    zf = zipfile.ZipFile(f"{RAW}/gwas/gwas-catalog-associations_ontology-annotated-full.zip")
    name = zf.namelist()[0]
    cols = ["CHR_ID", "CHR_POS", "SNPS", "DISEASE/TRAIT", "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "P-VALUE", "PVALUE_MLOG",
            "OR or BETA", "STRONGEST SNP-RISK ALLELE", "MAPPED_GENE", "PUBMEDID", "STUDY ACCESSION"]
    g = pd.read_csv(zf.open(name), sep="\t", usecols=cols, dtype=str, low_memory=False)
    rep = {"source_file": name, "rows_total": len(g)}
    single = g.CHR_ID.notna() & g.CHR_POS.notna() & ~g.CHR_ID.str.contains(r"[;x]", na=True) & ~g.CHR_POS.str.contains(r"[;x]", na=True)
    rep["rows_multi_or_missing_position"] = int((~single).sum())
    g = g[single].copy()
    g["chrom"] = "chr" + g.CHR_ID.str.strip()
    g = g[g.chrom.isin(AUTOSOMES)]
    g["pos0"] = pd.to_numeric(g.CHR_POS, errors="coerce") - 1
    g = g[g.pos0.notna() & g.SNPS.str.match(r"^rs\d+$", na=False)]
    g["pos0"] = g.pos0.astype(int)
    rep["rows_autosomal_single_rsid"] = len(g)
    g = split_traits(g, rep)
    a = pd.DataFrame({"rsid": g.SNPS, "chrom": g.chrom, "pos0": g.pos0, "trait": g.trait.str.strip(), "efo_id": g.efo_id,
                      "reported_trait": g["DISEASE/TRAIT"], "pvalue": pd.to_numeric(g["P-VALUE"], errors="coerce"),
                      "pvalue_mlog": pd.to_numeric(g.PVALUE_MLOG, errors="coerce"), "or_beta": g["OR or BETA"],
                      "risk_allele": g["STRONGEST SNP-RISK ALLELE"], "mapped_gene": g.MAPPED_GENE, "pubmed": g.PUBMEDID,
                      "study_accession": g["STUDY ACCESSION"]}).drop_duplicates()
    # a variant should have one position; keep the most frequent if the catalog disagrees
    pos = a.groupby(["rsid", "chrom", "pos0"]).size().reset_index(name="n").sort_values("n", ascending=False).drop_duplicates("rsid")
    rep["variants_with_conflicting_positions"] = int(a[["rsid", "pos0"]].drop_duplicates().rsid.duplicated().sum())
    a = a.merge(pos[["rsid", "chrom", "pos0"]], on=["rsid", "chrom", "pos0"])
    rep["associations_loaded"] = len(a)
    rep["variants"] = int(a.rsid.nunique())
    rep["traits_efo"] = int(a.efo_id.nunique())

    conn = connect()
    conn.execute(SQL)
    an = anchors(conn)
    ids = set(an.anchor_id)
    v = pos[["rsid", "chrom", "pos0"]].copy()
    va = points_to_anchors(v, ids)
    agg = a.groupby("rsid").agg(n_assoc=("trait", "size"), n_traits=("efo_id", "nunique")).reset_index()
    va = va.merge(agg, on="rsid")
    rep["variants_in_loop_anchors"] = len(va)
    rep["fraction_variants_in_anchors"] = round(len(va) / max(1, len(v)), 4)
    copy(conn, "annot.gwas_assoc", a)
    copy(conn, "annot.gwas_variant", va[["rsid", "chrom", "pos0", "anchor_id", "n_assoc", "n_traits"]])
    tr = a.dropna(subset=["efo_id"]).groupby("efo_id").agg(trait=("trait", lambda s: s.value_counts().index[0]), n_assoc=("rsid", "size"),
                                                         n_variants=("rsid", "nunique")).reset_index()
    inanc = a[a.rsid.isin(set(va.rsid))].dropna(subset=["efo_id"]).groupby("efo_id").rsid.nunique().rename("n_anchor_variants")
    tr = tr.merge(inanc, on="efo_id", how="left").fillna({"n_anchor_variants": 0})
    tr["n_anchor_variants"] = tr.n_anchor_variants.astype(int)
    copy(conn, "annot.trait", tr)
    # variant -> loop -> opposite-anchor promoter genes
    conn.execute("""INSERT INTO annot.variant_gene
      select v.rsid, gl.gene_id, l.group_loop_id, 1 from annot.gwas_variant v join core.loop l on l.anchor1_id = v.anchor_id
        join core.loop_gene_link gl on gl.loop_idx = l.loop_idx and gl.relation = 'promoter' and gl.gene_anchor_side = 2
      union all
      select v.rsid, gl.gene_id, l.group_loop_id, 2 from annot.gwas_variant v join core.loop l on l.anchor2_id = v.anchor_id
        join core.loop_gene_link gl on gl.loop_idx = l.loop_idx and gl.relation = 'promoter' and gl.gene_anchor_side = 1""")
    for s in ["CREATE INDEX ON annot.gwas_assoc (rsid)", "CREATE INDEX ON annot.gwas_assoc (efo_id)", "CREATE INDEX ON annot.gwas_variant (anchor_id)",
              "CREATE INDEX ON annot.variant_gene (rsid)", "CREATE INDEX ON annot.variant_gene (gene_id)",
              "CREATE INDEX ON annot.trait (lower(trait))", "ANALYZE annot.gwas_assoc", "ANALYZE annot.gwas_variant", "ANALYZE annot.variant_gene"]:
        conn.execute(s)
    conn.commit()
    q = lambda s: conn.execute(s).fetchone()[0]
    rep["variant_gene_links"] = q("select count(*) from annot.variant_gene")
    rep["variant_gene_distinct_pairs"] = q("select count(*) from (select distinct rsid, gene_id from annot.variant_gene) x")
    rep["variants_with_target_gene"] = q("select count(distinct rsid) from annot.variant_gene")
    rep["genes_with_gwas_variant_link"] = q("select count(distinct gene_id) from annot.variant_gene")
    # independent spot check: recompute links for 200 random variants with a different query path
    sample = [r[0] for r in conn.execute("select rsid from annot.gwas_variant order by md5(rsid) limit 200").fetchall()]
    mism = 0
    for rs in sample:
        chrom, pos0 = conn.execute("select chrom, pos0 from annot.gwas_variant where rsid=%s", (rs,)).fetchone()
        b = pos0 // 5000 * 5000
        exp = set(conn.execute("""select l.group_loop_id, gl.gene_id from core.loop l join core.loop_gene_link gl using (loop_idx)
            where l.chrom = %s and gl.relation = 'promoter' and ((l.start1 = %s and gl.gene_anchor_side = 2) or (l.start2 = %s and gl.gene_anchor_side = 1))""",
            (chrom, b, b)).fetchall())
        got = set(conn.execute("select group_loop_id, gene_id from annot.variant_gene where rsid=%s", (rs,)).fetchall())
        mism += exp != got
    rep["spot_check_variants"] = len(sample)
    rep["spot_check_mismatches"] = mism
    rep["example_rs6983267"] = conn.execute("""select v.rsid, v.anchor_id, count(distinct g.gene_id) from annot.gwas_variant v
        left join annot.variant_gene g using (rsid) where v.rsid = 'rs6983267' group by 1, 2""").fetchall()
    rep["pass"] = mism == 0 and rep["variants_in_loop_anchors"] > 0
    report("gwas", rep)


if __name__ == "__main__":
    main()
