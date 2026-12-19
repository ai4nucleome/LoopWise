#!/usr/bin/env python
"""Import the pipeline run and its annotations into PostgreSQL schema `core`.

Read-only on all sources. Every count is checked against the release contract; any mismatch aborts.
Writes <validation>/import_core.json. Expected counts come from make_db_contract.py
(<validation>/import_expect.json, or the file named by LOOPWISE_EXPECT_JSON).
"""
import io, json, os, sys, time
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

RUN = str(paths.RUN)
DSN = paths.DSN
RELEASE = settings.RELEASE
ANNOT = str(paths.ANNOT)
DERIVED = str(paths.DERIVED)
VALIDATION = str(paths.VALIDATION)
SAMPLES = os.environ.get("LOOPWISE_SAMPLES_JSON", str(paths.CATALOG / "samples.json"))
RELEASE_KEYS = ("maps", "backgrounds", "loops", "coord_pairs", "support", "Independent", "Rescued",
                "group_membership", "pixel_rows_primary", "genes")
EXPECT = json.load(open(os.environ.get("LOOPWISE_EXPECT_JSON", f"{VALIDATION}/import_expect.json")))
report = {"release": RELEASE, "checks": {}}


def check(name, got, want):
    ok = got == want
    report["checks"][name] = {"got": got, "expected": want, "ok": ok}
    print(f"  {'OK ' if ok else 'BAD'} {name}: {got} (expected {want})", flush=True)
    if not ok:
        json.dump(report, open(f"{VALIDATION}/import_core.json", "w"), indent=1, default=str)
        sys.exit(f"contract failed: {name}")


def copy(cur, table, df, cols):
    buf = io.StringIO()
    df[cols].to_csv(buf, sep="\t", header=False, index=False, na_rep="\\N")
    buf.seek(0)
    quoted = ", ".join(f'"{c}"' for c in cols)
    with cur.copy(f"COPY core.{table} ({quoted}) FROM STDIN") as cp:
        while chunk := buf.read(1 << 24):
            cp.write(chunk)
    print(f"  loaded {table}: {len(df):,} rows", flush=True)


def main():
    t0 = time.time()
    os.makedirs(VALIDATION, exist_ok=True)
    conn = psycopg.connect(DSN, autocommit=False)
    cur = conn.cursor()
    if cur.execute("select to_regnamespace('core')").fetchone()[0] is not None:
        raise RuntimeError("The database already has schema core; use an empty database")
    cur.execute(open(paths.SCHEMA_SQL).read())

    # ---- samples & backgrounds
    man = pd.read_csv(f"{RUN}/sample_manifest.tsv", sep="\t")
    man["sample_idx"] = np.arange(len(man), dtype=np.int16)
    sj = pd.DataFrame(json.load(open(SAMPLES)))
    s = man[["sample_idx", "sample_id", "uri"]].merge(sj, on=["sample_idx", "sample_id"], how="left", validate="1:1")
    check("maps", len(s), EXPECT["maps"])
    check("samples_with_metadata", int(s["background_id"].notna().sum()), EXPECT["maps"])
    bg = settings.biosample_groups().rename(columns={"biosample_group_id": "background_id", "biosample_group": "display_label",
                                                     "sample_names": "parental", "origin": "tissue_of_origin"})
    check("backgrounds", len(bg), EXPECT["backgrounds"])
    check("backgrounds_in_samples", int(s["background_id"].nunique()), EXPECT["backgrounds"])
    copy(cur, "background", bg, ["background_id", "display_label", "category", "parental", "tissue_of_origin", "n_maps"])
    s["n_supporting"] = s.n_independent + s.n_rescued
    copy(cur, "sample", s, ["sample_idx", "sample_id", "source", "background_id", "cell_raw", "condition", "treatment",
                            "perturbation", "timepoint", "differentiation", "genetic_modification", "study", "accessions",
                            "protocol", "enzyme", "coverage", "balance_qc", "balance_evidence", "provenance",
                            "valid_fraction", "available_fraction", "significant_pixels", "tested_pixels",
                            "calling_rate", "n_independent", "n_rescued", "n_supporting", "uri",
                            "original_sample_name", "sample_name", "sample_state", "origin", "condition_class",
                            "condition_detail", "condition_label", "source_conflict", "metadata_note",
                            "source_accessions", "evidence"])
    sidx = dict(zip(s.sample_id, s.sample_idx))

    # ---- loops
    lp = pd.read_csv(f"{RUN}/loops/group_loops_unionloops_pass.bedpe", sep="\t")
    lp["loop_idx"] = np.arange(len(lp), dtype=np.int32)
    check("loops", len(lp), EXPECT["loops"])
    check("loop_ids_unique", int(lp.group_loop_id.nunique()), EXPECT["loops"])
    check("coord_pairs", int(lp[["chrom1", "start1", "end1", "chrom2", "start2", "end2"]].drop_duplicates().shape[0]), EXPECT["coord_pairs"])
    check("cis_only", int((lp.chrom1 == lp.chrom2).sum()), EXPECT["loops"])
    fa = pd.read_csv(f"{ANNOT}/gene_explorer_results/loop_functional_annotations.tsv.gz", sep="\t")
    lp = lp.merge(fa[["group_loop_id", "functional_class", "n_promoters_1", "n_promoters_2", "n_ccres_1", "n_ccres_2"]],
                  on="group_loop_id", how="left", validate="1:1")
    check("loops_with_functional_class", int(lp.functional_class.notna().sum()), EXPECT["loops"])
    lp["chrom"] = lp.chrom1
    lp["anchor1_id"] = lp.chrom1 + ":" + lp.start1.astype(str) + "-" + lp.end1.astype(str)
    lp["anchor2_id"] = lp.chrom2 + ":" + lp.start2.astype(str) + "-" + lp.end2.astype(str)
    lp = lp.rename(columns={"n_cluster_samples": "n_group_members", "n_supporting_samples": "n_supporting"})
    ann = pd.read_csv(f"{DERIVED}/sample_loop_support.tsv.gz", sep="\t")
    check("support", len(ann), EXPECT["support"])
    groups = ann.sample_id.map(dict(zip(s.sample_id, s.background_id))).groupby(ann.group_loop_id).nunique()
    lp["n_supporting_biosample_groups"] = lp.group_loop_id.map(groups)
    check("loops_with_supporting_groups", int(lp.n_supporting_biosample_groups.ge(1).sum()), EXPECT["loops"])
    lp["n_supporting_biosample_groups"] = lp.n_supporting_biosample_groups.astype(int)
    copy(cur, "loop", lp, ["loop_idx", "group_loop_id", "chrom", "start1", "end1", "start2", "end2", "distance_bp",
                           "patch_id", "cluster_id", "n_group_members", "n_supporting", "n_supporting_biosample_groups", "n_enriched_coordinates",
                           "n_sample_pixel_evidence", "representative_balanced_sum", "best_input_qvalue", "orphan_qsum",
                           "unionloops_filter_decision", "functional_class", "n_promoters_1", "n_promoters_2",
                           "n_ccres_1", "n_ccres_2", "anchor1_id", "anchor2_id"])
    lidx = dict(zip(lp.group_loop_id, lp.loop_idx))

    # ---- actual contributor support only; no membership expansion
    check("strict_classes", ann.strict_class.value_counts().to_dict(), {k: EXPECT[k] for k in ("Independent", "Rescued")})
    ann["loop_idx"] = ann.group_loop_id.map(lidx)
    ann["sample_idx"] = ann.sample_id.map(sidx)
    check("support_pairs_resolved", int(ann[["loop_idx","sample_idx"]].notna().all(axis=1).sum()), EXPECT["support"])
    n_fin_members = int(ann.strength.notna().sum())
    ann["loop_idx"] = ann.loop_idx.astype(np.int32)
    ann["sample_idx"] = ann.sample_idx.astype(np.int16)
    copy(cur, "loop_support", ann, ["loop_idx","sample_idx","strict_class","strength"])
    del ann

    # ---- original pixel evidence (primary records only)
    ev = pd.read_csv(f"{RUN}/loops/group_loop_evidence.tsv.gz", sep="\t")
    ev = ev[ev.group_loop_id.isin(lidx)]
    check("pixel_rows_primary", len(ev), EXPECT["pixel_rows_primary"])
    ev["loop_idx"] = ev.group_loop_id.map(lidx).astype(np.int32)
    ev["sample_idx"] = ev.sample_id.map(sidx).astype(np.int16)
    ev = ev.rename(columns={"pixel_start1": "start1", "pixel_start2": "start2", "la_exp.lowleft.qval": "q_lowleft",
                            "la_exp.donut.qval": "q_donut", "la_exp.vertical.qval": "q_vertical",
                            "la_exp.horizontal.qval": "q_horizontal"})
    copy(cur, "pixel_evidence", ev, ["loop_idx", "sample_idx", "start1", "start2", "balanced_observed",
                                     "q_lowleft", "q_donut", "q_vertical", "q_horizontal"])
    del ev

    # ---- genes, anchors, cCREs, links (existing validated annotation results)
    g = pd.read_csv(f"{ANNOT}/gene_explorer_results/gene_catalog.tsv.gz", sep="\t")
    gp = pd.read_csv(f"{ANNOT}/results/genes.tsv.gz", sep="\t", usecols=["gene_id", "promoter_start", "promoter_end"])
    g = g.merge(gp, on="gene_id", how="left", validate="1:1")
    check("genes", len(g), EXPECT["genes"])
    g = g.rename(columns={"own_evidence_associations":"supporting_associations"})
    copy(cur, "gene", g, ["gene_id", "symbol", "chrom", "start", "end", "strand", "biotype", "tss", "promoter_start",
                          "promoter_end", "gene_body_group_loops", "promoter_group_loops", "promoter_coordinate_pairs",
                          "connected_ccres", "connected_els_ccres", "supporting_samples",
                          "supporting_associations", "supporting_backgrounds",
                          "partner_promoter_genes"])
    a = pd.read_csv(f"{ANNOT}/results/anchors.tsv.gz", sep="\t")
    copy(cur, "anchor", a, ["anchor_id", "chrom", "start", "end", "n_gene_bodies", "n_promoters", "n_ccres"])
    cf = pd.read_csv(f"{ANNOT}/results/anchor_ccre_features.tsv.gz", sep="\t")
    copy(cur, "ccre", cf.drop_duplicates("ccre_id"), ["ccre_id", "chrom", "start", "end", "native_class"])
    ao = pd.read_csv(f"{ANNOT}/results/anchor_ccre_overlaps.tsv.gz", sep="\t").rename(columns={"feature_id": "ccre_id"})
    copy(cur, "anchor_ccre", ao, ["anchor_id", "ccre_id", "overlap_bp"])
    gl = pd.read_csv(f"{ANNOT}/results/loop_anchor_gene_links.tsv.gz", sep="\t")
    gl["loop_idx"] = gl.group_loop_id.map(lidx)
    check("gene_links_resolved", int(gl.loop_idx.notna().sum()), len(gl))
    copy(cur, "loop_gene_link", gl, ["loop_idx", "gene_id", "relation", "gene_anchor_side", "overlap_bp"])
    pc = pd.read_csv(f"{ANNOT}/results/promoter_ccre_links.tsv.gz", sep="\t")
    pc["loop_idx"] = pc.group_loop_id.map(lidx)
    check("promoter_ccre_rows", len(pc), EXPECT["promoter_ccre_rows"])
    copy(cur, "promoter_ccre_link", pc, ["loop_idx", "gene_id", "promoter_anchor_side", "ccre_id", "native_class",
                                         "promoter_overlap_bp", "ccre_overlap_bp"])
    gc = pd.read_csv(f"{ANNOT}/gene_explorer_results/gene_ccre_connections.tsv.gz", sep="\t")
    check("gene_ccre_pairs", len(gc), EXPECT["gene_ccre_pairs"])
    copy(cur, "gene_ccre", gc, ["gene_id", "ccre_id", "native_class", "group_loop_records", "coordinate_pairs",
                                "supporting_samples"])

    # Recount promoter-only unique gene/loop/sample triples, not raw anchor-link rows.
    cur.execute("""CREATE TEMP TABLE gene_support_recount AS
        WITH t AS (SELECT DISTINCT g.gene_id,s.loop_idx,s.sample_idx FROM core.loop_gene_link g
            JOIN core.loop_support s USING(loop_idx) WHERE g.relation='promoter')
        SELECT t.gene_id,count(*)::int n,count(DISTINCT t.sample_idx)::int samples,
            count(DISTINCT s.background_id)::int backgrounds
        FROM t JOIN core.sample s USING(sample_idx) GROUP BY t.gene_id""")
    differences = cur.execute("""SELECT count(*) FROM core.gene g LEFT JOIN gene_support_recount x USING(gene_id)
        WHERE (coalesce(g.supporting_associations,0),coalesce(g.supporting_samples,0),coalesce(g.supporting_backgrounds,0))
        IS DISTINCT FROM (coalesce(x.n,0),coalesce(x.samples,0),coalesce(x.backgrounds,0))""").fetchone()[0]
    report["gene_support_differences"] = differences
    cur.execute("UPDATE core.gene SET supporting_associations=0,supporting_samples=0,supporting_backgrounds=0")
    cur.execute("""UPDATE core.gene g SET supporting_associations=x.n,supporting_samples=x.samples,supporting_backgrounds=x.backgrounds
        FROM gene_support_recount x WHERE g.gene_id=x.gene_id""")

    cur.execute("""INSERT INTO core.coordinate_support
        SELECT chrom,start1,end1,start2,end2,count(DISTINCT loop_idx)::int,count(DISTINCT sample_idx)::int,
            count(DISTINCT background_id)::int
        FROM core.loop JOIN core.loop_support USING(loop_idx) JOIN core.sample USING(sample_idx)
        GROUP BY chrom,start1,end1,start2,end2""")
    check("unique_loops", cur.execute("SELECT count(*) FROM core.coordinate_support").fetchone()[0], EXPECT["coord_pairs"])

    cur.execute("INSERT INTO core.release VALUES (%s, now(), %s)", (RELEASE, json.dumps({k: EXPECT[k] for k in RELEASE_KEYS})))
    conn.commit()
    print(f"  committed ({time.time() - t0:.0f}s); building indexes", flush=True)
    conn.autocommit = True
    for sql in [
        "CREATE INDEX ON core.loop (chrom, start1)", "CREATE INDEX ON core.loop (chrom, start2)",
        "CREATE INDEX ON core.loop (patch_id)", "CREATE INDEX ON core.loop (cluster_id)",
        "CREATE INDEX ON core.loop_support (sample_idx, strict_class)",
        "CREATE INDEX ON core.pixel_evidence (loop_idx)",
        "CREATE INDEX ON core.gene (lower(symbol))", "CREATE INDEX ON core.gene (chrom, start)",
        "CREATE INDEX ON core.loop_gene_link (gene_id)", "CREATE INDEX ON core.loop_gene_link (loop_idx)",
        "CREATE INDEX ON core.promoter_ccre_link (gene_id)", "CREATE INDEX ON core.promoter_ccre_link (loop_idx)",
        "CREATE INDEX ON core.gene_ccre (gene_id)", "CREATE INDEX ON core.anchor_ccre (anchor_id)",
        "CREATE INDEX ON core.ccre (chrom, start)", "ANALYZE",
    ]:
        cur.execute(sql)
    # post-load database-side contract checks
    q = lambda sql: cur.execute(sql).fetchone()[0]
    check("db_support", q("select count(*) from core.loop_support"), EXPECT["support"])
    for cls in ("Independent","Rescued"):
        check("db_" + cls, q("select count(*) from core.loop_support where strict_class='" + cls + "'"), EXPECT[cls])
    check("db_support_counts", q("""select count(*) from core.loop l join
        (select loop_idx,count(*) n from core.loop_support group by loop_idx) s using(loop_idx)
        where l.n_supporting=s.n"""), EXPECT["loops"])
    check("db_strength_measured", q("select count(*) from core.loop_support where strength is not null"), n_fin_members)
    report["checks"]["db_strength_true_zero_measurements"] = q("select count(*) from core.loop_support where strength=0")
    report["seconds"] = round(time.time() - t0)
    report["pass"] = all(v.get("ok", True) for v in report["checks"].values() if isinstance(v, dict))
    json.dump(report, open(f"{VALIDATION}/import_core.json", "w"), indent=1, default=str)
    print("PASS" if report["pass"] else "FAIL", flush=True)


if __name__ == "__main__":
    main()
