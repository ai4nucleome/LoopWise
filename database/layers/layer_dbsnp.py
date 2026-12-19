#!/usr/bin/env python
"""Annotation layer: dbSNP common variants located in loop anchors (rsID → position lookup for the batch annotation and variant-to-gene tools).

Source: UCSC bigBed of common variants (GRCh38, 0-based chromStart). Read with pybbi; only variants whose
chromStart lies in a loop anchor are kept. Table annot.snp(rsid PRIMARY KEY, chrom, pos0, anchor_id, ref, alts).
"""
import pandas as pd

from common import CHROMS, anchors, connect, copy, points_to_anchors, report
import settings  # noqa: E402  (database/ is on sys.path via common)

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.snp;
CREATE TABLE annot.snp (rsid text, chrom text, pos0 integer, anchor_id text, ref text, alts text);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    ids = set(anchors(conn).anchor_id)
    import bbi
    f = bbi.open(str(settings.source_path("dbsnp")))
    n = kept = 0
    for chrom in CHROMS:
        size = f.chromsizes[chrom]
        parts = []
        for s0 in range(0, size, 5_000_000):
            d = f.fetch_intervals(chrom, s0, min(size, s0 + 5_000_000))
            if len(d):
                d = d[(d.start >= s0)]          # an interval is reported once: by the window that contains its start
                n += len(d)
                parts.append(d[["chrom", "start", "name", "ref", "alts"]])
        ch = pd.concat(parts, ignore_index=True).rename(columns={"start": "pos0", "name": "rsid"})
        ch["alts"] = ch.alts.astype(str).str.rstrip(",")
        x = points_to_anchors(ch, ids)
        kept += len(x)
        copy(conn, "annot.snp", x[["rsid", "chrom", "pos0", "anchor_id", "ref", "alts"]])
        conn.commit()
    conn.execute("CREATE INDEX ON annot.snp (rsid)")
    conn.execute("CREATE INDEX ON annot.snp (anchor_id)")
    conn.execute("ANALYZE annot.snp")
    conn.commit()
    q = lambda s: conn.execute(s).fetchone()[0]
    rep = {"dbsnp_common_rows": n, "rows_in_loop_anchors": kept, "fraction_in_anchors": round(kept / max(1, n), 4),
           "distinct_rsids": q("select count(distinct rsid) from annot.snp"),
           "gwas_variants_also_in_dbsnp_common": q("select count(*) from annot.gwas_variant g where exists (select 1 from annot.snp s where s.rsid = g.rsid)"),
           "position_agreement_with_gwas": q("""select count(*) from annot.gwas_variant g join annot.snp s using (rsid) where s.pos0 = g.pos0""")}
    rep["pass"] = kept > 0
    report("dbsnp", rep)


if __name__ == "__main__":
    main()
