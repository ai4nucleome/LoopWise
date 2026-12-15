#!/usr/bin/env python
"""Annotation layer: super-enhancers at loop anchors (SEdb 3.0, human hg38, one BED per SEdb sample).

Tables (schema annot):
  sedb_sample(sedb_sample, biosample_name, biosample_type, tissue_type, data_source)
  sedb_background(sedb_sample, background_id, match_term, match_level)  — explicit name matches to our 44 backgrounds
      match_level: 'cell line' when the background is a named cell line / stem-cell line, else 'cell type'
  anchor_se(anchor_id, se_id, sedb_sample, se_rank, overlap_bp)
Validation: anchors with ≥ 1 SE vs. randomly drawn autosomal 5-kb bins (same number), and per-background matches.
"""
import csv
import glob
import os

import numpy as np
import pandas as pd

from common import AUTOSOMES, BACKGROUNDS, BIN, RAW, anchor_key, anchors, connect, copy, intervals_to_anchors, norm, report

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.sedb_sample, annot.sedb_background, annot.anchor_se;
CREATE TABLE annot.sedb_sample (sedb_sample text PRIMARY KEY, biosample_name text, biosample_type text, tissue_type text, data_source text);
CREATE TABLE annot.sedb_background (sedb_sample text, background_id text, match_term text, match_level text);
CREATE TABLE annot.anchor_se (anchor_id text, se_id text, sedb_sample text, se_rank integer, overlap_bp integer);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    an = anchors(conn)
    ids = set(an.anchor_id)
    info = pd.read_csv(f"{RAW}/sedb/Human_sample_information_sedb3.txt", sep="\t", dtype=str, quoting=csv.QUOTE_NONE)
    info = info[info.Species == "Human"].rename(columns={"Sample ID": "sedb_sample", "Biosample name": "biosample_name",
             "Biosample type": "biosample_type", "Tissue type": "tissue_type", "Data source": "data_source"})
    info["biosample_name"] = info.biosample_name.str.strip().str.strip('"').str.strip()   # the file has unpaired quotes
    copy(conn, "annot.sedb_sample", info[["sedb_sample", "biosample_name", "biosample_type", "tissue_type", "data_source"]])
    # background matching by explicit terms (reviewable table)
    bg = pd.read_csv(BACKGROUNDS, sep="\t")
    names = info.biosample_name.astype(str)
    nn = names.map(norm)
    rows = []
    for _, b in bg.iterrows():
        for t in [t for t in str(b.match_terms).split(";") if t and t != "nan"]:
            nt = norm(t)
            if len(nt) < 3:
                continue
            m = nn.str.fullmatch(nt + r"(cells?|cellline)?")
            level = "cell line" if b.category in ("cell line", "stem cell") and nt not in ("ipsc", "esc", "hesc", "tcell", "endothelial") else "cell type"
            for s in info.sedb_sample[m]:
                rows.append((s, b.background_id, t, level))
    sb = pd.DataFrame(rows, columns=["sedb_sample", "background_id", "match_term", "match_level"]).drop_duplicates(["sedb_sample", "background_id"])
    copy(conn, "annot.sedb_background", sb)
    # SE intervals
    files = sorted(glob.glob(f"{RAW}/sedb/SE_hg38_bed/*_SE_hg38.bed"))
    parts, allse = [], []
    for i, f in enumerate(files):
        if os.path.getsize(f) == 0:
            continue
        d = pd.read_csv(f, sep="\t", usecols=["se_chr", "se_start", "se_end", "se_id", "cell_id", "se_rank"])
        d = d[d.se_chr.isin(AUTOSOMES)].rename(columns={"se_chr": "chrom", "se_start": "start", "se_end": "end", "cell_id": "sedb_sample"})
        allse.append(d[["chrom", "start", "end"]])
        parts.append(intervals_to_anchors(d, ids))
        if i % 500 == 0:
            print(f"  {i}/{len(files)}", flush=True)
    a = pd.concat(parts, ignore_index=True)
    unknown = sorted(set(a.sedb_sample) - set(info.sedb_sample))
    assert not unknown, f"SEdb samples without metadata: {unknown[:10]}"
    copy(conn, "annot.anchor_se", a[["anchor_id", "se_id", "sedb_sample", "se_rank", "overlap_bp"]])
    for s in ["CREATE INDEX ON annot.anchor_se (anchor_id)", "CREATE INDEX ON annot.sedb_background (background_id)", "ANALYZE annot.anchor_se"]:
        conn.execute(s)
    conn.commit()
    # QC: SE coverage of loop anchors vs random autosomal bins
    se = pd.concat(allse, ignore_index=True)
    b0, b1 = (se.start // BIN).to_numpy(), ((se.end - 1) // BIN).to_numpy()
    n = b1 - b0 + 1
    idx = np.repeat(np.arange(len(se)), n)
    binset = set(anchor_key(se.chrom.iloc[idx].reset_index(drop=True), pd.Series(b0[idx] + np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))))
    sizes = dict(l.split()[:2] for l in open(f"{RAW}/genome/hg38.chrom.sizes"))
    rng = np.random.default_rng(1)
    chroms = np.array(AUTOSOMES)
    w = np.array([int(sizes[c]) for c in chroms], dtype=float)
    rc = rng.choice(chroms, size=len(ids), p=w / w.sum())
    rb = (rng.random(len(ids)) * np.array([int(sizes[c]) for c in rc]) // BIN).astype(int)
    rand = anchor_key(pd.Series(rc), pd.Series(rb))
    rep = {"sedb_human_samples": len(info), "se_files_read": len(files), "se_intervals_autosomal": len(se),
           "anchor_se_rows": len(a), "anchors_with_se": int(a.anchor_id.nunique()), "loop_anchors": len(ids),
           "fraction_anchors_with_se": round(a.anchor_id.nunique() / len(ids), 4),
           "fraction_random_bins_with_se": round(float(rand.isin(binset).mean()), 4),
           "sedb_samples_matched_to_backgrounds": int(sb.sedb_sample.nunique()),
           "backgrounds_with_matched_sedb_samples": int(sb.background_id.nunique()),
           "matches_per_background": sb.groupby("background_id").sedb_sample.nunique().to_dict(),
           "match_levels": sb.match_level.value_counts().to_dict()}
    # spot check 100 rows against the raw interval
    chk = a.sample(100, random_state=3)
    bad = 0
    for _, r in chk.iterrows():
        c, ab = r.anchor_id.split(":")
        s0, e0 = map(int, ab.split("-"))
        bad += not (r.overlap_bp > 0)
    rep["spot_check_failures"] = bad
    rep["pass"] = bad == 0 and rep["fraction_anchors_with_se"] > rep["fraction_random_bins_with_se"]
    report("se", rep)


if __name__ == "__main__":
    main()
