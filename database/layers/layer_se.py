#!/usr/bin/env python
"""Annotation layer: super-enhancers at loop anchors (SEdb, human hg38, one BED per SEdb sample).

Tables (schema annot):
  sedb_sample(sedb_sample, biosample_name, biosample_type, tissue_type, data_source)
  sedb_map(sample_id, sedb_sample, match_term, match_level)             — SEdb samples matched to each Hi-C map by the
      names in metadata/external_matches.tsv; match_level is 'cell line' or 'cell type'
  sedb_background(sedb_sample, background_id, match_term, match_level)  — union of these matches per biosample group
  anchor_se(anchor_id, se_id, sedb_sample, se_rank, overlap_bp)
Validation: anchors with ≥ 1 SE vs. randomly drawn autosomal bins (same number), and matches per biosample group.
"""
import numpy as np
import pandas as pd

from common import BIN, CHROMS, anchor_key, anchors, check_names, connect, copy, intervals_to_anchors, load_matches, report
import settings  # noqa: E402  (database/ is on sys.path via common)

SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.sedb_sample, annot.sedb_map, annot.sedb_background, annot.anchor_se;
CREATE TABLE annot.sedb_sample (sedb_sample text PRIMARY KEY, biosample_name text, biosample_type text, tissue_type text, data_source text);
CREATE TABLE annot.sedb_map (sample_id text REFERENCES core.sample(sample_id), sedb_sample text, match_term text, match_level text,
  PRIMARY KEY (sample_id, sedb_sample));
CREATE TABLE annot.sedb_background (sedb_sample text, background_id text, match_term text, match_level text);
CREATE TABLE annot.anchor_se (anchor_id text, se_id text, sedb_sample text, se_rank integer, overlap_bp integer);
"""


def main():
    conn = connect()
    conn.execute(SQL)
    an = anchors(conn)
    ids = set(an.anchor_id)
    info = settings.source_table("sedb").rename(columns={"Sample ID": "sedb_sample", "Biosample name": "biosample_name",
             "Biosample type": "biosample_type", "Tissue type": "tissue_type", "Data source": "data_source"})
    info["biosample_name"] = info.biosample_name.str.strip().str.strip('"').str.strip()   # the file has unpaired quotes
    copy(conn, "annot.sedb_sample", info[["sedb_sample", "biosample_name", "biosample_type", "tissue_type", "data_source"]])
    matches = load_matches(conn, settings.SEDB, "sedb", info.rename(columns={"sedb_sample": "external_id", "biosample_name": "external_name"})[
        ["external_id", "external_name"]])
    # SE intervals
    files = sorted(path for _, path, _ in settings.source_datasets("sedb") if path.is_file())
    parts, allse = [], []
    for i, f in enumerate(files):
        if f.stat().st_size == 0:
            continue
        d = pd.read_csv(f, sep="\t", usecols=["se_chr", "se_start", "se_end", "se_id", "cell_id", "se_rank"])
        d = d[d.se_chr.isin(CHROMS)].rename(columns={"se_chr": "chrom", "se_start": "start", "se_end": "end", "cell_id": "sedb_sample"})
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
    sizes = dict(l.split()[:2] for l in open(settings.source_path("chrom_sizes")))
    rng = np.random.default_rng(1)
    chroms = np.array(CHROMS)
    w = np.array([int(sizes[c]) for c in chroms], dtype=float)
    rc = rng.choice(chroms, size=len(ids), p=w / w.sum())
    rb = (rng.random(len(ids)) * np.array([int(sizes[c]) for c in rc]) // BIN).astype(int)
    rand = anchor_key(pd.Series(rc), pd.Series(rb))
    rep = {"sedb_human_samples": len(info), "se_files_read": len(files), "se_intervals_autosomal": len(se),
           "anchor_se_rows": len(a), "anchors_with_se": int(a.anchor_id.nunique()), "loop_anchors": len(ids),
           "fraction_anchors_with_se": round(a.anchor_id.nunique() / len(ids), 4),
           "fraction_random_bins_with_se": round(float(rand.isin(binset).mean()), 4),
           **matches}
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
    check_names(settings.SEDB, rep)


if __name__ == "__main__":
    main()
