#!/usr/bin/env python
"""Annotation layer: CTCF motif orientation at loop anchors (JASPAR motif scanned with FIMO on both strands).

Per anchor: number of motif hits and the strand of the strongest hit (lowest p).
Per loop:  convergent (anchor1 +, anchor2 −), tandem + (+,+), tandem − (−,−), divergent (−,+), one anchor, none.
Background: 20,000 random autosomal bins scanned the same way.
Tables: annot.anchor_ctcf(anchor_id, n_motifs, best_strand, best_p, best_score, best_start), annot.loop_ctcf(group_loop_id, ctcf_class)
"""
import gzip
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from common import BIN, CHROMS, anchors, connect, copy, report
import paths  # noqa: E402  (database/ is on sys.path via common)
import settings  # noqa: E402

WORK = str(paths.CTCF_WORK)
GENOME = settings.source_path("genome")
FA = str(paths.PROCESSED / GENOME.name.removesuffix(".gz"))
BEDTOOLS = paths.executable("bedtools", "LOOPWISE_BEDTOOLS")
FIMO = paths.executable("fimo", "LOOPWISE_FIMO")   # MEME suite
MEME = str(settings.source_path("ctcf_motif"))
P_THRESHOLD = str(settings.CONFIG["ctcf_motif_p"])
CHUNKS = 16
SQL = """
CREATE SCHEMA IF NOT EXISTS annot;
DROP TABLE IF EXISTS annot.anchor_ctcf, annot.loop_ctcf;
CREATE TABLE annot.anchor_ctcf (anchor_id text PRIMARY KEY, n_motifs integer, best_strand char(1), best_p double precision, best_score real, best_start integer);
CREATE TABLE annot.loop_ctcf (group_loop_id text PRIMARY KEY, ctcf_class text);
"""


def scan(bed: pd.DataFrame, tag: str) -> pd.DataFrame:
    """bed: chrom,start,end,name → FIMO hits (name, start, strand, score, p)."""
    parts = [bed.iloc[i::CHUNKS] for i in range(CHUNKS)]

    def run(i):
        b, fa, out = f"{WORK}/{tag}.{i}.bed", f"{WORK}/{tag}.{i}.fa", f"{WORK}/{tag}.{i}.fimo.tsv"
        parts[i].to_csv(b, sep="\t", header=False, index=False)
        subprocess.run([BEDTOOLS, "getfasta", "-fi", FA, "-bed", b, "-nameOnly", "-fo", fa], check=True)
        with open(out, "w") as fh:
            subprocess.run([FIMO, "--thresh", P_THRESHOLD, "--text", "--skip-matched-sequence", "--verbosity", "1", MEME, fa], stdout=fh, check=True)
        return out

    with ThreadPoolExecutor(CHUNKS) as ex:
        outs = list(ex.map(run, range(CHUNKS)))
    hits = pd.concat([pd.read_csv(o, sep="\t") for o in outs], ignore_index=True)
    hits = hits.rename(columns={"sequence_name": "name", "p-value": "p"})
    return hits[["name", "start", "strand", "score", "p"]]


def per_anchor(hits: pd.DataFrame) -> pd.DataFrame:
    best = hits.sort_values(["name", "p", "score"], ascending=[True, True, False]).drop_duplicates("name")
    n = hits.groupby("name").size().rename("n_motifs")
    return best.set_index("name").join(n).reset_index()


def main():
    os.makedirs(WORK, exist_ok=True)
    if not os.path.exists(FA):
        with gzip.open(GENOME, "rb") as f, open(FA + ".tmp", "wb") as g:
            shutil.copyfileobj(f, g, 1 << 24)
        os.replace(FA + ".tmp", FA)
        subprocess.run([BEDTOOLS, "getfasta", "-fi", FA, "-bed", "/dev/null"], capture_output=True)   # builds .fai
    conn = connect()
    conn.execute(SQL)
    an = anchors(conn)
    # plain sequence names (A0, A1, …) so FIMO reports 1-based positions relative to each anchor sequence
    bed = pd.DataFrame({"chrom": an.chrom, "start": an.start, "end": an.start + BIN, "name": [f"A{i}" for i in range(len(an))]})
    key = dict(zip(bed.name, an.anchor_id))
    hits = scan(bed, "anchors")
    assert hits.name.isin(key.keys()).all() and hits.start.between(1, BIN).all()
    hits["pos0"] = hits.name.map(dict(zip(bed.name, bed.start))) + hits.start - 1
    hits["name"] = hits.name.map(key)
    pa = per_anchor(hits)
    out = pd.DataFrame({"anchor_id": pa.name, "n_motifs": pa.n_motifs, "best_strand": pa.strand, "best_p": pa.p, "best_score": pa.score,
                        "best_start": pa.pos0})
    copy(conn, "annot.anchor_ctcf", out)
    # random background bins
    sizes = dict(l.split()[:2] for l in open(settings.source_path("chrom_sizes")))
    rng = np.random.default_rng(7)
    w = np.array([int(sizes[c]) for c in CHROMS], float)
    rc = rng.choice(CHROMS, 20000, p=w / w.sum())
    rs = (rng.random(20000) * np.array([int(sizes[c]) - BIN for c in rc]) // BIN * BIN).astype(int)
    rbed = pd.DataFrame({"chrom": rc, "start": rs, "end": rs + BIN, "name": [f"r{i}" for i in range(20000)]})
    rbed = rbed[~rbed.duplicated(["chrom", "start"])]
    rpa = per_anchor(scan(rbed, "random"))
    # loop classes
    loops = pd.DataFrame(conn.execute("select group_loop_id, anchor1_id, anchor2_id from core.loop").fetchall(), columns=["group_loop_id", "a1", "a2"])
    st = dict(zip(out.anchor_id, out.best_strand))
    s1, s2 = loops.a1.map(st), loops.a2.map(st)
    cls = np.select([s1.isna() & s2.isna(), s1.isna() | s2.isna(), (s1 == "+") & (s2 == "-"), (s1 == "+") & (s2 == "+"), (s1 == "-") & (s2 == "-")],
                    ["none", "one anchor", "convergent", "tandem +", "tandem -"], "divergent")
    loops["ctcf_class"] = cls
    copy(conn, "annot.loop_ctcf", loops[["group_loop_id", "ctcf_class"]])
    conn.commit()
    vc = loops.ctcf_class.value_counts().to_dict()
    both = sum(vc.get(k, 0) for k in ["convergent", "tandem +", "tandem -", "divergent"])
    rep = {"anchors": len(an), "anchors_with_motif": len(out), "fraction_anchors_with_motif": round(len(out) / len(an), 4),
           "random_bins": len(rbed), "fraction_random_bins_with_motif": round(len(rpa) / len(rbed), 4),
           "loop_classes": vc, "loops_with_motif_on_both_anchors": both,
           "convergent_fraction_of_two_sided": round(vc.get("convergent", 0) / max(1, both), 4),
           "expected_convergent_if_random_orientation": 0.25,
           "motif_strand_balance": out.best_strand.value_counts().to_dict()}
    rep["pass"] = rep["fraction_anchors_with_motif"] > rep["fraction_random_bins_with_motif"] and both > 0
    report("ctcf", rep)


if __name__ == "__main__":
    main()
