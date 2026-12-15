#!/usr/bin/env python3
"""Replace generated cell-type labels with plain display labels ('base - qualifier', no arrows or brackets).

Only core.background.display_label changes. The old and new labels are printed. Run after import_core.py and
before merge_backgrounds.py.
"""
import sys

import psycopg
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

NEW = {
    "cyt49": "CyT49 hESC - endoderm",
    "pdx1 egfp dcas9 krab h1": "H1 hESC - foregut endoderm",
    "h9-hesc": "H9 hESC - cardiomyocyte",
    "t2000877": "Gastric cancer - T2000877",
    "t990275": "Gastric cancer - T990275",
    "293trex brd4 nut": "HEK293 - BRD4-NUT",
    "mammary-epithelial-cell": "Mammary epithelial cell",
    "hspc": "Hematopoietic stem and progenitor cell",
    "wi38 raf": "WI-38 - RAF-induced senescence",
    "hesc": "hESC - line not specified",
}

with psycopg.connect(paths.DSN) as c:
    for bid, lab in NEW.items():
        old = c.execute("select display_label from core.background where background_id = %s", (bid,)).fetchone()
        assert old, bid
        c.execute("update core.background set display_label = %s where background_id = %s", (lab, bid))
        print(f"{old[0]:45s} -> {lab}")
    bad = c.execute("select background_id, display_label from core.background where display_label ~ '[\u2192()/]'").fetchall()
    assert not bad, bad
