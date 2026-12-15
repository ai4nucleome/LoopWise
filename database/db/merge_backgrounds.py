#!/usr/bin/env python3
"""Final background definition and per-map condition labels.

A background is the starting cell line, primary cell type or tissue; treatment, differentiation, knockout,
time point and donor go to the per-map column core.sample.condition_label.
  * merge 'wi38 raf' into 'wi38' (6 maps) and 'pdx1 egfp dcas9 krab h1' into 'h1-hesc' (1 map): 44 -> 42 backgrounds
  * short display labels (no arrows, brackets or state words)
  * recompute core.background.n_maps, core.gene.supporting_backgrounds (distinct backgrounds of the maps that
    support promoter loops; definition checked to reproduce all 75,024 stored values), release info 'backgrounds'
Run after relabel_backgrounds.py. Loops, support, local groups and pixels are not touched.
"""
import json
import sys

import psycopg
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

MERGE = {"wi38 raf": "wi38", "pdx1 egfp dcas9 krab h1": "h1-hesc"}
LABEL = {"cyt49": "CyT49 hESC", "h1-hesc": "H1 hESC", "h9-hesc": "H9 hESC", "t2000877": "T2000877", "t990275": "T990275",
         "293trex brd4 nut": "HEK293", "mammary-epithelial-cell": "HMEC", "hspc": "CD34+ HSPC", "wi38": "WI-38", "hesc": "hESC"}
U = "untreated"
COND = {  # sample_id -> readable condition (per map)
    "HIC00001": U, **{f"HIC0031{i}": "dexamethasone" for i in range(5)},
    "HIC00007": U, "HIC00008": "transdifferentiation, 120 h", "HIC00009": "transdifferentiation, 144 h", "HIC00010": "transdifferentiation, 168 h",
    "HIC00011": "transdifferentiation, 18 h", "HIC00012": "transdifferentiation, 24 h", "HIC00013": "transdifferentiation, 48 h",
    "HIC00014": "transdifferentiation, 72 h", "HIC00015": "transdifferentiation, 96 h", "HIC00016": "transdifferentiation, 9 h",
    "HIC00018": "CTCF-AID, auxin, 168 h", "HIC00019": "CTCF-AID, auxin, 24 h", "HIC00020": "CTCF-AID, DMSO control, 168 h", "HIC00021": "CTCF-AID, DMSO control, 24 h",
    "HIC00120": U, "HIC00121": "CD3/CD28 stimulation, 1 h", "HIC00122": "CD3/CD28 stimulation, 20 min",
    "HIC00025": "DMSO", "HIC00026": "gamma-secretase inhibitor", "HIC00269": U,
    "4DNFI2VYSX9M": "differentiated to foregut endoderm", "4DNFIK3NF6R2": "differentiated to pancreatic endoderm",
    "4DNFINXSKZ4F": "differentiated to definitive endoderm", "4DNFIXOWKAM6": "differentiated",
    "4DNFIIV4M7TF": U, "4DNFITRVKRPA": U, "4DNFIXP4QG5B": U, "4DNFIXVAKX9Q": U,
    "HIC00149": "gastric cancer, CCNE1 rearranged", "HIC00157": "gastric cancer, CCNE1 rearranged",
    "4DNFI6HDY7WZ": U, "4DNFI7JNCNFB": U, "4DNFI82R42AD": U, "4DNFICRGVN5L": "control", "4DNFIF995818": "flavopiridol",
    "4DNFIFJH2524": "RNase A", "4DNFIJ2XM4JW": "ammonium acetate", "4DNFINFQV712": "differentiated to definitive endoderm",
    "4DNFIW8IXCX1": "differentiated to definitive endoderm", "4DNFIYC4AJW5": "PDX1-eGFP dCas9-KRAB, differentiated to foregut endoderm",
    "4DNFI4DCV74I": "MYL2-GFP, differentiated to mesoderm", "4DNFI8RH55DO": "MYL2-GFP, differentiated to cardiomyocyte",
    "4DNFIIOUG5RF": "MYL2-GFP, differentiated to primitive cardiomyocyte", "4DNFIPO1DGLH": "MYL2-GFP, differentiated to cardiac progenitor",
    "4DNFIRO3DQCO": "MYL2-GFP, differentiated to cardiac mesoderm", "4DNFIT5YVTLO": "MYL2-GFP, differentiated",
    "4DNFILU5P5GI": "WAPL knockout", "4DNFINSKEZND": U, "4DNFIOND1BJD": "SCC4 knockout", "4DNFIQ6VCXFB": "WAPL and SCC4 double knockout",
    "4DNFIT64Q7A3": "wild type", "HIC00273": U, "HIC00274": "WAPL knockout", "HIC00275": "SCC4 knockout", "HIC00276": "WAPL and SCC4 double knockout",
    "4DNFI2NUHMIM": "RAD21-AID, auxin 6 h, 20 min washout", "4DNFIACWCWO1": "RAD21-AID, auxin 6 h, 60 min washout",
    "4DNFIBSLD9S9": "RAD21-AID, auxin 6 h, 180 min washout", "4DNFIFLDVASC": "RAD21-AID, no auxin", "4DNFILP99QJS": "RAD21-AID, auxin 6 h",
    "4DNFINKNVML6": "RAD21-AID, auxin 6 h, 40 min washout", "4DNFIYKBWW4V": "WAPL-AID, OsTIR1(F74G), no ligand",
    "HIC00039": "RAD21-AID, auxin 6 h, 180 min washout", "HIC00041": "RAD21-AID, auxin 6 h, 20 min washout",
    "HIC00045": "RAD21-AID, auxin 6 h, 40 min washout", "HIC00047": "RAD21-AID, auxin 6 h, 60 min washout",
    "HIC00002": "BRD4-NUT, tetracycline 8 h", "4DNFI6GRWM8P": U, "4DNFI8ZYY7VT": U, "4DNFIAVXXO55": U, "4DNFIB59T7NN": U, "4DNFIGBKMVCD": U,
    "HIC00091": U, "HIC00092": U, "HIC00318": U, "HIC00067": "G1 synchronised", "HIC00072": "G1 synchronised, STAG1 depletion",
    "HIC00073": "G1 synchronised, STAG2 depletion", "4DNFIBM9QCFG": U,
    "4DNFI19PH2JA": "donor 01160", "4DNFIBNXTSV4": "donor 01199", "4DNFIO88ACBQ": "donor 01137", "4DNFIY3RBYMQ": "donor 01176",
    "4DNFI25R51IO": "donor 01160", "4DNFISWHXA16": "donor 01199", "4DNFITF7RS3P": "donor 01137", "4DNFIW6ICDVM": "donor 01176",
    "HIC00260": U, "4DNFIS6HAUPP": U, "HIC00090": U, "4DNFIJTOIGOI": U, "HIC00096": "control vector",
    "HIC00097": "MYOD induced, differentiation medium", "HIC00098": "MYOD inducible, growth medium", "HIC00319": U,
    **{s: U for s in ["4DNFI18UHVRO", "4DNFIBGWGJ42", "4DNFIMIYU8VC", "4DNFIRILXQ67", "4DNFIU983D7P", "4DNFIYW415LY", "4DNFIZT8DRA6", "HIC00320",
                      "4DNFI5IHU27G", "HIC00321", "4DNFI43WFPJ5", "HIC00322", "4DNFIGUIV5KO", "HIC00186", "HIC00263", "HIC00134", "HIC00261",
                      "HIC00150", "HIC00183", "HIC00185", "HIC00176"]},
    "HIC00270": "differentiation day 0", "HIC00271": "differentiation day 3", "HIC00272": "differentiation day 6",
    "HIC00219": "H5N1 infection, 6 h", "HIC00221": "mock infection, 6 h", "HIC00222": "H5N1 ΔNS1 infection, 6 h", "HIC00223": "IFN-β, 6 h",
    "4DNFI7V61PXA": "control", "4DNFI9LQS315": "SARS-CoV-2 infected", "4DNFID42XF2K": "SARS-CoV-2 infected", "4DNFIOI9W577": "control",
    "4DNFIUXWCSL9": "SARS-CoV-2 infected", "HIC00148": "PRC1 inhibitor UNC4976", "HIC00151": "NaCl, 1 h", "HIC00184": "TNF-α, 4 h",
    "HIC00160": "proliferating", "HIC00161": "replicative senescence", "HIC00162": "RAF-induced senescence, day 10",
    "HIC00163": "RAF-induced senescence, day 2", "HIC00164": "RAF-induced senescence, day 4", "HIC00165": "RAF-induced senescence, siDNMT1, day 5",
    "HIC00167": "RAF-induced senescence, day 6", "HIC00168": "RAF system, untreated",
    "4DNFIVKQADWM": "AAVS1-GFP clone 6", "4DNFIYGPDLKF": "AAVS1-GFP clone 28",
    "HIC00172": "cardiac differentiation day 0", "HIC00173": "cardiac progenitor, day 7", "HIC00174": "primitive cardiomyocyte, day 15",
    "HIC00175": "ventricular cardiomyocyte, day 80", "HIC00177": "HERV-H1 knockout", "HIC00178": "HERV-H2 knockout",
    "HIC00181": "HERV-H2 insertion, clone 1", "HIC00182": "HERV-H2 insertion, clone 2",
}

with psycopg.connect(paths.DSN) as c:
    assert c.execute("select count(*) from core.background").fetchone()[0] == 44, "already applied?"
    ids = {r[0] for r in c.execute("select sample_id from core.sample")}
    assert set(COND) == ids, (ids - set(COND), set(COND) - ids)
    for old, new in MERGE.items():
        c.execute("update core.sample set background_id = %s where background_id = %s", (new, old))
        for t in ["annot.remap_background", "annot.sedb_background"]:
            c.execute(f"update {t} set background_id = %s where background_id = %s", (new, old))
        c.execute("delete from core.background where background_id = %s", (old,))
    for t, key in [("annot.remap_background", "biotype, match_term"), ("annot.sedb_background", "sedb_sample, match_term, match_level")]:   # drop duplicate mappings created by the merge
        c.execute(f"delete from {t} a using {t} b where a.ctid > b.ctid and a.background_id = b.background_id and ({', '.join('a.' + k.strip() for k in key.split(','))}) = ({', '.join('b.' + k.strip() for k in key.split(','))})")
    for bid, lab in LABEL.items():
        assert c.execute("update core.background set display_label = %s where background_id = %s", (lab, bid)).rowcount == 1, bid
    c.execute("update core.background b set n_maps = (select count(*) from core.sample s where s.background_id = b.background_id)")
    c.execute("alter table core.sample add column condition_label text")
    for sid, lab in COND.items():
        c.execute("update core.sample set condition_label = %s where sample_id = %s", (lab, sid))
    c.execute("comment on column core.sample.condition_label is 'Readable per-map condition (treatment, differentiation, knockout, time, donor)'")
    c.execute("""update core.gene g set supporting_backgrounds = coalesce(x.nb, 0) from core.gene g2 left join (
                   select l.gene_id, count(distinct s.background_id) nb from core.loop_gene_link l join core.loop_support ls using (loop_idx)
                   join core.sample s using (sample_idx) where l.relation = 'promoter' group by 1) x using (gene_id) where g.gene_id = g2.gene_id""")
    info = c.execute("select info from core.release").fetchone()[0]
    info["backgrounds"] = 42
    c.execute("update core.release set info = %s", (json.dumps(info),))
    n = c.execute("select count(*), sum(n_maps) from core.background").fetchone()
    assert n == (42, 155), n
    assert not c.execute("select 1 from core.sample s left join core.background b using (background_id) where b.background_id is null").fetchone()
    print("backgrounds", n, "| longest label", c.execute("select max(length(display_label)) from core.background").fetchone()[0],
          "| MYC supporting_backgrounds", c.execute("select supporting_backgrounds from core.gene where symbol='MYC'").fetchone()[0])

