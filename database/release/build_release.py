#!/usr/bin/env python
"""Build the LoopWise download release into <release root>/<REL>/ (a new folder; never replaces one).

All tables are exported from the database or copied unchanged from the pipeline run.
Writes README.txt (schemas), SHA256SUMS and manifest.json. Raw Hi-C maps are NOT included (links only).
"""
import gzip, hashlib, json, os, shutil, subprocess, sys, time, tempfile
from pathlib import Path

import psycopg
from psycopg import sql

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

RUN = str(paths.RUN)
REL = settings.RELEASE
DEST = os.environ.get("LOOPWISE_RELEASE_DEST", str(paths.RELEASE_ROOT / REL))
EXPECTED = str(paths.EXPECTED)
OUT = None
DSN = paths.DSN
RUN_CONFIG = settings.run_config()
BIN = settings.resolution()
KB = f"{BIN / 1000:g}-kb"
label = settings.source_label

FILES = []   # (path, description, columns)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def export(conn, query, rel, desc, cols_doc):
    path = f"{OUT}/{rel}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with gzip.open(tmp, "wb", compresslevel=6) as gz:
        with conn.cursor().copy(f"COPY ({query}) TO STDOUT WITH (FORMAT csv, DELIMITER E'\\t', HEADER true, NULL '')") as cp:
            for chunk in cp:
                gz.write(chunk)
    os.replace(tmp, path)
    FILES.append((rel, desc, cols_doc))
    print(f"  {rel}  {os.path.getsize(path) / 1e6:.1f} MB", flush=True)


def main():
    global OUT
    t0 = time.time()
    if os.path.exists(DEST):
        raise RuntimeError('Refusing to replace an existing release: ' + DEST)
    os.makedirs(paths.RELEASE_ROOT, exist_ok=True)
    os.makedirs(paths.VALIDATION, exist_ok=True)
    OUT = tempfile.mkdtemp(prefix='.' + REL + '.staging_', dir=str(paths.RELEASE_ROOT))
    conn = psycopg.connect(DSN, options="-c default_transaction_read_only=on")
    conn.execute("SET TRANSACTION ISOLATION LEVEL REPEATABLE READ")
    info = conn.execute("select info from core.release").fetchone()[0]
    catalog = json.loads((paths.RUN / "group_catalog_qc.json").read_text())
    if catalog["n_group_loops_unionloops_pass"] != info["loops"]:
        raise ValueError("The loop count in the pipeline run differs from the database")
    assert conn.execute("select count(*) from core.loop").fetchone()[0] == info["loops"]

    # Loop table of the run, unchanged
    src = f"{RUN}/loops/group_loops_unionloops_pass.bedpe"
    primary_sha = sha256(src)
    with open(src, "rb") as f, gzip.open(f"{OUT}/loopwise_loops_primary_full.bedpe.gz", "wb") as g:
        shutil.copyfileobj(f, g)
    FILES.append(("loopwise_loops_primary_full.bedpe.gz", f"Loop table of the pipeline run with all its columns (uncompressed SHA-256 {primary_sha}).", "see header"))

    export(conn, """select l.chrom chrom1, l.start1, l.end1, l.chrom chrom2, l.start2, l.end2, l.group_loop_id, n.loop_name, l.distance_bp,
                    l.n_group_members, l.n_supporting, l.n_supporting_biosample_groups, l.functional_class, l.n_enriched_coordinates,
                    l.best_input_qvalue, l.representative_balanced_sum, l.patch_id, l.cluster_id
                    from core.loop l join core.loop_name n using (loop_idx) order by l.loop_idx""",
           "loopwise_loops.bedpe.gz", "One row per loop and local group. The same anchor pair can be called in several local groups; count distinct coordinates to obtain unique loops.",
           "BEDPE; group_loop_id; loop_name (G#####_L##, the name used in the article and on the website); distance_bp; n_group_members (maps in the local group); n_supporting (supporting maps); n_supporting_biosample_groups; functional_class; n_enriched_coordinates; best_input_qvalue; representative_balanced_sum; patch_id; cluster_id")
    export(conn, """select l.group_loop_id, s.sample_id,
                    ls.strict_class, ls.strength from core.loop_support ls join core.loop l using (loop_idx)
                    join core.sample s using (sample_idx) order by ls.loop_idx, ls.sample_idx""",
           "loopwise_sample_loop_support.tsv.gz", f"Maps that support each loop ({info['support']:,} rows), with the Independent or Rescued class.",
           "group_loop_id; sample_id; strict_class (Independent/Rescued); strength (empty = not measured).")
    export(conn, """select l.group_loop_id,l.patch_id,l.cluster_id,s.sample_id,s.background_id biosample_group_id,
                    m.cosine_to_medoid,m.margin,m.is_supporting from core.loop_group_member m
                    join core.loop l using(loop_idx) join core.sample s using(sample_idx)
                    order by m.loop_idx,m.sample_idx""",
           "loopwise_group_membership.tsv.gz", "All maps of the local group of each loop. Only the maps with is_supporting = t support the loop.",
           "group_loop_id; patch_id; cluster_id; sample_id; biosample_group_id; cosine_to_medoid; margin; is_supporting.")
    export(conn, f"""select l.group_loop_id, s.sample_id, l.chrom, p.start1 pixel_start1, p.start1 + {BIN} pixel_end1, p.start2 pixel_start2,
                    p.start2 + {BIN} pixel_end2, p.balanced_observed, p.q_lowleft, p.q_donut, p.q_vertical, p.q_horizontal
                    from core.pixel_evidence p join core.loop l using (loop_idx) join core.sample s using (sample_idx)
                    order by p.loop_idx, p.start1, p.start2, p.sample_idx""",
           "loopwise_pixel_evidence.tsv.gz", "Significant pixels (cooltools dots) that were pooled into each loop, with the map they come from.",
           "group_loop_id; sample_id; chrom; pixel_start1/end1; pixel_start2/end2; balanced_observed; q-values of the four local-enrichment kernels")
    # accessions are stored with mixed separators (", " or " "); list them comma-separated and link only the first one
    first_acc = r"(regexp_split_to_array(btrim(s.accessions), '[,[:space:]]+'))[1]"
    sources = ", ".join("({}, {}, {})".format(*(sql.Literal(v).as_string(conn) for v in (code, entry["label"], entry["url"])))
                        for code, entry in settings.CONFIG["hic_sources"].items())
    export(conn, f"""select s.sample_id, v.label as source, s.original_sample_name, s.sample_name, s.sample_state,
                    s.background_id biosample_group_id, b.display_label biosample_group, s.origin, b.category sample_type,
                    s.condition_class, s.condition_detail, s.source_conflict, s.metadata_note, s.source_accessions, s.evidence,
                    s.protocol, s.enzyme, s.study, regexp_replace(btrim(s.accessions), '[,[:space:]]+', ', ', 'g') accessions,
                    s.coverage total_contacts_5kb, s.n_independent, s.n_rescued, s.n_supporting,
                    replace(v.url, '{{accession}}', {first_acc}) source_url
                    from core.sample s join core.background b using (background_id)
                    join (values {sources}) v(code, label, url) on v.code = s.source order by s.sample_idx""",
           "loopwise_samples.tsv.gz", "Hi-C map metadata and links to the original raw data (raw maps are not redistributed).",
           "sample_id; source; original_sample_name; sample_name; sample_state; biosample_group_id; biosample_group; origin; sample_type; condition_class; condition_detail; source_conflict; metadata_note; source_accessions; evidence; protocol; enzyme; study; accessions (comma-separated); total_contacts_5kb; loop counts; source_url (first accession)")
    export(conn, """select g.gene_id, g.symbol, g.chrom, g.start, g."end", g.strand, g.biotype, g.tss, g.promoter_start, g.promoter_end,
                    g.promoter_group_loops, g.gene_body_group_loops, g.connected_ccres, g.supporting_samples, g.supporting_backgrounds supporting_biosample_groups
                    from core.gene g order by g.chrom, g.start""",
           "loopwise_genes.tsv.gz", f"{label('gencode')} basic genes with promoter (TSS ± {settings.PROMOTER_FLANK / 1000:g} kb, strand-aware) and loop summary.", "see header")
    export(conn, """select g.gene_id, g.symbol, l.group_loop_id, gl.relation, gl.gene_anchor_side, gl.overlap_bp
                    from core.loop_gene_link gl join core.gene g using (gene_id) join core.loop l using (loop_idx) order by g.symbol, l.loop_idx""",
           "loopwise_gene_loop_links.tsv.gz", "Gene–loop links (promoter or gene body overlapping a loop anchor).", "gene_id; symbol; group_loop_id; relation (promoter/gene_body); gene_anchor_side; overlap_bp")
    export(conn, """select g.gene_id, g.symbol, l.group_loop_id, p.promoter_anchor_side, p.ccre_id, p.native_class, c.chrom, c.start ccre_start, c."end" ccre_end
                    from core.promoter_ccre_link p join core.gene g using (gene_id) join core.loop l using (loop_idx) join core.ccre c using (ccre_id)
                    order by g.symbol, l.loop_idx, p.ccre_id""",
           "loopwise_promoter_ccre_links.tsv.gz", "Promoter–cCRE candidate links: promoter on one anchor, ENCODE cCRE on the opposite anchor (reference annotation; not proof of regulation).", "see header")
    export(conn, """select p.patch_id, s.sample_id, m.available, m.assignment_status, m.cluster_id, m.cosine_to_medoid, m.margin, m.silhouette
                    from core.patch_member m join core.patch p using (patch_index) join core.sample s using (sample_idx)
                    order by m.patch_index, m.sample_idx""",
           "loopwise_local_groups.tsv.gz", "Local group of every map in every region.", "patch_id; sample_id; available; assignment_status; cluster_id; cosine_to_medoid; margin; silhouette")
    export(conn, f"""select patch_id, chrom, offset_bins, context_row_start_bin*{BIN} context_row_start, context_row_end_bin*{BIN} context_row_end,
                    context_col_start_bin*{BIN} context_col_start, context_col_end_bin*{BIN} context_col_end, core_row_start_bin*{BIN} core_row_start,
                    core_row_end_bin*{BIN} core_row_end, core_col_start_bin*{BIN} core_col_start, core_col_end_bin*{BIN} core_col_end
                    from core.patch order by patch_index""",
           "loopwise_regions.tsv.gz", "Region (patch) geometry: {0} × {0}-bin contexts and owned {1} × {1}-bin cores.".format(RUN_CONFIG["window_bins"], RUN_CONFIG["core_bins"]), "coordinates in bp (may be negative/beyond chromosome ends for edge contexts)")

    # Annotation layers (anchor-level derived tables; third-party source terms apply, see README)
    export(conn, """select v.rsid, v.chrom, v.pos0, v.anchor_id, v.n_assoc, v.n_traits from annot.gwas_variant v order by v.chrom, v.pos0""",
           "annotation/gwas_variants_at_anchors.tsv.gz", f"GWAS Catalog variants located in loop anchors (release of {settings.SOURCES['gwas']['version']}).", "rsid; chrom; pos0 (0-based); anchor_id; n_assoc; n_traits")
    export(conn, """select vg.rsid, g.gene_id, g.symbol, vg.group_loop_id, vg.variant_anchor_side from annot.variant_gene vg join core.gene g using (gene_id)
                    order by vg.rsid, g.symbol""",
           "annotation/gwas_variant_gene_links.tsv.gz", "GWAS variant → loop → gene promoter on the opposite anchor (candidate links).", "rsid; gene_id; symbol; group_loop_id; variant_anchor_side")
    export(conn, """select group_loop_id, gene_id, symbol, variant_id, rsid, tissue, pip, variant_anchor_side from annot.loop_eqtl order by group_loop_id, gene_id""",
           "annotation/loop_supported_eqtl.tsv.gz", "Fine-mapped GTEx eQTLs (eQTL Catalogue, SuSiE) with the variant on one anchor and the eGene promoter on the other.", "see header; pip = posterior inclusion probability")
    export(conn, """select anchor_id, n_motifs, best_strand, best_p, best_score, best_start from annot.anchor_ctcf order by anchor_id""",
           "annotation/anchor_ctcf_motif.tsv.gz", f"Strongest CTCF motif ({label('ctcf_motif')}, FIMO p < {settings.CONFIG['ctcf_motif_p']:g}) per loop anchor.", "anchor_id; n_motifs; best_strand; best_p; best_score; best_start (0-based)")
    export(conn, """select group_loop_id, ctcf_class from annot.loop_ctcf order by group_loop_id""",
           "annotation/loop_ctcf_orientation.tsv.gz", "CTCF motif orientation class per local loop.", "convergent / tandem + / tandem - / divergent / one anchor / none")
    export(conn, """select a.anchor_id, a.se_id, a.sedb_sample, s.biosample_name, s.biosample_type, a.se_rank, a.overlap_bp
                    from annot.anchor_se a join annot.sedb_sample s using (sedb_sample) order by a.anchor_id, a.sedb_sample""",
           "annotation/anchor_super_enhancers.tsv.gz", f"{label('sedb')} super-enhancers overlapping loop anchors. Third-party data; the terms of SEdb apply.", "see header")
    export(conn, """select anchor_id, tf, n_biotypes, biotypes from annot.anchor_tf order by anchor_id, tf""",
           "annotation/anchor_tf_binding.tsv.gz", f"{label('remap')} non-redundant TF peaks overlapping loop anchors (TF and cell types). Third-party data under CC BY-NC 4.0.", "anchor_id; tf; n_biotypes; biotypes (comma-separated)")
    export(conn, """select 'SEdb' source, s.biosample_name external_name, m.background_id biosample_group_id, b.match_term, b.match_level, b.sample_id, b.sedb_sample external_id
                    from annot.sedb_map b join annot.sedb_sample s using (sedb_sample) join core.sample m using (sample_id)
                    union all select 'ReMap', biotype, background_id, match_term, match_level, sample_id, biotype
                    from annot.remap_map join core.sample using (sample_id) order by 1, 3, 6, 7""",
           "annotation/biosample_matching.tsv.gz", "Map-level reference matches by name or cell type. Group coverage is their union. A match does not imply a shared treatment.", "source; external_name; biosample_group_id; match_term; match_level; sample_id; external_id")
    export(conn, """select chrom, start1, end1, chrom as chrom2, start2, end2, n_maps, n_groups as n_biosample_groups
                    from core.coordinate_support order by chrom, start1, start2""",
           "loopwise_unique_loops.bedpe.gz", "Unique loops with the union of supporting maps and biosample groups at identical coordinates.", "BEDPE; n_maps; n_biosample_groups")

    # per-sample BEDPE
    os.makedirs(f"{OUT}/per_sample", exist_ok=True)
    sample_ids = [r[0] for r in conn.execute("select sample_id from core.sample order by sample_idx").fetchall()]
    for sid in sample_ids:
        path = f"{OUT}/per_sample/{sid}.bedpe.gz"
        with gzip.open(path, "wb") as gz:
            with conn.cursor().copy("""COPY (select l.chrom chrom1, l.start1, l.end1, l.chrom chrom2, l.start2, l.end2, l.group_loop_id, n.loop_name,
                    ls.strict_class, ls.strength, l.n_group_members, l.n_supporting
                    from core.loop_support ls join core.loop l using (loop_idx) join core.loop_name n using (loop_idx) join core.sample s using (sample_idx)
                    where s.sample_id = %s order by l.loop_idx) TO STDOUT WITH (FORMAT csv, DELIMITER E'\\t', HEADER true, NULL '')""", (sid,)) as cp:
                for chunk in cp:
                    gz.write(chunk)
    FILES.append(("per_sample/<sample_id>.bedpe.gz", f"{len(sample_ids)} files: the loops of each Hi-C map.", "BEDPE + group_loop_id; loop_name; strict_class; strength; n_group_members; n_supporting"))
    print(f"  per_sample: {len(sample_ids)} files", flush=True)

    shutil.copy(EXPECTED, f"{OUT}/loopwise_expected_5kb.h5")
    n_distances = int(RUN_CONFIG["expected_max_distance_bins"]) + 1
    FILES.append(("loopwise_expected_5kb.h5", f"Chromosome-wide {KB} expected contacts of each map (distances 0–{n_distances - 1} bins).",
                  f"datasets: expected [{len(sample_ids)} × {len(RUN_CONFIG['chromosomes'])} × {n_distances}], sample_id, chrom"))

    readme = [f"LoopWise release {REL}",
              f"Human ({RUN_CONFIG['input_assembly']}), {KB} resolution, {info['maps']} {RUN_CONFIG['input_protocol']} maps, {info['backgrounds']} biosample groups.",
              f"The catalogue contains {info['coord_pairs']:,} unique loops, {info['loops']:,} local loop records and "
              f"{info['support']:,} map-level annotations ({info['Rescued'] / info['support']:.1%} Rescued).",
              "Coordinates are 0-based, half-open. Raw Hi-C maps: see source_url in loopwise_samples.tsv.gz.", "",
              "Licence: LoopWise data are released under CC BY 4.0. Third-party annotations keep the licences of their sources: "
              f"annotation/anchor_tf_binding.tsv.gz ({label('remap')}) is under CC BY-NC 4.0, and the terms of SEdb apply to annotation/anchor_super_enhancers.tsv.gz.", "",
              f"Unique loops count identical {KB} anchor pairs once across all local groups (loopwise_unique_loops.bedpe.gz).",
              "Local loop records count each call in its own local group (loopwise_loops.bedpe.gz).",
              "Map-level annotations count one row per record and supporting map (loopwise_sample_loop_support.tsv.gz).",
              f"Of these annotations, {info['Independent']:,} are Independent and {info['Rescued']:,} are Rescued.", "",
              "The condition class describes experimental design. The sample state and condition detail describe each map.",
              "Accessions are comma-separated; source_url links only the first accession.", ""]
    for rel, desc, cols in FILES:
        readme += [rel, "  " + desc, "  Columns: " + cols, ""]
    open(f"{OUT}/README.txt", "w").write("\n".join(readme))
    sums, man = [], []
    for root, _, fs in os.walk(OUT):
        for f in sorted(fs):
            full = os.path.join(root, f)
            rel = os.path.relpath(full, OUT)
            if rel in ("SHA256SUMS", "manifest.json"):
                continue
            h = sha256(full)
            sums.append(f"{h}  {rel}")
            man.append({"path": rel, "bytes": os.path.getsize(full), "sha256": h})
    open(f"{OUT}/SHA256SUMS", "w").write("\n".join(sorted(sums, key=lambda s: s.split("  ")[1])) + "\n")
    json.dump({"release": REL, "files": sorted(man, key=lambda x: x["path"]),
               "counts": dict(info, biosample_groups=info["backgrounds"], unique_loops=info["coord_pairs"], loop_records=info["loops"],
                              map_level_annotations=info["support"], supporting_associations=info["support"]),
               "described": [{"path": r, "description": d, "columns": c} for r, d, c in FILES]}, open(f"{OUT}/manifest.json", "w"), indent=1)
    # Gate publication on actual exported rows, not SQL expectations alone.
    def rows(path):
        with gzip.open(path, 'rt') as f:
            return sum(1 for _ in f) - 1
    assert rows(f'{OUT}/loopwise_sample_loop_support.tsv.gz') == info["support"]
    assert rows(f'{OUT}/loopwise_group_membership.tsv.gz') == info["group_membership"]
    assert sum(rows(f'{OUT}/per_sample/{p}') for p in os.listdir(f'{OUT}/per_sample')) == info["support"]
    assert rows(f'{OUT}/loopwise_loops.bedpe.gz') == info['loops']
    assert rows(f'{OUT}/loopwise_unique_loops.bedpe.gz') == info['coord_pairs']
    assert {sid + '.bedpe.gz' for sid in sample_ids} == set(os.listdir(f'{OUT}/per_sample'))
    assert len(man) == len(FILES) + len(sample_ids), (len(man), 'unexpected release file count')   # FILES has one entry for per_sample/
    json.dump({'primary_sha256': primary_sha, 'counts': info, 'files': len(man)}, open(f'{paths.VALIDATION}/release_check.json','w'), indent=2)
    subprocess.run(['sha256sum','--quiet','-c','SHA256SUMS'],cwd=OUT,check=True)
    os.rename(OUT, DEST)  # Same filesystem: validated release becomes visible atomically.
    print('Validated release directory: ' + DEST, flush=True)
    print(f"done in {time.time() - t0:.0f}s; {len(man)} files", flush=True)


if __name__ == "__main__":
    main()
