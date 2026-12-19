#!/usr/bin/env python3
"""Versioned many-to-many annotations of the final, group-specific catalog.

Never alters loops, group membership, evidence labels, or production caches.
Only unique anchors are de-duplicated for interval computation.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import re
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

from intervals import interval_join, promoter
from prepare_references import RECEIPT, sha256

HERE = Path(__file__).resolve().parent
ANNOT = paths.ANNOT
CATALOG = paths.CATALOG
CHROMS = settings.chromosomes()
BIN = settings.resolution()
FLANK = settings.PROMOTER_FLANK
VERSION = 'loop_annotation_v2'


def json_write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + '.partial')
    if path.suffix == '.gz':
        with gzip.open(partial, 'wt') as stream:
            json.dump(data, stream, separators=(',', ':'), allow_nan=False)
    else:
        partial.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    os.replace(partial, path)


def table(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + '.partial')
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(partial, 'wt') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(columns)
        writer.writerows(rows)
    os.replace(partial, path)


def read_genes(gtf):
    genes = {}
    transcripts = []
    with gzip.open(gtf, 'rt') as stream:
        for line in stream:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if fields[0] not in CHROMS or fields[2] not in ('gene', 'transcript'):
                continue
            attrs = dict(re.findall(r'(\S+) "([^"]*)";', fields[8]))
            start, end, strand = int(fields[3]) - 1, int(fields[4]), fields[6]
            ps, pe, tss = promoter(start, end, strand, FLANK)
            gene_id = attrs['gene_id']
            if fields[2] == 'gene':
                if gene_id in genes:
                    raise ValueError(f'Duplicate gene ID: {gene_id}')
                genes[gene_id] = {'id': gene_id, 'symbol': attrs.get('gene_name', gene_id),
                    'chr': fields[0], 'start': start, 'end': end, 'strand': strand,
                    'biotype': attrs.get('gene_type', ''), 'tss': tss,
                    'promoterStart': ps, 'promoterEnd': pe}
            else:
                transcripts.append((gene_id, attrs['transcript_id'], fields[0], start, end, strand, tss))
    return genes, transcripts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--production', type=Path, default=paths.RUN)
    parser.add_argument('--output', type=Path, default=ANNOT / 'results')
    args = parser.parse_args()
    out = args.output.resolve()
    if out == args.production.resolve() or args.production.resolve() in out.parents:
        raise ValueError('Annotation output must not be inside the read-only production directory')
    out.mkdir(parents=True, exist_ok=True)
    catalog = args.production / 'loops/group_loops_unionloops_pass.bedpe'
    gtf = settings.source_path('gencode')
    ccre_source = settings.source_path('ccre')
    receipt = RECEIPT
    samples_path = CATALOG / 'samples.json'
    source_paths = [catalog, gtf, ccre_source, receipt, samples_path,
                    Path(__file__).resolve(), HERE / 'intervals.py']
    inputs = {str(p): {'bytes': p.stat().st_size, 'sha256': sha256(p)} for p in source_paths}
    ccre_receipt = json.loads(receipt.read_text())
    if inputs[str(ccre_source)]['sha256'] != ccre_receipt['sha256']:
        raise ValueError('cCRE source checksum differs from its pinned receipt')

    genes, transcripts = read_genes(gtf)
    with gzip.open(CATALOG / 'genes.json.gz', 'rt') as stream:
        existing_genes = json.load(stream)
    expected_genes = {(r[1], r[0], r[2], r[3], r[4], r[5], r[6]) for r in existing_genes}
    parsed_genes = {(g['id'], g['symbol'], g['chr'], g['start'], g['end'], g['strand'], g['biotype']) for g in genes.values()}
    if expected_genes != parsed_genes:
        raise ValueError('GENCODE genes differ from the exported gene table')
    samples = json.loads(samples_path.read_text())
    sample_lookup = {s['sample_id']: s for s in samples}
    max_distance = int(settings.run_config()['max_loci_separation'])
    loops, anchors = [], {}
    loop_ids = set()
    per_chrom_loops = defaultdict(list)
    for row in csv.DictReader(catalog.open(), delimiter='\t'):
        if row['chrom1'] != row['chrom2'] or row['chrom1'] not in CHROMS:
            raise ValueError('Unexpected non-autosomal or trans catalog entry')
        lid, chrom = row['group_loop_id'], row['chrom1']
        if lid in loop_ids:
            raise ValueError(f'Duplicate group-loop ID: {lid}')
        loop_ids.add(lid)
        anchor_ids = []
        for side in (1, 2):
            start, end = int(row[f'start{side}']), int(row[f'end{side}'])
            if start % BIN or end - start != BIN:
                raise ValueError('Loop anchors must be single bins of the pipeline run')
            aid = f'{chrom}:{start}-{end}'
            anchors[aid] = {'id': aid, 'chr': chrom, 'start': start, 'end': end}
            anchor_ids.append(aid)
        supporters = row['supporting_samples'].split('&')
        members = row['cluster_samples'].split('&')
        if not set(supporters).issubset(members) or not set(members).issubset(sample_lookup):
            raise ValueError('Sample provenance cannot be resolved')
        loop = {'id': lid, 'chr': chrom, 'a1': anchor_ids[0], 'a2': anchor_ids[1],
                'patch': row['patch_id'], 'group': row['cluster_id'], 'supporters': supporters,
                'members': members, 'distance': int(row['distance_bp'])}
        if loop['distance'] > max_distance:
            raise ValueError('Loop exceeds the maximum distance of the pipeline run')
        loops.append(loop)
        per_chrom_loops[chrom].append(loop)
    if len(loops) != json.loads((args.production / 'group_catalog_qc.json').read_text())['n_group_loops_unionloops_pass']:
        raise ValueError('The loop table is incomplete')
    if set(sample_lookup) != set(settings.run_config()['sample_ids']):
        raise ValueError('The maps of the catalog differ from the maps of the pipeline run')
    print(f'[inputs] {len(loops):,} group loops; {len(anchors):,} unique anchors; {len(genes):,} genes', flush=True)

    queries = {c: [(a['start'], a['end'], aid) for aid, a in anchors.items() if a['chr'] == c] for c in CHROMS}
    gene_overlap, promoter_overlap, ccre_overlap = defaultdict(list), defaultdict(list), defaultdict(list)
    for chrom in CHROMS:
        chrom_genes = [g for g in genes.values() if g['chr'] == chrom]
        for aid, gid, bp in interval_join(queries[chrom], [(g['start'], g['end'], g['id']) for g in chrom_genes]):
            gene_overlap[aid].append((gid, bp))
        for aid, gid, bp in interval_join(queries[chrom], [(g['promoterStart'], g['promoterEnd'], g['id']) for g in chrom_genes]):
            promoter_overlap[aid].append((gid, bp))

    # Read each standard BED3+3 row exactly as supplied by ENCODE. Not BED6.
    ccre_by_chrom = defaultdict(list)
    class_counts = Counter()
    auto_class_counts = Counter()
    with ccre_source.open() as stream:
        for line in stream:
            chrom, start, end, source_id, ccre_id, native_class = line.rstrip('\n').split('\t')
            class_counts[native_class] += 1
            if chrom in CHROMS:
                auto_class_counts[native_class] += 1
                ccre_by_chrom[chrom].append((int(start), int(end), ccre_id, source_id, native_class))
    if dict(class_counts) != ccre_receipt['class_counts_all_contigs']:
        raise ValueError('The cCRE classes differ from the source receipt')
    relevant_ccres = {}
    for chrom in CHROMS:
        records = ccre_by_chrom.pop(chrom)
        record_by_id = {r[2]: r for r in records}
        for aid, cid, bp in interval_join(queries[chrom], [(r[0], r[1], r[2]) for r in records]):
            ccre_overlap[aid].append((cid, bp))
            start, end, _, source_id, native_class = record_by_id[cid]
            relevant_ccres[cid] = {'id': cid, 'chr': chrom, 'start': start, 'end': end,
                                  'source_anchor_id': source_id, 'native_class': native_class}
        print(f'[overlaps] {chrom}: {sum(len(ccre_overlap[a]) for _, _, a in queries[chrom]):,} anchor-cCRE links', flush=True)

    anchor_order = sorted(anchors, key=lambda aid: (CHROMS.index(anchors[aid]['chr']), anchors[aid]['start']))
    table(out / 'anchors.tsv.gz', ['anchor_id', 'chrom', 'start', 'end', 'n_gene_bodies', 'n_promoters', 'n_ccres'],
          ((aid, anchors[aid]['chr'], anchors[aid]['start'], anchors[aid]['end'],
            len(gene_overlap[aid]), len(promoter_overlap[aid]), len(ccre_overlap[aid])) for aid in anchor_order))
    table(out / 'genes.tsv.gz', ['gene_id', 'symbol', 'chrom', 'start', 'end', 'strand', 'biotype', 'gene_level_tss', 'promoter_start', 'promoter_end'],
          ((g['id'], g['symbol'], g['chr'], g['start'], g['end'], g['strand'], g['biotype'], g['tss'], g['promoterStart'], g['promoterEnd']) for g in genes.values()))
    table(out / 'transcript_tss.tsv.gz', ['gene_id', 'transcript_id', 'chrom', 'start', 'end', 'strand', 'tss'], transcripts)
    for name, relation in [('anchor_gene_body_overlaps', gene_overlap), ('anchor_promoter_overlaps', promoter_overlap), ('anchor_ccre_overlaps', ccre_overlap)]:
        def rows():
            for aid in anchor_order:
                for fid, bp in sorted(relation[aid]):
                    if name.endswith('ccre_overlaps'):
                        target = relevant_ccres[fid]
                        length = target['end'] - target['start']
                    else:
                        target = genes[fid]
                        length = (target['promoterEnd'] - target['promoterStart']) if 'promoter' in name else (target['end'] - target['start'])
                    yield aid, fid, bp, bp / BIN, bp / length
        table(out / (name + '.tsv.gz'), ['anchor_id', 'feature_id', 'overlap_bp', 'anchor_fraction', 'feature_fraction'], rows())
    table(out / 'anchor_ccre_features.tsv.gz', ['ccre_id', 'chrom', 'start', 'end', 'source_anchor_id', 'native_class'],
          ((c['id'], c['chr'], c['start'], c['end'], c['source_anchor_id'], c['native_class']) for c in relevant_ccres.values()))

    gene_body_loops, gene_promoter_loops, gene_regulatory_links = defaultdict(set), defaultdict(set), defaultdict(list)
    n_gene_links = n_promoter_ccre = 0
    def gene_link_rows():
        nonlocal n_gene_links
        for loop in loops:
            for side, aid, other in [(1, loop['a1'], loop['a2']), (2, loop['a2'], loop['a1'])]:
                for name, relation, index in [('gene_body', gene_overlap, gene_body_loops), ('promoter', promoter_overlap, gene_promoter_loops)]:
                    for gid, bp in relation[aid]:
                        index[gid].add(loop['id'])
                        n_gene_links += 1
                        yield loop['id'], loop['patch'], loop['group'], gid, name, side, aid, other, bp, len(loop['supporters'])
    table(out / 'loop_anchor_gene_links.tsv.gz', ['group_loop_id', 'patch_id', 'group_id', 'gene_id', 'relation', 'gene_anchor_side', 'gene_anchor_id', 'opposite_anchor_id', 'overlap_bp', 'n_supporting_samples'], gene_link_rows())

    class_links = defaultdict(lambda: {'ccres': set(), 'loops': set(), 'genes': set(), 'link_rows': 0})

    def promoter_ccre_rows():
        nonlocal n_promoter_ccre
        for loop in loops:
            for side, aid, other in [(1, loop['a1'], loop['a2']), (2, loop['a2'], loop['a1'])]:
                for gid, promoter_bp in promoter_overlap[aid]:
                    for cid, ccre_bp in ccre_overlap[other]:
                        ccre = relevant_ccres[cid]
                        n_promoter_ccre += 1
                        stats = class_links[ccre['native_class']]
                        stats['ccres'].add(cid)
                        stats['loops'].add(loop['id'])
                        stats['genes'].add(gid)
                        stats['link_rows'] += 1
                        gene_regulatory_links[gid].append((loop['id'], side, other, cid))
                        yield (loop['id'], loop['patch'], loop['group'], gid, genes[gid]['symbol'], side,
                               aid, other, cid, ccre['native_class'], promoter_bp, ccre_bp,
                               len(loop['supporters']), loop['distance'])
    table(out / 'promoter_ccre_links.tsv.gz', ['group_loop_id', 'patch_id', 'group_id', 'gene_id', 'symbol', 'promoter_anchor_side', 'promoter_anchor_id', 'opposite_anchor_id', 'ccre_id', 'native_class', 'promoter_overlap_bp', 'ccre_overlap_bp', 'n_supporting_samples', 'loop_distance_bp'], promoter_ccre_rows())

    table(out / 'promoter_ccre_class_summary.tsv', ['native_class', 'unique_ccres', 'group_loops', 'genes', 'link_rows'],
          ((c, len(v['ccres']), len(v['loops']), len(v['genes']), v['link_rows']) for c, v in sorted(class_links.items())))

    loop_lookup = {loop['id']: loop for loop in loops}
    summaries = []
    for gid, gene in genes.items():
        body = gene_body_loops[gid]
        prom = gene_promoter_loops[gid]
        if not body and not prom:
            continue
        links = gene_regulatory_links[gid]
        ccres = {link[3] for link in links}
        enhancer_ids = {cid for cid in ccres if relevant_ccres[cid]['native_class'] in ('pELS', 'dELS')}
        backgrounds = {sample_lookup[s]['background_id'] for lid in prom for s in loop_lookup[lid]['supporters']}
        coordinates = {(loop_lookup[lid]['a1'], loop_lookup[lid]['a2']) for lid in prom}
        summary = {'gene_id': gid, 'symbol': gene['symbol'], 'chrom': gene['chr'], 'biotype': gene['biotype'],
                   'gene_body_group_loops': len(body), 'promoter_group_loops': len(prom),
                   'promoter_coordinate_pairs': len(coordinates), 'opposite_ccres': len(ccres),
                   'opposite_els_ccres': len(enhancer_ids), 'supporting_backgrounds': len(backgrounds)}
        summaries.append(summary)
    summaries.sort(key=lambda x: (-x['opposite_els_ccres'], -x['promoter_group_loops'], x['gene_id']))
    table(out / 'gene_summary.tsv', list(summaries[0]), ([r[k] for k in summaries[0]] for r in summaries))

    shards = CATALOG / 'annotations'
    for chrom in CHROMS:
        chrom_genes = []
        for gid, gene in genes.items():
            if gene['chr'] != chrom or not (gene_body_loops[gid] or gene_promoter_loops[gid]):
                continue
            record = dict(gene)
            record.update(bodyLoops=sorted(gene_body_loops[gid]), promoterLoops=sorted(gene_promoter_loops[gid]),
                          links=sorted(gene_regulatory_links[gid]))
            chrom_genes.append(record)
        chrom_anchors = {aid: {'start': anchors[aid]['start'], 'end': anchors[aid]['end'],
                        'genes': [gid for gid, _ in sorted(gene_overlap[aid])],
                        'promoters': [gid for gid, _ in sorted(promoter_overlap[aid])],
                        'ccres': [dict(relevant_ccres[cid], overlapBp=bp) for cid, bp in sorted(ccre_overlap[aid])]}
                        for aid in anchor_order if anchors[aid]['chr'] == chrom}
        json_write(shards / (chrom + '.json.gz'), {'version': VERSION, 'genes': chrom_genes, 'anchors': chrom_anchors})

    summary = {'version': VERSION, 'production': str(args.production.resolve()), 'assembly': 'GRCh38',
        'coordinate_system': '0-based half-open; positive overlap only',
        'sources': {k: settings.source_label(k) for k in ('gencode', 'ccre')},
        'promoter_rule': f'gene-level strand-aware TSS +/-{FLANK} bp inclusive, clipped at the origin; not all transcript promoters',
        'samples': len(samples), 'group_loops': len(loops),
        'unique_coordinate_pairs': len({(r['a1'], r['a2']) for r in loops}),
        'unique_anchors': len(anchors), 'autosomal_gencode_genes': len(genes),
        'autosomal_basic_transcripts': len(transcripts), 'autosomal_registry_ccres': sum(auto_class_counts.values()),
        'registry_class_counts_autosomes': dict(auto_class_counts), 'overlapping_ccres': len(relevant_ccres),
        'anchors_overlapping_gene_body': sum(bool(gene_overlap[a]) for a in anchors),
        'anchors_overlapping_promoter': sum(bool(promoter_overlap[a]) for a in anchors),
        'anchors_overlapping_ccre': sum(bool(ccre_overlap[a]) for a in anchors),
        'genes_with_body_loops': sum(bool(gene_body_loops[g]) for g in genes),
        'genes_with_promoter_loops': sum(bool(gene_promoter_loops[g]) for g in genes),
        'genes_with_promoter_ccre_links': sum(bool(gene_regulatory_links[g]) for g in genes),
        'loop_anchor_gene_relation_rows': n_gene_links, 'promoter_ccre_link_rows': n_promoter_ccre,
        'group_loops_with_promoter_ccre_links': len({x[0] for v in gene_regulatory_links.values() for x in v}),
        'status': 'PASS', 'checks': ['maps and loops of the pipeline run', 'unique group-loop IDs',
             'single-bin anchors within the maximum distance', 'GENCODE rows identical to the exported gene table',
             'cCRE checksum and class counts', 'positive many-to-many overlap',
             'opposite-anchor promoter-cCRE links only; both orientations', 'group-loop identities preserved'],
        'interpretation': 'cCRE native class is cell-type agnostic; overlap is not measured activity. '
                          'Promoter-cCRE connections are physical candidate links, not causal regulatory assignments. '
                          'Group-inferred members remain distinct from own significant-pixel evidence.'}
    json_write(out / 'summary.json', summary)
    json_write(out / 'analysis_manifest.json', {'version': VERSION, 'inputs': inputs,
               'outputs': {p.name: {'sha256': sha256(p), 'bytes': p.stat().st_size} for p in out.glob('*.tsv*')},
               'shards': {p.name: sha256(p) for p in shards.glob('*.json*')}})
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
