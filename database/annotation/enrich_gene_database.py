#!/usr/bin/env python3
"""Gene-level tables: loops of every GENCODE gene, linked cCREs, partner genes and supporting maps.

Reads the loop annotation of annotate_catalog.py; loops are not filtered, merged or reassigned.
"""
import csv
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import numpy as np

from annotate_catalog import ANNOT, BIN, CATALOG, CHROMS, FLANK, json_write, table
import settings  # noqa: E402  (database/ is on sys.path via annotate_catalog)
from prepare_references import sha256

VERSION = 'final_joint_gene_explorer_v2'
KINDS = ['Promoter–promoter', 'Promoter–cCRE', 'Promoter–other',
         'cCRE–cCRE', 'cCRE–other', 'Other–other']


def load(path):
    with gzip.open(path, 'rt') if path.suffix == '.gz' else path.open() as stream:
        return json.load(stream)


def read_table(path):
    with gzip.open(path, 'rt') if path.suffix == '.gz' else path.open() as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def functional_class(promoters1, promoters2, ccres1, ccres2):
    """Disjoint hierarchy; every final loop belongs to exactly one category."""
    if promoters1 and promoters2:
        return KINDS[0]
    if (promoters1 and ccres2) or (promoters2 and ccres1):
        return KINDS[1]
    if promoters1 or promoters2:
        return KINDS[2]
    if ccres1 and ccres2:
        return KINDS[3]
    if ccres1 or ccres2:
        return KINDS[4]
    return KINDS[5]


def main():
    base = ANNOT / 'results'
    assert load(base / 'summary.json')['status'] == 'PASS'
    out = ANNOT / 'gene_explorer_results'
    out.mkdir(exist_ok=True)
    samples_path = CATALOG / 'samples.json'
    samples = load(samples_path)
    assert [s['sample_idx'] for s in samples] == list(range(len(samples)))
    genes_path = base / 'genes.tsv.gz'
    genes = {g['gene_id']: g for g in read_table(genes_path)}
    raw_genes = load(CATALOG / 'genes.json.gz')
    assert len(genes) == len(raw_genes)
    categories = Counter()
    functional_rows, gene_rows, sample_rows, ccre_rows, pp_rows = [], [], [], [], []
    reverse_count = 0
    total_loops = total_member = total_own = 0
    promoter_loop_ids = set()
    all_connected_ccres = set()
    class_ccres, class_genes = defaultdict(set), defaultdict(set)
    source_files = [samples_path, genes_path, base / 'summary.json', Path(__file__).resolve()]
    for chrom in CHROMS:
        ann_path = CATALOG / f'annotations/{chrom}.json.gz'
        loops_path = CATALOG / f'loops/{chrom}.json.gz'
        source_files.extend([ann_path, loops_path])
        ann, shard = load(ann_path), load(loops_path)
        by_id = {r[0]: r for r in shard['loops']}
        by_ids = set(by_id)
        assert len(by_id) == len(shard['loops'])
        total_loops += len(by_id)
        total_own += sum(len(r[5]) for r in by_id.values())
        total_member += sum(len(shard['groups'][r[4]][1]) for r in by_id.values())
        promoter_genes = defaultdict(set)
        gene_annotation = {g['id']: g for g in ann['genes']}
        ccre_features = {c['id']: c for a in ann['anchors'].values() for c in a['ccres']}
        # Complete reverse index of loop-anchor cCREs, including elements with no gene link.
        reverse = {cid: {'id':cid,'chr':chrom,'start':c['start'],'end':c['end'],
                   'native_class':c['native_class'],'source_anchor_id':c['source_anchor_id'],
                   'genes':{},'loops':set()} for cid,c in ccre_features.items()}
        for row in shard['loops']:
            lid, start1, start2 = row[:3]
            a1 = ann['anchors'][f'{chrom}:{start1}-{start1+BIN}']
            a2 = ann['anchors'][f'{chrom}:{start2}-{start2+BIN}']
            kind = functional_class(a1['promoters'], a2['promoters'], a1['ccres'], a2['ccres'])
            categories[kind] += 1
            functional_rows.append((lid, chrom, start1, start2, kind, len(a1['promoters']),len(a2['promoters']),len(a1['ccres']),len(a2['ccres'])))
            for anchor in (a1,a2):
                for c in anchor['ccres']:
                    reverse[c['id']]['loops'].add(lid)
            for ga in a1['promoters']:
                for gb in a2['promoters']:
                    if ga != gb:
                        promoter_genes[ga].add(gb); promoter_genes[gb].add(ga)
            for ga,gb in sorted({tuple(sorted((ga,gb))) for ga in a1['promoters'] for gb in a2['promoters'] if ga != gb}):
                side_a = 1 if ga in a1['promoters'] else 2
                side_b = 1 if gb in a1['promoters'] else 2
                assert side_a != side_b
                pp_rows.append((ga, genes[ga]['symbol'], gb, genes[gb]['symbol'], lid, chrom, start1, start2,
                                shard['groups'][row[4]][0], len(row[5]), side_a, side_b))
        for gid,g in genes.items():
            if g['chrom'] != chrom:
                continue
            q = gene_annotation.get(gid, {'bodyLoops':[], 'promoterLoops':[], 'links':[]})
            body, prom = q['bodyLoops'], q['promoterLoops']
            assert set(body).issubset(by_ids) and set(prom).issubset(by_ids)
            own = np.zeros(len(samples),dtype=np.uint32)
            memberships = np.zeros(len(samples),dtype=np.uint32)
            coordinates = set()
            for lid in prom:
                r = by_id[lid]
                own[r[5]] += 1
                memberships[shard['groups'][r[4]][1]] += 1
                coordinates.add((r[1],r[2]))
                promoter_loop_ids.add(lid)
            assert np.all(own <= memberships)
            # Distinct cCREs/genes are summaries, not new loops.
            per_ccre = defaultdict(set)
            for lid,side,aid,cid in q['links']:
                assert lid in prom
                per_ccre[cid].add(lid)
                reverse[cid]['genes'].setdefault(gid,set()).add(lid)
            ccres = set(per_ccre)
            all_connected_ccres.update(ccres)
            for cid, ids in per_ccre.items():
                supported = {i for lid in ids for i in by_id[lid][5]}
                c = ccre_features[cid]
                class_ccres[c['native_class']].add(cid); class_genes[c['native_class']].add(gid)
                ccre_rows.append((gid,g['symbol'],cid,chrom,c['start'],c['end'],c['native_class'],len(ids),
                                  len({(by_id[lid][1],by_id[lid][2]) for lid in ids}),len(supported)))
            supported_samples = np.flatnonzero(own)
            member_samples = np.flatnonzero(memberships)
            backgrounds = {samples[i]['background_id'] for i in supported_samples}
            record = {'gene_id':gid,'symbol':g['symbol'],'chrom':chrom,'start':int(g['start']),'end':int(g['end']),
                'strand':g['strand'],'biotype':g['biotype'],'tss':int(g['gene_level_tss']),
                'gene_body_group_loops':len(body),'promoter_group_loops':len(prom),
                'promoter_coordinate_pairs':len(coordinates),'connected_ccres':len(ccres),
                'connected_els_ccres':sum(ccre_features[c]['native_class'] in ('pELS','dELS') for c in ccres),
                'supporting_samples':len(supported_samples),'group_annotated_samples':len(member_samples),
                'own_evidence_associations':int(own.sum()),'group_inferred_associations':int((memberships-own).sum()),
                'supporting_backgrounds':len(backgrounds),'partner_promoter_genes':len(promoter_genes[gid])}
            gene_rows.append(record)
            # Only nonzero sample annotations are stored; zeros remain implicit.
            for i in member_samples:
                sample_rows.append((gid,g['symbol'],samples[i]['sample_id'],samples[i]['background_id'],
                                    int(own[i]),int(memberships[i]-own[i]),int(memberships[i])))
        reverse_count += len(reverse)
        print(f'[gene database] {chrom}: {len(by_id):,} loops, {len(reverse):,} loop-anchor cCREs',flush=True)
    release = load(CATALOG / 'release.json')
    assert (total_loops, total_member, total_own) == (release['groupLoops'], release['annotations'], release['supportingAssociations'])
    assert {g['gene_id'] for g in gene_rows} == set(genes) and len(gene_rows) == len(genes)
    assert sum(categories.values()) == total_loops
    table(out/'gene_catalog.tsv.gz',list(gene_rows[0]),([r[k] for k in gene_rows[0]] for r in gene_rows))
    table(out/'gene_sample_connections.tsv.gz',['gene_id','symbol','sample_id','biosample_group_id','own_evidence_group_loops','group_inferred_group_loops','group_annotated_loops'],sample_rows)
    table(out/'gene_ccre_connections.tsv.gz',['gene_id','symbol','ccre_id','chrom','start','end','native_class','group_loop_records','coordinate_pairs','supporting_samples'],ccre_rows)
    table(out/'promoter_promoter_connections.tsv.gz',['gene_id_1','symbol_1','gene_id_2','symbol_2','group_loop_id','chrom','start1','start2','group_id','supporting_samples','gene_1_anchor_side','gene_2_anchor_side'],pp_rows)
    table(out/'loop_functional_annotations.tsv.gz',['group_loop_id','chrom','start1','start2','functional_class','n_promoters_1','n_promoters_2','n_ccres_1','n_ccres_2'],functional_rows)
    table(out/'functional_class_summary.tsv',['functional_class','group_loop_records','fraction'],((k,categories[k],categories[k]/total_loops) for k in KINDS))
    table(out/'connected_ccre_class_summary.tsv',['native_class','distinct_ccres','distinct_genes'],
          ((c,len(class_ccres[c]),len(class_genes[c])) for c in sorted(class_ccres)))
    summary = {'version':VERSION,'source':'final group-aware joint catalog only','samples':len(samples),
        'final_group_loops':total_loops,'unique_coordinate_pairs':release['uniqueCoordinates'],'sample_loop_annotations':total_member,
        'own_evidence_associations':total_own,'all_gencode_genes':len(gene_rows),
        'genes_with_any_body_or_promoter_loop':sum(g['gene_body_group_loops']>0 or g['promoter_group_loops']>0 for g in gene_rows),
        'genes_without_body_or_promoter_loop':sum(g['gene_body_group_loops']==0 and g['promoter_group_loops']==0 for g in gene_rows),
        'genes_with_promoter_loops':sum(g['promoter_group_loops']>0 for g in gene_rows),
        'genes_with_promoter_ccre_links':sum(g['connected_ccres']>0 for g in gene_rows),
        'promoter_connected_ccres':len(all_connected_ccres),'all_loop_anchor_ccres':reverse_count,
        'gene_ccre_pairs':len(ccre_rows),'gene_sample_annotation_rows':len(sample_rows),
        'promoter_promoter_relation_rows':len(pp_rows),
        'distinct_promoter_promoter_gene_pairs':len({(r[0],r[2]) for r in pp_rows}),
        'group_loops_with_promoter':len(promoter_loop_ids),'functional_classes':dict(categories),
        'status':'PASS','definitions':{
            'scope':'All loop records of the run.',
            'zero_genes':'Zero connected loops means no match under this release/annotation rule, not absence of biological interactions.',
            'sample_counts':'Promoter-associated group-loop records per sample; coordinate-identical groups remain distinct.',
            'promoter_promoter_orientation':'Gene IDs are canonically sorted; gene_1_anchor_side/gene_2_anchor_side map them to BEDPE anchor 1/2. No change to loop coordinates.',
            'functional_class':'Mutually exclusive priority: promoter-promoter; promoter-cCRE; promoter-other; cCRE-cCRE; cCRE-other; other-other.',
            'ccre':settings.source_label('ccre')+' native class. Not sample-specific activity or causal target evidence.',
            'promoter':settings.source_label('gencode')+f' gene-level TSS +/-{FLANK} bp; alternative transcripts are not added.'}}
    json_write(out/'summary.json',summary)
    json_write(out/'analysis_manifest.json',{'version':VERSION,'inputs':{str(p):sha256(p) for p in source_files},
        'outputs':{p.name:sha256(p) for p in out.glob('*.tsv*')}})
    print(json.dumps(summary,indent=2),flush=True)


if __name__ == '__main__':
    main()
