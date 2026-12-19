#!/usr/bin/env python3
"""Write the maps, loops and genes of a finished pipeline run in the form read by the annotation scripts.

Reads the run and the metadata tables only; nothing is computed again. Output (<annotations>/catalog):
  samples.json            metadata and loop counts of the Hi-C maps
  loops/<chrom>.json.gz   loops with their local group, supporting maps and Independent/Rescued maps
  genes.json.gz           GENCODE basic genes on the chromosomes of the run
  release.json            counts checked by the later steps
"""
from __future__ import annotations

import collections
import gzip
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402
import settings  # noqa: E402

CHROMS = settings.chromosomes()


def dump(path, value, compressed=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(value, ensure_ascii=False, separators=(',', ':'), allow_nan=False).encode()
    if compressed:
        with path.open('wb') as raw:
            with gzip.GzipFile(fileobj=raw, mode='wb', mtime=0, compresslevel=6) as stream:
                stream.write(data)
    else:
        path.write_bytes(data)


def finite(value, digits=5):
    return round(float(value), digits) if pd.notna(value) and math.isfinite(float(value)) else None


def read_genes():
    target = settings.source_path('gencode')
    if not target.is_file():
        raise FileNotFoundError(f'{target} missing; run database/download/download_annotations.sh')
    genes = []
    with gzip.open(target, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if fields[0] not in CHROMS or fields[2] != 'gene':
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', fields[8]))
            genes.append([attrs.get('gene_name', ''), attrs['gene_id'], fields[0],
                          int(fields[3]) - 1, int(fields[4]), fields[6], attrs.get('gene_type', '')])
    assert genes, 'GENCODE gene parsing failed'
    return genes


def main():
    run, data = paths.RUN.resolve(), paths.CATALOG
    data.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(run / 'sample_manifest.tsv', sep='\t').fillna('')
    metadata = settings.samples().set_index('sample_id')
    different = set(manifest.sample_id) ^ set(metadata.index)
    if different:
        raise ValueError(f'The metadata tables and the pipeline run contain different maps: {sorted(different)}')
    sample_ids = manifest.sample_id.tolist()
    si = {s: i for i, s in enumerate(sample_ids)}
    qc = pd.read_csv(run / 'enriched_pixel_qc.tsv', sep='\t').set_index('sample_id').to_dict('index')
    avail = pd.read_csv(run / 'sample_local_usability.tsv', sep='\t').set_index('sample_id').to_dict('index')
    primary = run / 'loops/group_loops_unionloops_pass.bedpe'
    loops = pd.read_csv(primary, sep='\t', low_memory=False).fillna('')
    assert len(loops.group_loop_id.unique()) == len(loops)
    loop_order = {x: i for i, x in enumerate(loops.group_loop_id)}
    assert loops.passes_unionloops_filter.all()
    print(f'{len(sample_ids)} maps, {len(loops):,} loop records', flush=True)

    # Independent and Rescued come from stage 9 of the pipeline; they are not inferred from counts or membership.
    independent = [[] for _ in range(len(loops))]
    rescued = [[] for _ in range(len(loops))]
    n_strict = 0
    for chunk in pd.read_csv(paths.SUPPORT_CLASSES, sep='\t', usecols=['group_loop_id', 'sample_id', 'association_class'], chunksize=150000):
        for lid, sid, cls in chunk[['group_loop_id', 'sample_id', 'association_class']].itertuples(index=False, name=None):
            dest = independent if cls == 'Independent' else rescued if cls == 'Rescued' else None
            assert dest is not None, cls
            dest[loop_order[lid]].append(si[sid])
            n_strict += 1
    assert n_strict == int(loops.n_supporting_samples.sum())
    members, supporters = [], []
    counts = [collections.Counter(n_independent=0, n_rescued=0) for _ in sample_ids]
    for i, row in enumerate(loops.itertuples(index=False)):
        mem = sorted(si[s] for s in row.cluster_samples.split('&'))
        sup = sorted(si[s] for s in row.supporting_samples.split('&'))
        ind, res = sorted(independent[i]), sorted(rescued[i])
        assert len(ind) == len(set(ind)) and len(res) == len(set(res))
        assert set(ind).isdisjoint(res) and sorted(ind + res) == sup
        assert set(sup).issubset(mem)
        independent[i], rescued[i] = ind, res
        members.append(mem); supporters.append(sup)
        for s in ind:
            counts[s]['n_independent'] += 1
        for s in res:
            counts[s]['n_rescued'] += 1

    samples = []
    for i, sid in enumerate(sample_ids):
        m, q = metadata.loc[sid].to_dict(), qc[sid]
        m.update(background_id=m.pop('biosample_group_id'), condition_label=m['condition_detail'],
                 coverage=int(m['coverage']), source_conflict=m['source_conflict'] == '1')
        samples.append(dict(m, sample_idx=i, sample_id=sid,
            valid_fraction=finite(q['finite_positive_weight_fraction']), available_fraction=finite(avail[sid]['available_patch_fraction']),
            significant_pixels=int(q['n_significant_pixels']), tested_pixels=int(q['n_tested_pixels']),
            calling_rate=finite(q['significant_pixel_rate'], 12), **counts[i]))
    dump(data / 'samples.json', samples)
    print('Map metadata and support classes checked', flush=True)

    for chrom in CHROMS:
        selected = np.flatnonzero(loops.chrom1.values == chrom)
        groups, group_indices, rows = [], {}, []
        for i in selected:
            row = loops.iloc[i]
            gid = row.cluster_id
            if gid not in group_indices:
                group_indices[gid] = len(groups)
                groups.append([gid, members[i]])
            rows.append([row.group_loop_id, int(row.start1), int(row.start2), row.patch_id,
                group_indices[gid], supporters[i], independent[i], rescued[i]])
        dump(data / 'loops' / f'{chrom}.json.gz', {'groups': groups, 'loops': rows}, True)

    genes = read_genes()
    dump(data / 'genes.json.gz', genes, True)
    release = dict(release=settings.RELEASE, samples=len(samples), biosampleGroups=len({s['background_id'] for s in samples}),
        groupLoops=len(loops),
        uniqueCoordinates=len(loops.drop_duplicates(['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2'])),
        annotations=int(loops.n_cluster_samples.sum()), supportingAssociations=n_strict,
        independent=sum(map(len, independent)), rescued=sum(map(len, rescued)), genes=len(genes))
    dump(data / 'release.json', release)
    print(json.dumps(release, indent=2), flush=True)


if __name__ == '__main__':
    main()
