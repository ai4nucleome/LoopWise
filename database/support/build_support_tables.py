#!/usr/bin/env python
"""Derive the map-level support and local-group membership tables imported into the database."""
import json
import os
import h5py
import numpy as np
import pandas as pd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

RUN = paths.RUN
KEY = ['group_loop_id', 'sample_id']
VALIDATION = paths.VALIDATION
VALIDATION.mkdir(parents=True, exist_ok=True)

def main():
    # Stage 7 writes one row per supporting map and a separate membership table.
    catalog = json.loads((RUN / 'group_catalog_qc.json').read_text())
    support = pd.read_csv(RUN / 'loops/sample_loop_support.tsv.gz', sep='\t',
                          usecols=KEY + ['patch_id', 'cluster_id'])
    members = pd.read_csv(RUN / 'loops/group_membership.tsv.gz', sep='\t', comment='#')
    classes = pd.read_csv(paths.SUPPORT_CLASSES, sep='\t', usecols=KEY + ['association_class'])
    support = support.merge(classes.rename(columns={'association_class': 'strict_class'}),
                            on=KEY, how='left', validate='one_to_one')
    if len(support) != len(classes) or not support.strict_class.isin(['Independent', 'Rescued']).all():
        raise ValueError("The support classes and supporting maps do not match")
    if (len(support) != catalog['n_supporting_associations'] or
            len(members) != catalog['n_group_membership_rows']):
        raise ValueError("Incomplete support or membership table")
    report = dict(loops=catalog['n_group_loops_unionloops_pass'],
                  supporting_associations=len(support), group_membership_rows=len(members),
                  strict_class_counts=support.strict_class.value_counts().to_dict())
    with h5py.File(RUN / 'strength/group_loop_sample_strength.h5', 'r') as h:
        li = {s: i for i, s in enumerate(h['group_loop_id'][:].astype(str))}
        si = {s: i for i, s in enumerate(h['sample_id'][:].astype(str))}
        st, fm = h['strength'][:], h['finite_mask'][:]
    r = support.group_loop_id.map(li).to_numpy(dtype=np.intp)
    c = support.sample_id.map(si).to_numpy(dtype=np.intp)
    support['strength'] = np.where(fm[r, c] & np.isfinite(st[r, c]), st[r, c], np.nan)
    support['annotation_source'] = 'pooled_component_contributor'
    out = paths.DERIVED
    out.mkdir(parents=True, exist_ok=True)
    for name, frame in [('sample_loop_support', support), ('group_membership', members)]:
        path = out / (name + '.tsv.gz')
        tmp = out / (name + '.tmp.tsv.gz')
        frame.to_csv(tmp, sep='\t', index=False, na_rep='', compression={'method': 'gzip', 'compresslevel': 3})
        os.replace(tmp, path)
        print(f'{name}: {len(frame):,}', flush=True)
    report.update(strength_measured=int(support.strength.notna().sum()),
                  strength_true_zeros=int(support.strength.eq(0).sum()),
                  membership_is_not_a_call=True)
    (VALIDATION / 'derived_support.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2), flush=True)

if __name__ == '__main__':
    main()
