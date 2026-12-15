"""Write the counts that import_core.py must reproduce (validation/import_expect.json).

The counts are read from the pipeline output tables, the support summary and the annotation summaries,
and are cross-checked against each other before they are written.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

run=paths.RUN; annot=paths.ANNOT; val=paths.VALIDATION
val.mkdir(parents=True,exist_ok=True)
manifest=pd.read_csv(run/'sample_manifest.tsv',sep='\t',usecols=['sample_id'])
support=json.loads((val/'derived_support.json').read_text())
ann=json.loads((annot/'results/summary.json').read_text()); assert ann['status']=='PASS'
gene=json.loads((annot/'gene_explorer_results/summary.json').read_text()); assert gene['status']=='PASS'
release=json.loads((paths.CATALOG/'release.json').read_text())
loops=pd.read_csv(run/'loops/group_loops_unionloops_pass.bedpe',sep='\t',usecols=['group_loop_id'])
ids=set(loops.group_loop_id); pixels=0
for chunk in pd.read_csv(run/'loops/group_loop_evidence.tsv.gz',sep='\t',usecols=['group_loop_id'],chunksize=500000):
    pixels+=int(chunk.group_loop_id.isin(ids).sum())
assert len(loops)==support['loops']==ann['group_loops']==gene['final_group_loops']==release['groupLoops']
assert support['supporting_associations']==release['supportingAssociations']==gene['own_evidence_associations']
contract=dict(maps=len(manifest),backgrounds=release['cellTypes'],loops=support['loops'],coord_pairs=ann['unique_coordinate_pairs'],
              support=support['supporting_associations'],Independent=support['strict_class_counts']['Independent'],Rescued=support['strict_class_counts']['Rescued'],
              group_membership=support['group_membership_rows'],pixel_rows_primary=pixels,genes=gene['all_gencode_genes'],
              promoter_ccre_rows=ann['promoter_ccre_link_rows'],gene_ccre_pairs=gene['gene_ccre_pairs'])
assert contract['maps']==155 and contract['backgrounds']==44 # merge_backgrounds.py merges the 44 source labels to 42 after the import
(val/'import_expect.json').write_text(json.dumps(contract,indent=2)+'\n'); print(json.dumps(contract,indent=2))
