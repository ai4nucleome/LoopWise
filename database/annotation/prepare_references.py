#!/usr/bin/env python3
"""Pin the standard ENCODE Registry V4 GRCh38 cCRE BED3+3 file."""
import hashlib
import json
import os
from pathlib import Path
import urllib.request
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import paths  # noqa: E402

HERE = Path(__file__).resolve().parent
REFERENCES = paths.REFERENCES
URL = 'https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed'
EXPECTED_BYTES = 129083055
EXPECTED_COUNTS = {'PLS': 47532, 'pELS': 249464, 'dELS': 1469205,
                   'CA-CTCF': 126034, 'CA-H3K4me3': 79246, 'CA-TF': 26102,
                   'CA': 245985, 'TF': 105286}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    REFERENCES.mkdir(parents=True, exist_ok=True)
    target = REFERENCES / 'ENCODE_Registry_V4_GRCh38_cCREs.bed'
    receipt_path = REFERENCES / 'ENCODE_Registry_V4_GRCh38_cCREs.source.json'
    if target.exists() and target.stat().st_size != EXPECTED_BYTES:
        raise RuntimeError('Existing cCRE source has an unexpected size; refusing to overwrite it.')
    headers = {}
    if not target.exists():
        partial = target.with_suffix('.bed.partial')
        print('Downloading standard GRCh38 Registry V4 (not the multimapper set)', flush=True)
        request = urllib.request.Request(URL, headers={'User-Agent': 'LoopWise-annotation/1.0'})
        with urllib.request.urlopen(request, timeout=120) as response, open(partial, 'wb') as out:
            headers = dict(response.headers)
            while True:
                block = response.read(4 * 1024 * 1024)
                if not block:
                    break
                out.write(block)
        if partial.stat().st_size != EXPECTED_BYTES:
            raise RuntimeError('Incomplete download; .partial retained for inspection.')
        os.replace(partial, target)
    counts = {}
    with target.open() as stream:
        for line in stream:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 6 or not fields[4].startswith('EH38E'):
                raise ValueError('Expected BED3+3 with cCRE accession in field 5, not BED6.')
            counts[fields[5]] = counts.get(fields[5], 0) + 1
    if counts != EXPECTED_COUNTS:
        raise RuntimeError(f'Registry V4 class census mismatch: {counts}')
    digest = sha256(target)
    if receipt_path.exists():
        old = json.loads(receipt_path.read_text())
        if old['sha256'] != digest:
            raise RuntimeError('Pinned cCRE checksum changed. Do not mix annotation versions.')
        receipt = old
    else:
        receipt = {
            'resource': 'ENCODE Registry of cCREs', 'version': 'Registry V4',
            'assembly': 'GRCh38', 'variant': 'standard full-genome, not multimapper',
            'url': URL, 'official_downloads': 'https://screen.wenglab.org/downloads',
            'classification_code': 'https://github.com/weng-lab/ENCODE-cCREs/tree/master/Version-4',
            'fields': ['chrom', 'start', 'end', 'source_anchor_id', 'ccre_id', 'native_class'],
            'coordinate_system': '0-based half-open', 'bytes': target.stat().st_size,
            'sha256': digest, 'class_counts_all_contigs': counts,
            'http_headers_at_download': headers,
            'note': 'HTTP mtime is not a release date; ETag is not treated as MD5. '
                    'Native classes used GENCODE 40; our GENCODE v49 overlap does not reclassify them.'
        }
        receipt_path.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'rows': sum(counts.values()), 'sha256': digest, 'path': str(target)}), flush=True)


if __name__ == '__main__':
    main()
