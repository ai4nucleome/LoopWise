#!/usr/bin/env python3
"""Download the ENCODE cCRE registry named in config.json and check its SHA-256 and columns."""
import collections
import hashlib
import json
import os
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import settings  # noqa: E402

SOURCE = settings.SOURCES['ccre']
TARGET = settings.source_path('ccre')
RECEIPT = TARGET.with_suffix('.source.json')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    TARGET.parent.mkdir(parents=True, exist_ok=True)
    path = TARGET
    if not TARGET.exists():
        path = TARGET.with_suffix('.bed.partial')
        print('Downloading ' + SOURCE['url'], flush=True)
        request = urllib.request.Request(SOURCE['url'], headers={'User-Agent': 'LoopWise-annotation/1.0'})
        with urllib.request.urlopen(request, timeout=120) as response, open(path, 'wb') as out:
            while block := response.read(4 * 1024 * 1024):
                out.write(block)
    digest = sha256(path)
    if digest != SOURCE['sha256']:
        raise RuntimeError(f'{path} has SHA-256 {digest}, but config.json lists ' + SOURCE['sha256'])
    if path != TARGET:
        os.replace(path, TARGET)
    counts = collections.Counter()
    with TARGET.open() as stream:
        for line in stream:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 6 or not fields[4].startswith('EH38E'):
                raise ValueError('Expected BED3+3 with the cCRE accession in column 5')
            counts[fields[5]] += 1
    receipt = {
        'resource': SOURCE['name'], 'version': SOURCE['version'], 'url': SOURCE['url'],
        'fields': ['chrom', 'start', 'end', 'source_anchor_id', 'ccre_id', 'native_class'],
        'coordinate_system': '0-based half-open', 'bytes': TARGET.stat().st_size, 'sha256': digest,
        'class_counts_all_contigs': dict(counts)}
    RECEIPT.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'rows': sum(counts.values()), 'sha256': digest, 'path': str(TARGET)}), flush=True)


if __name__ == '__main__':
    main()
