#!/usr/bin/env python3
"""Print the files of the annotation sources in config.json, one `URL <tab> destination` per line.

list_sources.py main      files with a fixed URL
list_sources.py eqtl      files listed in the dataset table of the eQTL Catalogue
list_sources.py sedb      files listed in the sample table of SEdb
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # database/
import settings  # noqa: E402

name = sys.argv[1]
if name == "main":
    # The cCRE registry is downloaded and checked by annotation/prepare_references.py.
    rows = [(entry["url"], settings.source_path(key)) for key, entry in settings.SOURCES.items() if key != "ccre"]
else:
    rows = [(url, path) for _, path, url in settings.source_datasets(name)]
for url, path in rows:
    print(url, path, sep="\t")
