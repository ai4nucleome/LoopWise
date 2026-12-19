"""Input and output locations used by the database build.

Every location can be overridden with an environment variable. By default, downloaded
references and intermediate files are written under ``<repository>/work`` and the
pipeline run is read from ``<repository>/pipeline/runs/production``. The other settings are
read by ``settings.py``.
"""
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
METADATA = Path(os.environ.get("LOOPWISE_METADATA_DIR") or REPO / "metadata").resolve()

WORK = Path(os.environ.get("LOOPWISE_WORK", REPO / "work"))
RAW = Path(os.environ.get("LOOPWISE_RAW_ANNOTATIONS", WORK / "raw_annotations"))
REFERENCES = Path(os.environ.get("LOOPWISE_REFERENCES", WORK / "references"))
PROCESSED = Path(os.environ.get("LOOPWISE_PROCESSED", WORK / "processed"))
ANNOT = Path(os.environ.get("LOOPWISE_ANNOT_DIR", WORK / "annotations"))
DERIVED = Path(os.environ.get("LOOPWISE_DERIVED_DIR", WORK / "derived"))
VALIDATION = Path(os.environ.get("LOOPWISE_VALIDATION_DIR", WORK / "validation"))
RELEASE_ROOT = Path(os.environ.get("LOOPWISE_RELEASE_ROOT", WORK / "release"))
CTCF_WORK = Path(os.environ.get("LOOPWISE_CTCF_WORK", PROCESSED / "ctcf"))

# Finished pipeline run (pipeline/run_pipeline.sh --full) and its Independent/Rescued table (stage 9).
RUN = Path(os.environ.get("LOOPWISE_RUN", REPO / "pipeline/runs/production"))
SUPPORT_CLASSES = Path(os.environ.get("LOOPWISE_SUPPORT_CLASSES", RUN / "support/support_classes.tsv.gz"))
# Loops, maps and genes of the run in the form read by the annotation scripts.
CATALOG = ANNOT / "catalog"
EXPECTED = Path(os.environ.get("LOOPWISE_EXPECTED", PROCESSED / "expected_5kb.h5"))

DSN = os.environ.get("LOOPWISE_DSN", "dbname=loopwise")
CONFIG = Path(os.environ.get("LOOPWISE_DB_CONFIG", Path(__file__).resolve().parent / "config.json"))

# Use the reference tables or a separate directory with the same filenames.
HIC_MAPS = METADATA / "hic_maps.tsv"
SAMPLES = METADATA / "samples.tsv"
EXTERNAL_MATCHES = METADATA / "external_matches.tsv"
SCHEMA_SQL = Path(__file__).resolve().parent / "db" / "schema_core.sql"


def executable(name: str, variable: str) -> str:
    """Path of an external tool: the environment variable if set, else the one on PATH."""
    value = os.environ.get(variable)
    if value:
        return value
    for directory in [str(Path(sys.executable).parent), *os.environ.get("PATH", "").split(os.pathsep)]:
        candidate = Path(directory) / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    raise FileNotFoundError(f"{name} not found; install it or set {variable}")
