"""Canonical paths for the flavonoid dataset."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")

RAW = os.path.join(DATA, "raw")
ENTRIES = os.path.join(RAW, "entries.json")
COMPONENTS = os.path.join(RAW, "components.json")
SEQUENCES = os.path.join(RAW, "sequences.json")
CCD = os.path.join(RAW, "ccd")
CCD_NAMES = os.path.join(CCD, "names.json")
STRUCTURES = os.path.join(RAW, "structures")

VALIDATION = os.path.join(DATA, "validation")
LIGAND_VALIDATION = os.path.join(VALIDATION, "ligand_instances.json")
ENTRY_VALIDATION = os.path.join(VALIDATION, "entries.json")

SPLITS = os.path.join(DATA, "splits")
ALL_XRAY = os.path.join(SPLITS, "all_xray.json")
MONOMER = os.path.join(SPLITS, "monomer.json")
BENCHMARK = os.path.join(SPLITS, "benchmark.json")
BENCHMARK_STRICT = os.path.join(SPLITS, "benchmark_strict.json")

SEQ_DIR = os.path.join(DATA, "sequences")

ANALYSIS = os.path.join(DATA, "analysis")

MSA = os.path.join(DATA, "msa")

RESOLUTION_MAX = 2.5
RSCC_MIN = 0.8
OCCUPANCY_MIN = 0.8


def xray_filtered(rows):
    """Step 1: X-ray, resolution cutoff, flavonoid ligand present."""
    return [r for r in rows
            if r["method"] == "X-ray" and r["res"] and r["res"] <= RESOLUTION_MAX
            and r["flav_ligs"]]


def ensure_dirs():
    for d in (RAW, CCD, STRUCTURES, VALIDATION, SPLITS, SEQ_DIR, ANALYSIS):
        os.makedirs(d, exist_ok=True)
