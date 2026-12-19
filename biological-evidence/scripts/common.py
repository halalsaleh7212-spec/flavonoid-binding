"""Shared constants and paths for the disease-evidence analysis.

Every threshold used in the report is defined here, once.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RET = ROOT / "data" / "retrieved"      # frozen outputs of the database queries
INP = ROOT / "data" / "inputs"         # the benchmark's per-complex results (from the structure-prediction side)
OUT = ROOT / "results"                 # everything the scripts write
OUT.mkdir(exist_ok=True)

# ---- tier rule (our own cutoffs, chosen by us, not validated) -------------------------
OT_MIN = 0.30            # overall Open Targets association score for a cancer-related disease
NONLIT_MIN = 0.30        # score of non-text-mining evidence behind that same association
AFFINITY_MAX_NM = 100_000  # a measured natural flavonoid at <= 100 uM (BindingDB or ChEMBL)

# Open Targets data types counted as "evidence beyond text mining"
NONLIT = ["genetic_association", "somatic_mutation", "clinical", "genetic_literature", "affected_pathway"]

# ---- KEGG ------------------------------------------------------------------------------
# "cancer core" = KEGG human cancer-related pathways hsa05200-hsa05235, minus the three
# chemical-carcinogenesis maps, which describe toxicology rather than tumour biology.
CHEM_CARCINOGENESIS = {"05204", "05207", "05208"}
CANCER_CORE = {f"{i:05d}" for i in range(5200, 5236)} - CHEM_CARCINOGENESIS

# ---- structure-prediction side ---------------------------------------------------------
MODELS = ["Boltz-2", "Chai-1", "Protenix", "Harmony (ESMFold, known pocket)"]
SUCCESS_RMSD_A = 2.0     # a complex is a success if the best of 25 poses is under 2 A
COMPLEX_KEY = ["pdb_id", "uniprot", "ligand_ccd"]
