"""Frozen constants for the baseline stream. Exploratory development data only."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCAL_DATA = ROOT / "local" / "data"
LOCAL_OUT = ROOT / "local" / "baseline"
STORE_DIR = LOCAL_OUT / "store"
RESULTS = ROOT / "results" / "baseline"
COHORT = ROOT / "results" / "data" / "cohort.csv"

PLAN = json.loads((ROOT / "config" / "plan.json").read_text(encoding="utf-8-sig"))
SEED = int(PLAN["seed"])            # 48317, locked primary seed
PANEL_SIZE = int(PLAN["panel_size"])  # 100
PILOT_ALPHA = float(PLAN["alpha"])    # 100
PILOT_SLIDES = list(PLAN["pilot"])    # 11 original slides, seven groups
EXTRA_SLIDE = PLAN["extra"]           # TENX70, standalone pilot check

# Study groups are cohort study_id values. Verified: 12 slides form 8 groups.
SMALL_SLIDES = ("MISC52", "ZEN38", "ZEN45")          # fewer than 400 spots
ILEUM_PAIR = ("MEND33", "MEND36")                    # same patient label, same study
# Healthy status taken from the HEST manifest disease_state column.
HEALTHY_STUDIES = ("BOW_ILEUM_BERGENSTRAHLE2022", "BOW_DEGRADED_MIRZAZADEH2023")

N_GENES = 17000
CHUNK_ROWS = 1500

FRACTION_COLS = [5, 6, 7, 8, 9, 19, 20, 21, 22, 23]   # ten predicted fractions, 35 and 150 um
COUNT_COLS = [0, 1, 2, 3, 4, 14, 15, 16, 17, 18]      # ten log1p class counts
DENSITY_COLS = [10, 24]                                # log1p total nuclei, 35 and 150 um
RADII_UM = (150.0, 300.0, 450.0)                       # neighbourhood smoothing radii

RFF_DIM = 64
RFF_LENGTHSCALES = (3.0, 10.0, 30.0)
LINEAR_ALPHAS = (10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7)
RFF_ALPHAS = (10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7)

# Comparator name -> (input feature block, is_nonlinear)
COMPARATORS = {
    "density": ("density", False),
    "fractions": ("fractions", False),
    "counts": ("counts", False),
    "all28": ("all28", False),
    "smooth": ("smooth", False),
    "combined": ("combined", False),
    "rff_fracdens": ("fracdens", True),
    "rff_combined": ("combined", True),
}
