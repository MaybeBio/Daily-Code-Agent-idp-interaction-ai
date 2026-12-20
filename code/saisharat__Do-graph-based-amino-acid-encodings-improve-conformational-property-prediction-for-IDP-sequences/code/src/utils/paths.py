
from pathlib import Path

PROJECT_ROOT = Path("/content/drive/MyDrive/Research_Objectives/ResObj2")

NOTEBOOKS_DIR = PROJECT_ROOT / "notebooks"
SRC_DIR = PROJECT_ROOT / "src"
CONFIG_DIR = PROJECT_ROOT / "configs"

DATA_DIR = PROJECT_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
INTERIM_DATA_DIR = DATA_DIR / "interim"
PROCESSED_DATA_DIR = DATA_DIR / "processed"
EXTERNAL_DATA_DIR = DATA_DIR / "external"

OUTPUT_DIR = PROJECT_ROOT / "outputs"
CHECKPOINT_DIR = OUTPUT_DIR / "checkpoints"
PREDICTION_DIR = OUTPUT_DIR / "predictions"
FIGURE_DIR = OUTPUT_DIR / "figures"
TABLE_DIR = OUTPUT_DIR / "tables"
LOG_DIR = OUTPUT_DIR / "logs"
MANIFEST_DIR = OUTPUT_DIR / "manifests"

def ensure_project_dirs():
    dirs = [
        NOTEBOOKS_DIR,
        SRC_DIR,
        CONFIG_DIR,
        DATA_DIR,
        RAW_DATA_DIR,
        INTERIM_DATA_DIR,
        PROCESSED_DATA_DIR,
        EXTERNAL_DATA_DIR,
        OUTPUT_DIR,
        CHECKPOINT_DIR,
        PREDICTION_DIR,
        FIGURE_DIR,
        TABLE_DIR,
        LOG_DIR,
        MANIFEST_DIR,
    ]

    for d in dirs:
        d.mkdir(parents=True, exist_ok=True)

    return dirs
