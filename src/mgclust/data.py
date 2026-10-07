"""Load the processed datasets written by R/01_build_dataset.R."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "data" / "processed"


def load(disease_set: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (abundance, metadata) for 'crc' or 'ibd', aligned on sample_id.

    abundance: samples x species relative abundance (MetaPhlAn 3, percent scale).
    """
    prefix = disease_set.lower()
    meta = pd.read_csv(PROCESSED / f"{prefix}_metadata.csv").set_index("sample_id")
    ab = pd.read_csv(PROCESSED / f"{prefix}_abundance.csv.gz").set_index("sample_id")
    ab = ab.loc[meta.index]
    return ab, meta
