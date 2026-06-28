"""Literature-backed refractive index database."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


def load_refractive_indices() -> dict:
    with open(DATA_ROOT / "materials" / "refractive_indices.json", encoding="utf-8") as f:
        return json.load(f)


def load_sucrose_calibration() -> pd.DataFrame:
  path = DATA_ROOT / "materials" / "sucrose_calibration_icumsa.csv"
  return pd.read_csv(path)


def sucrose_ri_at_20C(concentration_wt_percent: float) -> float:
    """Interpolate ICUMSA sucrose RI (589 nm, 20 C)."""
    df = load_sucrose_calibration()
    return float(np.interp(concentration_wt_percent, df["concentration_wt_percent"], df["refractive_index_nD20"]))


def load_device_spec(name: str) -> dict:
    files = {
        "cognetti": "cognetti_device_spec.json",
        "bryan": "bryan_acs_sensors_spec.json",
    }
    if name not in files:
        raise KeyError(f"Unknown spec '{name}'; choose from {list(files)}")
    with open(DATA_ROOT / "materials" / files[name], encoding="utf-8") as f:
        return json.load(f)
