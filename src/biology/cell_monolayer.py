"""Mammalian cell monolayer refractive index dynamics on a waveguide."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


def monolayer_ri_during_culture(
    time_hours: np.ndarray,
    confluence_time_hours: float = 48.0,
    n_water: float = 1.318,
    n_cell_cytoplasm: float = 1.375,
    max_coverage_fraction: float = 0.85,
) -> np.ndarray:
    """Effective cladding RI as epithelial monolayer forms (16HBE-like).

    Uses a logistic coverage model; RI is volume-averaged between water
    and cytoplasm (Barer compartment values).
    """
    t = np.asarray(time_hours, dtype=float)
    coverage = max_coverage_fraction / (1.0 + np.exp(-(t - confluence_time_hours / 2.0) / (confluence_time_hours / 8.0)))
    return n_water + coverage * (n_cell_cytoplasm - n_water)


def load_hela_compartment_ri() -> dict:
    with open(DATA_ROOT / "biology" / "cell_refractive_index.json", encoding="utf-8") as f:
        data = json.load(f)
    return data["HeLa"]["compartments_RIU"]
