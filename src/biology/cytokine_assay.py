"""Cytokine assay models anchored to Cognetti et al. 2023 tissue chip."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from src.chemistry.protein_solution import cytokine_surface_binding_delta_n
from src.physics.ring_resonator import RingResonator, RingResonatorParams

DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


def load_cognetti_spec() -> dict:
    with open(DATA_ROOT / "materials" / "cognetti_device_spec.json", encoding="utf-8") as f:
        return json.load(f)


def lod_ng_per_mL(cytokine: str) -> float:
    spec = load_cognetti_spec()
    lod = spec["limits_of_detection_ng_per_mL"]
    key = cytokine.replace("-", "").lower()
    mapping = {"il1beta": "IL-1beta", "il6": "IL-6"}
    name = mapping.get(key, cytokine)
    if name not in lod:
        raise KeyError(f"No LOD for {cytokine}; available: {list(lod)}")
    return float(lod[name])


def calibration_curve_wavelength_shift(
    concentrations_ng_per_mL: np.ndarray,
    cytokine: str = "IL-6",
    ring: RingResonator | None = None,
) -> np.ndarray:
    """Map analyte concentration to resonance shift using surface binding model."""
    spec = load_cognetti_spec()
    ab = spec["photonic_sensor"]["functionalization"]["antibodies"]
    key = "IL-6" if cytokine.upper().replace("Β", "B") in ("IL6", "IL-6") else cytokine
    mw = ab[key]["MW_kDa"]
    ring = ring or RingResonator(RingResonatorParams.from_literature("cognetti2023"))
    c = np.asarray(concentrations_ng_per_mL, dtype=float)
    delta_n = np.array([cytokine_surface_binding_delta_n(x, mw) for x in c])
    return ring.resonance_shift_nm(delta_n)


def lps_secretion_profile(
    time_hours: np.ndarray,
    onset_hours: float = 2.0,
    peak_rate_ng_per_mL_per_h: float = 50.0,
    cytokine: str = "IL-6",
) -> np.ndarray:
    """Phenomenological LPS-stimulated secretion (16HBE, Cognetti-style)."""
    t = np.asarray(time_hours, dtype=float)
    rate = peak_rate_ng_per_mL_per_h * (1.0 / (1.0 + np.exp(-(t - onset_hours) / 0.5)))
    # scale so peak is above LOD
    lod = lod_ng_per_mL(cytokine)
    scale = max(1.0, 3.0 * lod / max(rate.max(), 1e-9))
    return rate * scale
