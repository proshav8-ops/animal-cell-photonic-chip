"""Fickian diffusion of secreted analytes to the basal photonic channel."""

from __future__ import annotations

import numpy as np


def concentration_at_sensor(
    time_s: np.ndarray,
    secretion_rate_ng_per_mL_per_s: float,
    diffusion_coeff_m2_per_s: float = 3e-10,
    distance_m: float = 50e-6,
    volume_basal_L: float = 1e-6,
) -> np.ndarray:
    """Simplified 1D diffusion + well-mixed basal volume.

    D ~ 3e-10 m^2/s for IL-6 in aqueous media (order of magnitude).
    distance_m: apical-to-basal path (pore membrane or gap).
    """
    t = np.asarray(time_s, dtype=float)
    t = np.maximum(t, 0.0)
    # erfc solution for semi-infinite source approximation
    arg = distance_m / (2.0 * np.sqrt(np.maximum(diffusion_coeff_m2_per_s * t, 1e-30)))
    flux_factor = np.erfc(arg)
    # scale by secretion and mixing volume
    c = secretion_rate_ng_per_mL_per_s * t * flux_factor / max(volume_basal_L, 1e-12)
    return np.maximum(c, 0.0)
