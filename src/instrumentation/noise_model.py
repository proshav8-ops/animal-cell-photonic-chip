"""Instrument noise and wavelength tracking models."""

from __future__ import annotations

import numpy as np


def add_measurement_noise(
    wavelength_nm: np.ndarray,
    resolution_pm: float = 1.0,
    drift_pm_per_hour: float = 0.5,
    time_hours: np.ndarray | None = None,
    seed: int | None = 42,
) -> np.ndarray:
    """Add Gaussian readout noise and slow thermal drift."""
    rng = np.random.default_rng(seed)
    wl = np.asarray(wavelength_nm, dtype=float).copy()
    wl += rng.normal(0.0, resolution_pm * 1e-3, size=wl.shape)
    if time_hours is not None and drift_pm_per_hour != 0:
        wl += drift_pm_per_hour * 1e-3 * np.asarray(time_hours, dtype=float)
    return wl


def estimate_lod_from_noise(
    noise_pm: float,
    sensitivity_nm_per_RIU: float,
    sigma: float = 3.0,
) -> float:
    return sigma * noise_pm * 1e-3 / sensitivity_nm_per_RIU
