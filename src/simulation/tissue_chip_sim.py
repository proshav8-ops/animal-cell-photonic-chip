"""End-to-end tissue-chip photonic simulation scenarios."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from src.biology.cell_monolayer import monolayer_ri_during_culture
from src.biology.cytokine_assay import calibration_curve_wavelength_shift, lps_secretion_profile
from src.instrumentation.noise_model import add_measurement_noise
from src.materials.ri_database import load_sucrose_calibration, sucrose_ri_at_20C
from src.physics.ring_resonator import RingResonator, RingResonatorParams


@dataclass
class SimulationResult:
    time_hours: np.ndarray
    refractive_index: np.ndarray
    resonance_wavelength_nm: np.ndarray
    resonance_wavelength_noisy_nm: np.ndarray
    metadata: dict


def simulate_bulk_sucrose_calibration(
    anchor: str = "bryan2023",
    seed: int = 0,
) -> dict:
    """Reproduce bulk calibration: sucrose RI vs resonance shift."""
    ring = RingResonator(RingResonatorParams.from_literature(anchor))  # type: ignore[arg-type]
    df = load_sucrose_calibration()
    n0 = sucrose_ri_at_20C(0.0)
    shifts = []
    for _, row in df.iterrows():
        dn = row["refractive_index_nD20"] - n0
        shifts.append(ring.resonance_shift_nm(dn))
    return {
        "concentration_wt_percent": df["concentration_wt_percent"].tolist(),
        "refractive_index": df["refractive_index_nD20"].tolist(),
        "resonance_shift_nm": shifts,
        "sensitivity_nm_per_RIU": ring.params.bulk_sensitivity_nm_per_RIU,
        "anchor": anchor,
    }


def simulate_barrier_formation(
    duration_hours: float = 72.0,
    dt_hours: float = 0.5,
    seed: int = 1,
) -> SimulationResult:
    """16HBE monolayer formation over a microring (bulk RI shift)."""
    t = np.arange(0.0, duration_hours + dt_hours, dt_hours)
    n = monolayer_ri_during_culture(t)
    ring = RingResonator(RingResonatorParams.from_literature("cognetti2023"))
    lambda_track = ring.track_resonance(n)
    lambda_noisy = add_measurement_noise(lambda_track, time_hours=t, seed=seed)
    return SimulationResult(
        time_hours=t,
        refractive_index=n,
        resonance_wavelength_nm=lambda_track,
        resonance_wavelength_noisy_nm=lambda_noisy,
        metadata={"scenario": "barrier_formation", "cell_line": "16HBE"},
    )


def simulate_lps_cytokine_response(
    duration_hours: float = 12.0,
    dt_minutes: float = 19.0 / 60.0,
    cytokine: str = "IL-6",
    seed: int = 2,
) -> SimulationResult:
    """LPS stimulation with Cognetti sampling interval (~19 s)."""
    dt_h = dt_minutes / 60.0
    t = np.arange(0.0, duration_hours + dt_h, dt_h)
    secretion = lps_secretion_profile(t, cytokine=cytokine)
    delta_lambda = calibration_curve_wavelength_shift(secretion, cytokine=cytokine)
    ring = RingResonator(RingResonatorParams.from_literature("cognetti2023"))
    lambda0 = ring.resonance_wavelength_nm
    lambda_track = lambda0 + delta_lambda
    lambda_noisy = add_measurement_noise(lambda_track, time_hours=t, seed=seed)
    return SimulationResult(
        time_hours=t,
        refractive_index=secretion,
        resonance_wavelength_nm=lambda_track,
        resonance_wavelength_noisy_nm=lambda_noisy,
        metadata={"scenario": "lps_cytokine", "cytokine": cytokine},
    )
