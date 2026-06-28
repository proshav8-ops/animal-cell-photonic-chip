"""Microring resonator transfer function and bulk RI sensitivity.

Resonance model: Lorentzian dip in bus-waveguide transmission (critical
coupling approximation). Parameters are anchored to published SiN devices:

- Bryan et al., ACS Sensors 2023: 179.7 +/- 36 nm/RIU (bulk, sucrose)
- Butko et al., Appl. Sci. 2024: 112.5 nm/RIU experimental
- Cognetti et al., Lab Chip 2023: ~105 nm/RIU (functionalized tissue chip)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np


@dataclass(frozen=True)
class RingResonatorParams:
    """Geometry and operating point for a SiN microring biosensor."""

    wavelength_nm: float = 1550.0
    n_eff: float = 1.72
    n_group: float = 1.85
    ring_radius_um: float = 60.0
    Q_factor: float = 1.71e4
    bulk_sensitivity_nm_per_RIU: float = 112.5
    n_clad: float = 1.318
    literature_anchor: Literal["butko2024", "bryan2023", "cognetti2023"] = "butko2024"

    @classmethod
    def from_literature(cls, anchor: Literal["butko2024", "bryan2023", "cognetti2023"]) -> RingResonatorParams:
        presets = {
            "butko2024": cls(
                bulk_sensitivity_nm_per_RIU=112.5,
                Q_factor=1.7154e4,
                literature_anchor="butko2024",
            ),
            "bryan2023": cls(
                bulk_sensitivity_nm_per_RIU=179.7,
                Q_factor=2.4e4,
                n_clad=1.32,
                literature_anchor="bryan2023",
            ),
            "cognetti2023": cls(
                bulk_sensitivity_nm_per_RIU=105.0,
                Q_factor=1.0e4,
                literature_anchor="cognetti2023",
            ),
        }
        return presets[anchor]


class RingResonator:
    """Lorentzian ring resonance for transmission spectra and RI tracking."""

    def __init__(self, params: RingResonatorParams | None = None) -> None:
        self.params = params or RingResonatorParams()

    @property
    def resonance_wavelength_nm(self) -> float:
        """FSR-scale resonance (reference lambda0)."""
        p = self.params
        circumference_um = 2.0 * np.pi * p.ring_radius_um
        m = round(p.n_eff * circumference_um * 1e3 / p.wavelength_nm)
        path_nm = circumference_um * 1e3
        return p.n_eff * path_nm / m

    @property
    def fsr_nm(self) -> float:
        p = self.params
        circumference_m = 2.0 * np.pi * p.ring_radius_um * 1e-6
        return p.wavelength_nm**2 / (p.n_group * circumference_m * 1e9)

    @property
    def linewidth_nm(self) -> float:
        return self.resonance_wavelength_nm / self.params.Q_factor

    def resonance_shift_nm(self, delta_n: float) -> float:
        """Bulk RI shift: Δλ = S * Δn (linear regime)."""
        return self.params.bulk_sensitivity_nm_per_RIU * delta_n

    def transmission(self, wavelength_nm: np.ndarray, lambda0_nm: float | None = None) -> np.ndarray:
        """Normalized transmission spectrum (Lorentzian notch)."""
        lambda0 = lambda0_nm if lambda0_nm is not None else self.resonance_wavelength_nm
        gamma = self.linewidth_nm / 2.0
        wl = np.asarray(wavelength_nm, dtype=float)
        return 1.0 - 1.0 / (1.0 + ((wl - lambda0) / gamma) ** 2)

    def track_resonance(
        self,
        n_series: np.ndarray,
        lambda0_ref_nm: float | None = None,
    ) -> np.ndarray:
        """Map a time series of cladding RI to resonance wavelength (nm)."""
        lambda0 = lambda0_ref_nm if lambda0_ref_nm is not None else self.resonance_wavelength_nm
        n = np.asarray(n_series, dtype=float)
        n_ref = n[0]
        return lambda0 + self.resonance_shift_nm(n - n_ref)

    def limit_of_detection_RIU(self, wavelength_resolution_pm: float = 1.0) -> float:
        """LOD from wavelength resolution and bulk sensitivity (3-sigma rule)."""
        delta_lambda_nm = 3.0 * wavelength_resolution_pm * 1e-3
        return delta_lambda_nm / self.params.bulk_sensitivity_nm_per_RIU
