"""Evanescent field penetration and fluid overlap estimates.

Uses the standard slab-waveguide decay constant for order-of-magnitude
design. For foundry-specific modes, export effective indices from COMSOL
or Lumerical and pass them to RingResonatorParams.
"""

from __future__ import annotations

import math


def evanescent_decay_length(
    wavelength_m: float,
    n_eff: float,
    n_clad: float,
) -> float:
    """1/e decay length (m) of evanescent tail into cladding/analyte.

    kappa = (2*pi/lambda) * sqrt(n_eff^2 - n_clad^2)
    decay length = 1 / kappa
    """
    if n_eff <= n_clad:
        raise ValueError(f"n_eff ({n_eff}) must exceed n_clad ({n_clad})")
    kappa = (2.0 * math.pi / wavelength_m) * math.sqrt(n_eff**2 - n_clad**2)
    return 1.0 / kappa


def fluid_overlap_factor(
    decay_length_m: float,
    penetration_depth_m: float,
) -> float:
    """Fraction of evanescent power sampled within penetration_depth.

    Gamma ~ 1 - exp(-2 * z / L_decay) for a semi-infinite analyte.
    """
    if decay_length_m <= 0 or penetration_depth_m < 0:
        raise ValueError("decay_length_m > 0 and penetration_depth_m >= 0 required")
    return 1.0 - math.exp(-2.0 * penetration_depth_m / decay_length_m)
