"""Barer protein-solution refractive index model."""

from __future__ import annotations

import json
from pathlib import Path

DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


def protein_solution_ri(
    protein_concentration_g_per_dL: float,
    n_solvent: float = 1.333,
    alpha_per_g_per_dL: float | None = None,
) -> float:
    """n = n0 + alpha * C  (Barer & Joseph 1954).

    alpha is 0.00185 RIU per g/dL (0.185 mL/g applied to g/mL:
    1 g/dL = 0.01 g/mL -> dn = 0.185 * 0.01 = 0.00185).
    """
    if alpha_per_g_per_dL is None:
        with open(DATA_ROOT / "materials" / "refractive_indices.json", encoding="utf-8") as f:
            alpha_per_g_per_dL = json.load(f)["protein_ri_increment"]["alpha_per_percent_w_w"]
    return n_solvent + alpha_per_g_per_dL * protein_concentration_g_per_dL


def cytokine_surface_binding_delta_n(
    concentration_ng_per_mL: float,
    mw_kDa: float,
    effective_layer_thickness_nm: float = 3.0,
    dn_dc_per_g_per_dL: float = 0.00185,
) -> float:
    """Order-of-magnitude surface RI change from protein adsorption.

    Converts mass concentration to an effective surface density and maps
    to delta-n via Barer increment. Calibrate against antibody pairs
    (capture minus isotype control) per Cognetti et al. 2023.
    """
    if concentration_ng_per_mL <= 0:
        return 0.0
    conc_g_per_mL = concentration_ng_per_mL * 1e-9
    # surface density ~ conc * penetration depth
    thickness_cm = effective_layer_thickness_nm * 1e-7
    surface_g_per_cm2 = conc_g_per_mL * thickness_cm
    # map to effective bulk-like RI increment (heuristic)
    effective_g_per_dL = surface_g_per_cm2 * 1e3
    return dn_dc_per_g_per_dL * effective_g_per_dL
