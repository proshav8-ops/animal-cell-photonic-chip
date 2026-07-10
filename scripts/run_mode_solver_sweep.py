#!/usr/bin/env python3
"""Run the EIM mode solver sweep, compare to literature anchors and to the
old linear placeholder, and write outputs/mode_solver_sweep.csv +
outputs/mode_solver_validation.json.

Replaces the "placeholder n_eff shift ~0.4 * delta_n" comment path in
src/physics/foundry_design.py::export_comsol_sweep_template with a real
electromagnetic solve.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.physics.mode_solver import (
    bulk_sensitivity_sweep,
    fit_bulk_sensitivity_nm_per_riu,
    check_single_mode,
)

LITERATURE_ANCHORS = {
    "bryan2023_ACS_Sensors": 179.7,     # same 220nm x 1.5um SiN geometry
    "butko2024_Appl_Sci": 112.5,        # experimental ring resonator
    "cognetti2023_LabChip": 105.0,      # functionalized tissue-chip device
}


def old_placeholder_lambda(n_clad: float, n_clad_ref: float = 1.318,
                            n_eff_ref: float = 1.72, slope: float = 0.35,
                            R_um: float = 60.0, wavelength_nm: float = 1550.0,
                            pin_mode_order: bool = False) -> float:
    """Reproduce the exact placeholder formula previously in
    foundry_design.py so the comparison is apples-to-apples.

    pin_mode_order=False reproduces the ORIGINAL bug: the ring mode
    integer m is re-rounded at every call, which can flip between
    adjacent sweep points and inject a spurious ~1 FSR jump.
    pin_mode_order=True shows what the same linear n_eff model gives once
    that mode-order bug is fixed (m resolved once, held fixed) -- this
    isolates "the linear model is a rough approximation" (expected) from
    "the sweep math has a sign-flipping bug" (a real defect this work
    found and fixed in mode_solver.py's bulk_sensitivity_sweep).
    """
    dn = n_clad - n_clad_ref
    n_eff_est = n_eff_ref + slope * dn
    L_nm = 2 * np.pi * R_um * 1000.0
    if pin_mode_order:
        m = round(n_eff_ref * L_nm / wavelength_nm)
    else:
        m = round(n_eff_est * L_nm / wavelength_nm)
    return n_eff_est * L_nm / m


def main() -> None:
    n_clad_values = [1.318, 1.320, 1.322, 1.324, 1.326]
    results = bulk_sensitivity_sweep(n_clad_values)
    S_eim = fit_bulk_sensitivity_nm_per_riu(results)

    old_lams_buggy = [old_placeholder_lambda(n, pin_mode_order=False) for n in n_clad_values]
    old_lams_fixed = [old_placeholder_lambda(n, pin_mode_order=True) for n in n_clad_values]
    S_old = float(np.polyfit(n_clad_values, old_lams_buggy, 1)[0])
    S_old_fixed = float(np.polyfit(n_clad_values, old_lams_fixed, 1)[0])

    single_mode_ok = check_single_mode(220.0, 1.98, 1.444, 1.318, 1550.0)

    out_dir = ROOT / "outputs"
    out_dir.mkdir(exist_ok=True)

    csv_path = out_dir / "mode_solver_sweep.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["n_clad", "n_vertical", "n_eff_2d", "gamma_fluid",
                    "mode_order", "resonance_wavelength_nm", "n_group"])
        for r in results:
            w.writerow([r.n_clad, f"{r.n_vertical:.6f}", f"{r.n_eff_2d:.6f}",
                        f"{r.gamma_fluid:.5f}", r.mode_order,
                        f"{r.resonance_wavelength_nm:.4f}", f"{r.n_group:.5f}"])

    pct_err = {name: 100 * abs(S_eim - val) / val for name, val in LITERATURE_ANCHORS.items()}

    report = {
        "S_bulk_EIM_nm_per_RIU": round(S_eim, 2),
        "S_bulk_old_placeholder_buggy_nm_per_RIU": round(S_old, 2),
        "S_bulk_old_placeholder_mode_order_fixed_nm_per_RIU": round(S_old_fixed, 2),
        "literature_anchors_nm_per_RIU": LITERATURE_ANCHORS,
        "percent_error_EIM_vs_literature": {k: round(v, 1) for k, v in pct_err.items()},
        "vertical_single_mode_confirmed": single_mode_ok,
        "bug_found": (
            "The original export_comsol_sweep_template() pattern re-rounds "
            "the ring mode integer m at every sweep point. Because N_eff "
            "changes by only ~1e-4 across a realistic bulk-RI sweep, that "
            "rounding flips m between adjacent points and injects a "
            "spurious ~1 FSR jump -- large enough to flip the sign of the "
            "fitted S_bulk (compare S_bulk_old_placeholder_buggy against "
            "...mode_order_fixed above). Fixed in mode_solver.py by "
            "resolving m once and holding it fixed across the sweep "
            "(ring_mode_order parameter)."
        ),
        "note": (
            "EIM = closed-form Effective Index Method solve of the SiN "
            "strip waveguide (this repo). Old placeholder = previous "
            "linear guess n_eff = 1.72 + 0.35*dn. Both should be "
            "cross-checked against the full-vectorial FEM result from "
            "comsol/build_and_sweep_model.py before trusting either for a "
            "fabrication decision."
        ),
    }
    json_path = out_dir / "mode_solver_validation.json"
    json_path.write_text(json.dumps(report, indent=2))

    print("=== EIM mode-solver sweep ===")
    for r in results:
        print(f"  n_clad={r.n_clad:.3f}  N_eff={r.n_eff_2d:.5f}  "
              f"Gamma_fluid={r.gamma_fluid:.4f}  lambda_res={r.resonance_wavelength_nm:.3f} nm")
    print(f"\nS_bulk (EIM, this work):                      {S_eim:.2f} nm/RIU")
    print(f"S_bulk (old placeholder, AS-COMMITTED, buggy):  {S_old:.2f} nm/RIU  <- mode-order bug")
    print(f"S_bulk (old placeholder, mode order pinned):    {S_old_fixed:.2f} nm/RIU")
    print("\nLiterature anchors:")
    for k, v in LITERATURE_ANCHORS.items():
        print(f"  {k}: {v} nm/RIU  (EIM error: {pct_err[k]:.1f}%)")
    print(f"\nVertical single-mode confirmed: {single_mode_ok}")
    print(f"\nWrote {csv_path}")
    print(f"Wrote {json_path}")


if __name__ == "__main__":
    main()
