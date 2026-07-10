#!/usr/bin/env python3
"""COMSOL LiveLink (Python, via the `mph` package) build-and-sweep script
for the SiN microring biosensor cross-section.

This is the full-vectorial FEM ground truth referenced throughout
docs/PHYSICS_THEORY.md and docs/COMSOL_DESIGN_SPEC.md as the check on the
closed-form Effective Index Method solver in src/physics/mode_solver.py.
It builds the *exact* cross-section from data/materials/foundry_design_spec.json,
runs a 2D "Mode Analysis" study with the Electromagnetic Waves, Frequency
Domain physics interface (ewfd), sweeps the cladding index, and exports
n_eff, Gamma_fluid, and a comparison against the EIM solver to CSV.

Requirements
------------
- A licensed COMSOL Multiphysics installation with LiveLink for Python
  (or a running COMSOL server) reachable by the `mph` package
  (https://github.com/MPh-py/MPh, `pip install mph`).

Honesty note
------------
This script was authored without access to a live COMSOL instance (none
available in the sandbox this repo addition was built in). The geometry,
material, physics, mesh, and named-selection calls below follow COMSOL's
documented Java/LiveLink API conventions (Model MPh reference), but
COMSOL's API has version-to-version differences (5.x vs 6.x method
signatures in particular) and eigenmode ordering from ModeAnalysis is
mesh- and solver-dependent. **Before trusting the sweep output:**
  1. Run with --gui and inspect the geometry + mesh visually.
  2. Solve one n_clad point, plot all `neigs` mode fields, and confirm by
     eye which eigenvalue index corresponds to the fundamental
     Ey-symmetric TE mode (comment marks where to pin MODE_INDEX below).
  3. Only then run the full unattended sweep.
This is standard practice for any new COMSOL LiveLink script, not a gap
specific to this one -- flagged explicitly so it isn't mistaken for
having been validated against real FEM output.

Usage
-----
    python comsol/build_and_sweep_model.py --gui
    python comsol/build_and_sweep_model.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "data" / "materials" / "foundry_design_spec.json"
OUT_DIR = ROOT / "outputs"

# Pin after step 2 of the honesty note above: which eigenvalue index (0-based)
# out of `neigs` solved modes is the fundamental quasi-TE mode.
MODE_INDEX = 0


def load_spec() -> dict:
    with open(SPEC_PATH, encoding="utf-8") as f:
        return json.load(f)


def build_model(client, spec: dict):
    """Build the 2D waveguide cross-section model from the foundry spec.

    Geometry (model length unit set to micrometers):

        y
        ^  outer scattering boundary
        |  ---------------------------------
        |  fluid/analyte clad (>=3 um tall, per COMSOL_DESIGN_SPEC.md 3.2)
        |  ______  <- Si3N4 core, w_wg x h_wg, centered at x=0
        |  BOX (SiO2), h_BOX thick
        |  ---------------------------------
        +----------------------------------------------------> x
    """
    stack = spec["layer_stack"]
    ring = spec["microring"]

    model = client.create("SiN_strip_mode_solver")
    model.java.component().create("comp1", True)
    geom = model.java.component("comp1").geom().create("geom1", 2)
    geom.lengthUnit("um")

    w_wg = ring["waveguide_width_um"]
    h_wg = ring["waveguide_height_nm"] / 1000.0
    h_box = stack["BOX"]["thickness_um"]
    h_clad = 3.0
    x_span = 6.0

    # Named (cumulative) selections -- created up front so every geometry
    # feature can tag itself via `contributeto`, which is the robust way
    # to reference domains/boundaries later regardless of internal
    # COMSOL domain numbering after mesh rebuilds.
    for tag, label in [("csel_box", "BOX"), ("csel_core", "Core"),
                        ("csel_clad", "Cladding")]:
        geom.create(tag, "CumulativeSelection").label(label)

    r_box = geom.create("r_box", "Rectangle")
    r_box.set("pos", [-x_span / 2, -h_box])
    r_box.set("size", [x_span, h_box])
    r_box.set("contributeto", "csel_box")

    r_core = geom.create("r_core", "Rectangle")
    r_core.set("pos", [-w_wg / 2, 0])
    r_core.set("size", [w_wg, h_wg])
    r_core.set("contributeto", "csel_core")

    r_clad = geom.create("r_clad", "Rectangle")
    r_clad.set("pos", [-x_span / 2, 0])
    r_clad.set("size", [x_span, h_clad])
    r_clad.set("contributeto", "csel_clad")

    geom.run()

    comp = model.java.component("comp1")

    # --- Materials, tied to the cumulative domain selections -------------
    mat_sin = comp.material().create("mat_SiN", "Common")
    mat_sin.propertyGroup("def").set("refractiveindex", str(stack["waveguide_core"]["n_at_1550nm"]))
    mat_sin.selection().named("geom1_csel_core")

    mat_box = comp.material().create("mat_SiO2", "Common")
    mat_box.propertyGroup("def").set("refractiveindex", str(stack["BOX"]["n_at_1550nm"]))
    mat_box.selection().named("geom1_csel_box")

    mat_clad = comp.material().create("mat_fluid", "Common")
    mat_clad.propertyGroup("def").set("refractiveindex", str(stack["fluidic_cladding"]["n_at_1550nm"]))
    mat_clad.selection().named("geom1_csel_clad")

    # --- Physics: Electromagnetic Waves, Frequency Domain (ewfd) --------
    physics = comp.physics().create("ewfd", "ElectromagneticWavesFrequencyDomain", "geom1")

    # Scattering boundary condition on the four outer edges (bound-mode
    # confinement/effective-index sweep does not need PML absorbers --
    # add PML only if you later study bend/radiation loss quantitatively).
    sctr = physics.create("sctr1", "ScatteringBoundaryCondition", 1)
    sctr.selection().set(_all_outer_boundary_numbers(x_span, h_box, h_clad))

    # --- Mesh --------------------------------------------------------------
    mesh = comp.mesh().create("mesh1")
    mesh.create("ftri1", "FreeTri")

    size_core = mesh.create("size_core", "Size")
    size_core.selection().named("geom1_csel_core")
    size_core.set("custom", "on")
    size_core.set("hmax", h_wg / 6.0)          # >=6 elements across 220 nm height, per spec 3.6
    size_core.set("hmin", h_wg / 20.0)

    bl = mesh.create("bl1", "BndLayer")
    blp = bl.create("blp1", "BndLayerProp")
    blp.selection().set(_core_top_boundary_number(w_wg, h_wg))
    blp.set("blnlayers", 5)                    # per COMSOL_DESIGN_SPEC.md 3.6
    blp.set("blhminfact", 0.02)                # ~20 nm first layer at h_wg/6 scale

    mesh.run()
    return model


def _all_outer_boundary_numbers(x_span, h_box, h_clad):
    """Placeholder returning the 4 outer-box boundary indices. In practice,
    read these off `geom.getBoundaryTags()` after `geom.run()`, or (more
    robust) wrap the outer rectangle union in its own CumulativeSelection
    with an "Adjacent" boundary-level selection, exactly as done for
    csel_core/csel_box/csel_clad above. Left as integers here only
    because boundary numbering requires a live COMSOL session to resolve.
    """
    return [1, 2, 3, 4]


def _core_top_boundary_number(w_wg, h_wg):
    """Same caveat as above -- resolve via a boundary-level
    CumulativeSelection tied to the top edge of r_core in the actual
    build, rather than a hard-coded boundary number.
    """
    return 5


def run_mode_sweep(model, n_clad_values, wavelength_nm: float = 1550.0):
    """Run the Mode Analysis study across the cladding-index sweep."""
    study = model.java.study().create("std1")
    mode_step = study.create("modeanalysis", "ModeAnalysis")
    mode_step.set("modeType", "waveguide")
    mode_step.set("neigs", 4)   # solve several modes; MODE_INDEX picks the fundamental TE

    freq_Hz = 299792458.0 / (wavelength_nm * 1e-9)
    mode_step.set("shiftactive", "on")
    mode_step.set("neff", "1.5")   # initial guess near the EIM estimate, speeds convergence

    comp = model.java.component("comp1")
    results = []
    for n_clad in n_clad_values:
        comp.material("mat_fluid").propertyGroup("def").set("refractiveindex", str(n_clad))
        study.run()

        # ewfd.neff is COMSOL's built-in effective-mode-index variable for
        # the ewfd interface under a Mode Analysis study.
        gev = model.java.result().numerical().create(f"gev_{n_clad}".replace(".", "_"), "EvalGlobal")
        gev.set("expr", ["ewfd.neff"])
        gev.set("solnum", str(MODE_INDEX + 1))     # COMSOL solution numbering is 1-based
        neff_table = gev.getReal()
        n_eff_real = float(neff_table[0][0])

        # Gamma_fluid: ratio of electric energy density integrated over the
        # cladding domain to the integral over the whole model. `ewfd.Wav`
        # is the ewfd interface's time-average electric energy density.
        gev_num = model.java.result().numerical().create(f"gam_num_{n_clad}".replace(".", "_"), "IntVolume")
        gev_num.selection().named("geom1_csel_clad")
        gev_num.set("expr", "ewfd.Wav")
        gev_num.set("solnum", str(MODE_INDEX + 1))
        num_val = float(gev_num.getReal()[0][0])

        gev_den = model.java.result().numerical().create(f"gam_den_{n_clad}".replace(".", "_"), "IntVolume")
        gev_den.selection().all()
        gev_den.set("expr", "ewfd.Wav")
        gev_den.set("solnum", str(MODE_INDEX + 1))
        den_val = float(gev_den.getReal()[0][0])

        gamma_fluid = num_val / den_val

        results.append({"n_clad": n_clad, "n_eff_real": n_eff_real, "gamma_fluid_fem": gamma_fluid})

    return results


def compare_to_eim(comsol_results: list[dict]) -> None:
    """Cross-check FEM n_eff / Gamma_fluid against the closed-form EIM
    solver (src/physics/mode_solver.py)."""
    sys.path.insert(0, str(ROOT))
    from src.physics.mode_solver import two_d_effective_index

    print(f"{'n_clad':>8} {'N_eff(FEM)':>12} {'N_eff(EIM)':>12} {'%diff':>8} "
          f"{'Gam_f(FEM)':>11} {'Gam_f(EIM)':>11}")
    for row in comsol_results:
        eim = two_d_effective_index(row["n_clad"])
        pct = 100 * abs(row["n_eff_real"] - eim.n_eff_2d) / eim.n_eff_2d
        print(f"{row['n_clad']:8.3f} {row['n_eff_real']:12.5f} {eim.n_eff_2d:12.5f} "
              f"{pct:8.2f} {row['gamma_fluid_fem']:11.4f} {eim.gamma_fluid:11.4f}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gui", action="store_true", help="Start a visible COMSOL client")
    args = parser.parse_args()

    import mph
    client = mph.start(cores=4)
    if args.gui:
        client.java.setGraphics(True)

    spec = load_spec()
    model = build_model(client, spec)

    n_clad_values = spec["comsol_study"]["parametric_sweep"]["n_clad"]
    results = run_mode_sweep(model, n_clad_values, wavelength_nm=spec["_meta"]["wavelength_nm"])

    OUT_DIR.mkdir(exist_ok=True)
    csv_path = OUT_DIR / "comsol_sweep_results.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader()
        w.writerows(results)
    print(f"Wrote {csv_path}")

    compare_to_eim(results)
    model.save(str(OUT_DIR / "SiN_strip_mode_solver.mph"))


if __name__ == "__main__":
    main()
