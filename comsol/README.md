# COMSOL LiveLink setup

`build_and_sweep_model.py` needs a licensed COMSOL Multiphysics install
(with the Wave Optics or RF Module for the `ewfd` physics interface) and
the [`mph`](https://github.com/MPh-py/MPh) Python package.

```bash
pip install mph
```

`mph` talks to COMSOL over Java (via JPype); it finds your COMSOL
installation automatically on most systems, or you can point it at a
specific version:

```bash
python -c "import mph; print(mph.discovery.backend())"
```

Run one point interactively first (see the "Honesty note" in the script
docstring — mode ordering from a multi-eigenvalue ModeAnalysis study is
solver/mesh dependent and should be confirmed visually before trusting
an unattended sweep):

```bash
python comsol/build_and_sweep_model.py --gui
```

Then run the full sweep and diff against the closed-form solver:

```bash
python comsol/build_and_sweep_model.py
python scripts/run_mode_solver_sweep.py
diff outputs/comsol_sweep_results.csv outputs/mode_solver_sweep.csv
```

Expect the two n_eff columns to agree to within a few percent (see
docs/PHYSICS_THEORY.md §3 and §8 for why EIM is only approximate). A
larger discrepancy usually means either the wrong eigenmode index was
picked (`MODE_INDEX` in the script) or the mesh in the evanescent region
is too coarse (`bl1` boundary-layer settings).
