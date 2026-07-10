# Animal Cell on Photonic Chip

Live mammalian cell culture integrated with silicon nitride (Si₃N₄) microring biosensors — physics, chemistry, and materials science grounded in published tissue-chip platforms.

**Goal (Track A):** Grow animal cells on or above photonic waveguides and read out barrier formation, secretion, and local refractive-index changes in real time — without fluorescent labels.

## What this repo is

A **simulation and design foundation** anchored to real literature:

| Layer | Source data | What we model |
|-------|-------------|---------------|
| **Photonics** | Butko 2024, Bryan ACS Sensors 2023, Cognetti Lab Chip 2023 | SiN microring transfer function, bulk sensitivity (nm/RIU), Q factor, LOD |
| **Materials** | ICUMSA sucrose tables, refractiveindex.info (H₂O), foundry specs | RI database, sucrose bulk calibration |
| **Chemistry** | Barer & Joseph 1954 | Protein solution RI: *n = n₀ + αC* |
| **Biology** | Cognetti et al. 16HBE tissue chip | Monolayer RI dynamics, IL-6 / IL-1β LOD, LPS secretion |

This is the starting point for experimental work — not a substitute for cleanroom fabrication or cell culture.

## Quick start

```bash
cd animal-cell-photonic-chip
python -m venv .venv
.venv\Scripts\activate          # Windows
pip install -r requirements.txt

# Verify embedded reference data
python scripts/verify_reference_data.py

# Bulk sucrose calibration (Bryan 2023 preset: 179.7 nm/RIU)
python scripts/run_bulk_calibration.py --anchor bryan2023

# 16HBE barrier formation on microring
python scripts/simulate_barrier_formation.py --plot

# LPS → IL-6 photonic response (Cognetti 2023 LOD: 7.6 ng/mL)
python scripts/simulate_lps_response.py --cytokine IL-6 --plot

# 2D diffusion FEM (dual-channel)
python scripts/run_diffusion_fem.py --hours 2 --plot

# Export COMSOL / foundry spec
python scripts/export_foundry_spec.py

# Streamlit dashboard
streamlit run app.py

# Tests
pytest tests/ -v
```

## Architecture

```
┌─────────────────────────────────────────────────────────┐
│  Apical channel: 16HBE monolayer on nanoporous SiN      │
│  (cells, LPS stimulus, barrier)                         │
├─────────────────────────────────────────────────────────┤
│  Basal channel: Si₃N₄ microring resonators (28-ch mux)  │
│  (evanescent RI sensing, antibody capture spots)        │
└─────────────────────────────────────────────────────────┘
         ↑ Cognetti et al., Lab Chip 2023 (DOI: 10.1039/D2LC00864E)
```

## Key references

- **Tissue chip platform:** Cognetti, J.S. et al. *Lab Chip* **23**, 239 (2023). [DOI: 10.1039/D2LC00864E](https://doi.org/10.1039/D2LC00864E)
- **Bulk calibration:** Bryan, M.R. et al. *ACS Sensors* (2023). [DOI: 10.1021/acssensors.2c02276](https://doi.org/10.1021/acssensors.2c02276)
- **Experimental SiN rings:** Butko et al. *Appl. Sci.* **14**, 6082 (2024). [DOI: 10.3390/app14146082](https://doi.org/10.3390/app14146082)
- **Cell refractometry:** Barer, R. & Joseph, S. *J. Cell Sci.* (1954). [DOI: 10.1242/jcs.s3-95.32.399](https://doi.org/10.1242/jcs.s3-95.32.399)
- **OoC sensor review:** *Microsystems & Nanoengineering* (2025). [DOI: 10.1038/s41378-025-01142-8](https://doi.org/10.1038/s41378-025-01142-8)

Full bibliography: `data/literature/references.yaml`

## Project layout

```
data/           # Literature-sourced parameters (JSON, CSV, YAML)
src/physics/    # Ring resonator, evanescent field
src/materials/  # RI database, sucrose calibration
src/chemistry/  # Barer protein model, diffusion
src/biology/    # Monolayer RI, cytokine assay
src/simulation/ # End-to-end scenarios
scripts/        # CLI entry points
tests/          # Physics validation against published numbers
docs/           # Platform design notes
```

## Physics validation

The COMSOL design spec (`docs/COMSOL_DESIGN_SPEC.md`) originally used a linear placeholder for the waveguide effective index. This is now backed by:

- **`src/physics/mode_solver.py`** — closed-form Effective Index Method (EIM) solver from the slab dispersion relation (`docs/PHYSICS_THEORY.md`)
- **`comsol/build_and_sweep_model.py`** — full-vectorial FEM ground truth via COMSOL LiveLink (`mph`), same cross-section
- **`docs/VALIDATION.md`** — EIM within **7.6%** of Bryan et al. 2023 bulk sensitivity (166.0 vs 179.7 nm/RIU)

```bash
python scripts/run_mode_solver_sweep.py       # EIM sweep, no COMSOL needed
python comsol/build_and_sweep_model.py         # requires COMSOL + mph
pytest tests/test_mode_solver.py -v            # mode-solver regression tests
```

![Mode solver validation](outputs/mode_solver_validation.png)

## Roadmap

1. **M1:** Simulation stack + literature data — done
2. **M2:** COMSOL design spec + EIM mode solver validation — done (`docs/COMSOL_DESIGN_SPEC.md`, `docs/VALIDATION.md`)
3. **M3:** Dual-channel microfluidic + diffusion FEM — done (`src/microfluidics/`)
4. **M3b:** Streamlit dashboard — done (`streamlit run app.py`)
5. **M4:** Surface chemistry protocol (PEG-silane, streptavidin, capture antibodies)
6. **M5:** Foundry chip + sucrose calibration in your lab
7. **M6:** 16HBE culture + LPS time-series on live hardware

## Related work

Companion project: [biomedical-spectral-fingerprint-engine](https://github.com/proshav8-ops/biomedical-spectral-fingerprint-engine) — Raman/SERS spectral ML (future on-chip spectroscopy path).

## License

MIT
