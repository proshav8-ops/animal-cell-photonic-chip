# COMSOL Design Specification — SiN Microring Biosensor

Foundry geometry for **Track A** (live animal cells + photonic sensing), anchored to:

- **Bryan et al.** *ACS Sensors* 2023 — 220 nm × 1.5 µm Si₃N₄ strip, sucrose calibration
- **Butko et al.** *Appl. Sci.* 2024 — experimental ring resonator at 112.5 nm/RIU
- **Cognetti et al.** *Lab Chip* 2023 — 28-channel multiplex, functionalization trenches

Machine-readable spec: `data/materials/foundry_design_spec.json`

---

## 1. Layer stack (cross-section)

| Layer | Material | Thickness | *n* @ 1550 nm |
|-------|----------|-----------|---------------|
| Handle | Si | 725 µm | 3.48 |
| BOX | Thermal SiO₂ | 2.0 µm | 1.444 |
| Core | LPCVD Si₃N₄ | **220 nm** | **1.98** |
| Top clad | PECVD SiO₂ | 2.5 µm (etched window) | 1.444 |
| Analyte | Buffer / media | semi-infinite | 1.318 |

---

## 2. Microring geometry

| Parameter | Value | Notes |
|-----------|-------|-------|
| Ring radius *R* | **60 µm** | FSR ~ 3.4 nm at *n*g = 1.85 |
| Waveguide width | **1.5 µm** | Bryan ACS Sensors |
| Waveguide height | **220 nm** | Standard SiN MPW |
| Coupling gap | **250 nm** | Tune for critical coupling |
| Wavelength | **1550 nm** | C-band, tunable laser readout |
| Polarization | TE | Higher fluid overlap than TM |

### Derived quantities (analytic estimates — replace with COMSOL)

```
circumference = 2πR = 377 µm
m = round(n_eff · L / λ) ≈ 418
λ_res ≈ m · λ / (n_eff · L) ≈ 1550 nm
FSR ≈ λ² / (n_g · L) ≈ 3.4 nm
```

Run `python scripts/export_foundry_spec.py` for computed summary.

---

## 3. COMSOL model setup

### 3.1 Physics interface

**Electromagnetic Waves, Frequency Domain (ewfd)**

- 3D or 2D axisymmetric slice for initial mode study
- 2D cross-section (width × height) for effective index and Γ_fluid

### 3.2 Geometry (2D mode-solver slice)

1. Substrate: Si block (optional for loss study)
2. BOX: SiO₂ rectangle, 2 µm
3. Si₃N₄ strip: **1.5 µm × 220 nm**
4. Top: SiO₂ cladding 2.5 µm + **water domain** (height ≥ 3 µm)

For ring: use **Curved Waveguide** or parametric annulus with outer radius 60 µm.

### 3.3 Materials

| Domain | *n* | *k* |
|--------|-----|-----|
| Si₃N₄ | 1.98 | 0 |
| SiO₂ | 1.444 | 0 |
| H₂O/buffer | 1.318 | 0 |

### 3.4 Global parameters

Import from `python scripts/export_foundry_spec.py` or enter in **Global Definitions → Parameters**:

| Name | Expression / value | Unit | Used for |
|------|-------------------|------|----------|
| `lambda0` | `1550` | nm | Wavelength |
| `f0` | `c_const/lambda0` | Hz | Frequency (expression) |
| `w_domain` | `12` | µm | Total 2D simulation width |
| `w_wg` | `1.5` | µm | SiN strip width |
| `h_wg` | `220` | nm | SiN strip height |
| `h_BOX` | `2` | µm | Buried oxide thickness |
| `h_clad` | `2.5` | µm | Top SiO₂ cladding |
| `h_fluid` | `3` | µm | Fluid / analyte cladding |
| `R_ring` | `60` | µm | Ring radius (ring model) |
| `gap` | `250` | nm | Bus–ring coupling gap |
| `n_SiN` | `1.98` | 1 | Core refractive index |
| `n_SiO2` | `1.444` | 1 | Oxide refractive index |
| `n_fluid` | `1.318` | 1 | **Sweep for bulk sensitivity** |

In COMSOL, prefer expressions with units, e.g. `w_domain = 12[um]`, `h_wg = 220[nm]`.

### 3.5 Parametric sweep (bulk sensitivity)

Sweep `n_fluid` ∈ {1.318, 1.320, 1.322, 1.324, 1.326}

**Outputs to export:**

- Effective index *n*eff
- Group index *n*g
- Fluid overlap Γ_fluid = ∫_fluid |E|² dV / ∫_all |E|² dV
- Resonance wavelength (ring eigenmode solver or perturbation)
- **S_bulk** = dλ/dn_fluid (nm/RIU)

**Target:** 100–180 nm/RIU (Bryan/Butko range)

### 3.6 Mesh

- **Fine** in Si₃N₄ core and first 500 nm of fluid (evanescent region)
- Minimum 5 elements across 220 nm height
- Boundary layer in fluid: 20 nm first thickness, 5 layers

### 3.7 Q-factor (ring 3D)

Coupled-mode theory or full 3D ring + bus:

- Intrinsic Q from material loss (Si₃N₄: ~10⁻⁴ dB/cm)
- Target Q ≈ 1.7×10⁴ (Butko 2024)

---

## 4. Multiplex layout (foundry GDS)

| Item | Value |
|------|-------|
| Channels | 28 |
| Pitch | 50 µm |
| Wavelength span | ~40 nm |
| Die size | 5 × 5 mm |

Each channel: bus waveguide → coupling gap → ring → functionalization trench (8 µm wide, 2.5 µm deep).

---

## 5. Functionalization window

Per Cognetti supplementary:

- Open trench above each ring for piezo spotting
- Spot volume: **3 nL** per ring
- Antibody pairs: capture + isotype control on adjacent rings

---

## 6. Grating couplers

| Parameter | Value |
|-----------|-------|
| Type | 1D TE |
| Period | 1050 nm |
| Etch depth | 70 nm |
| Fiber angle | 8° |
| Expected loss | ~3.5 dB/coupler |

---

## 7. Validation protocol (post-fabrication)

1. **Sucrose bulk calibration** — ICUMSA 0–10%, compare to `simulate_bulk_sucrose_calibration()`
2. **Q and FSR** — extract from Lorentzian fit
3. **Thermal tuning** — characterize pm/°C drift; add Peltier if needed
4. **Antibody calibration** — IL-6 / IL-1β series per Cognetti concentrations
5. **Cell culture** — 16HBE on NPN membrane; barrier RI drift vs `simulate_barrier_formation()`

---

## 8. Foundry submission checklist

- [ ] GDS with DRC-clean SiN MPW rules
- [ ] Markers for alignment (microfluidic bond)
- [ ] Open fluidic windows above ring bank
- [ ] Grating coupler positions documented for fiber array
- [ ] COMSOL sweep CSV uploaded to `outputs/comsol_sweep_template.csv`
- [ ] Measured S_bulk within 20% of simulation before cell experiments
