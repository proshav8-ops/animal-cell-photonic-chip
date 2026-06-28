# Platform Design: Animal Cell on Photonic Chip (Track A)

## Scientific objective

Integrate **live mammalian cells** with **CMOS-compatible silicon nitride photonic biosensors** to monitor:

1. **Barrier formation** — refractive index of the cladding rises as epithelial cells cover the waveguide
2. **Secreted biomarkers** — cytokines (IL-6, IL-1β) detected in the basal microfluidic channel
3. **Barrier disruption** — large analytes (e.g. CRP, 120 kDa) crossing a damaged monolayer

## Reference platform: Cognetti tissue chip (2023)

We use the Rochester / SiMPore / Miller lab demonstration as the primary architectural template:

- **Cells:** 16HBE (human bronchial epithelial)
- **Membrane:** Nanoporous SiN (NPN), ~30 nm pores, <100 nm thick
- **Photonics:** 28-channel Si₃N₄ microring multiplex
- **Microfluidics:** Dual channel — apical (cells) + basal (sensor)
- **Functionalization:** Silane-PEG-biotin → streptavidin → capture antibody spots (~3 nL per ring)
- **Readout:** Resonance wavelength tracking, ~19 s sampling interval
- **Demonstrated LOD:** IL-1β 1.5 ng/mL, IL-6 7.6 ng/mL in serum-containing media

## Physics: what the ring measures

The microring resonance wavelength λ₀ depends on the effective index *n_eff* of the guided mode. Analyte binding or bulk RI change Δ*n* shifts:

$$\Delta\lambda = S_{\text{bulk}} \cdot \Delta n$$

Published *S_bulk* for SiN rings in aqueous cladding:

| Study | S (nm/RIU) | Notes |
|-------|------------|-------|
| Butko 2024 | 112.5 | Experimental, ring resonator |
| Bryan 2023 | 179.7 ± 36 | 152 devices, sucrose calibration |
| Cognetti 2023 | ~105 | Functionalized tissue-chip sensors |

Our simulation defaults are selectable via `RingResonatorParams.from_literature()`.

## Chemistry: Barer protein model

For protein solutions and adsorbed layers:

$$n = n_0 + \alpha C$$

- *n₀* ≈ 1.333 (water at visible)
- α ≈ 0.185 mL/g (Barer & Joseph 1954)
- *C* in g/dL

HeLa compartment RI (literature): nucleus 1.355–1.365, cytoplasm 1.360–1.390 RIU.

## Materials stack

| Layer | Material | *n* (1550 nm) | Role |
|-------|----------|---------------|------|
| Waveguide core | Si₃N₄ | ~1.98–2.00 | Confine mode, evanescent tail |
| Cladding | SiO₂ | 1.44 | BOX, sidewall |
| Aqueous analyte | Water / media | 1.318 (1550) / 1.333 (589) | Sensing region |
| Microfluidics | PDMS Sylgard 184 | ~1.41 | Channels (prototype) |
| Cell adhesion | Fibronectin / collagen IV | — | Mammalian attachment |

## Bulk calibration protocol (before cells)

Use **ICUMSA sucrose solutions** (0–10 wt%, 20 °C, 589 nm *n* values in `data/materials/sucrose_calibration_icumsa.csv`):

1. Flow sucrose series over unfunctionalized rings
2. Record resonance redshift vs known Δ*n*
3. Extract *S_bulk*; compare to Bryan 2023 target (~180 nm/RIU for 220 nm × 1.5 µm SiN)

Bryan reports **~2.4 nm shift at 10% sucrose** — our `test_bryan_sucrose_shift_order_of_magnitude` checks this.

## Surface functionalization (for cytokine sensing)

Per Cognetti supplementary methods:

1. O₂ plasma activation
2. Silane-PEG-biotin monolayer
3. Streptavidin
4. Spot capture antibody (IL-6, IL-1β, etc.) — 3 nL per ring trench
5. Isotype control on adjacent ring (subtract for specific binding)
6. StabilGuard overspot for shelf stability

## Cell culture considerations

- **Line:** 16HBE for barrier + inflammation (matches reference platform)
- **Medium:** Serum-supplemented DMEM → *n* slightly above water (~1.335)
- **Seeding:** Confluence in ~48 h; RI drift signature during attachment
- **Stimulus:** LPS continuous flow; IL-6 detectable within ~1 h (literature)

## Next experimental steps

1. Export guided mode from COMSOL (220 nm SiN, 1.5 µm width, water cladding)
2. Order SiN biochips (LIGENTEC, AIM Photonics, or university MPW)
3. Build dual-channel PDMS with commercial NPN membrane (SiMPore)
4. Run sucrose calibration on hardware
5. Seed 16HBE; record λ₀(t) during monolayer formation
6. LPS stimulation; compare to `simulate_lps_response.py` predictions

## Open questions (discovery targets)

- Can we **multiplex** barrier RI + cytokine binding on the same ring bank without cross-talk?
- What is the **minimum cell coverage** for detectable Δ*n* above thermal drift?
- Can **visible-range SiN** (subwavelength grating BiMW) improve surface sensitivity for single-cell layers?
- Integration with **on-chip Raman** (see companion spectral-fingerprint project) for molecular specificity
