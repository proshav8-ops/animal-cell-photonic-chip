# Physics Theory — SiN Microring Biosensor

This document derives, from Maxwell's equations, every formula currently
used in `src/physics/ring_resonator.py` and `src/physics/foundry_design.py`,
and documents the new closed-form mode solver in
`src/physics/mode_solver.py`. It is written so a reviewer can check each
step, not just trust the final numbers.

---

## 1. From Maxwell's equations to the waveguide eigenvalue problem

Starting from the source-free, time-harmonic (e^{-i&omega;t}) macroscopic
Maxwell equations in a linear, non-magnetic, lossless dielectric:

```
∇ × E = i ω μ0 H
∇ × H = -i ω ε0 n(x,y)^2 E
```

For a waveguide translationally invariant along z, seek solutions of the
form E(x,y,z) = **E**(x,y) e^{iβz}. Substituting and eliminating H gives the
vector Helmholtz (waveguide) equation

```
∇_t^2 E_t + [k0^2 n(x,y)^2 - β^2] E_t = ∇_t (E_t · ∇_t ln n^2)
```

with k0 = ω/c = 2π/λ0. The right-hand side (index-gradient coupling) is
exactly zero for **1D slab** geometries where n depends only on x, and is
small for waveguides where the index steps are far apart compared to the
mode size — this is precisely the assumption that makes the semi-vectorial
slab treatment below quantitatively reasonable, and precisely what a full
2D vectorial FEM solve (COMSOL `ewfd`) does *not* need to assume.

Dropping the coupling term recovers the scalar/semi-vectorial Helmholtz
equation used for the slab sub-problems:

```
d²E_y/dx² + [k0² n(x)² - β²] E_y = 0
```

This is a 1D eigenvalue problem in β for each layer, with continuity of
E_y and dE_y/dx enforced at each interface (TE polarization — E parallel
to the layer interfaces).

## 2. The asymmetric 3-layer slab dispersion relation

For a film of thickness h and index n_f, sandwiched between substrate
n_s and cladding n_c (n_f > n_s, n_c required for guiding), define:

```
κ    = sqrt(k0² n_f² − β²)      (oscillatory in the film)
γ_s  = sqrt(β² − k0² n_s²)      (evanescent decay into substrate)
γ_c  = sqrt(β² − k0² n_c²)      (evanescent decay into cladding)
```

The general solution is E_y = A e^{γ_s x} (x<0, substrate), a sinusoid in
the film (0<x<h), and B e^{−γ_c(x−h)} (x>h, cladding). Matching E_y and
dE_y/dx at both interfaces (2 conditions per interface, 4 unknowns after
normalizing one amplitude) is only solvable for discrete β — collapsing
the boundary-matching algebra gives the **transcendental dispersion
relation**:

```
κ h = m π + arctan(γ_s / κ) + arctan(γ_c / κ),   m = 0, 1, 2, ...
```

n_eff = β/k0 is found by root-finding on this single transcendental
equation. This is what `solve_te_slab()` in `mode_solver.py` does
(bisection-bracketed `scipy.optimize.brentq`, robust to the multiple
roots that appear for higher m).

This same equation, with the substitutions appropriate to cylindrical
geometry, is the LP-mode characteristic equation used for step-index
fiber design — including the hollow-core / taper-fiber mode-matching
problems where the "cladding" is air and the guiding mechanism is
antiresonant reflection rather than total internal reflection. Different
geometry, same eigenvalue structure.

## 3. Effective Index Method (EIM) for the 2D strip waveguide

The actual waveguide is a **rectangular strip** (w = 1.5 µm × h = 220 nm),
not an infinite slab. The exact treatment requires solving the full 2D
vector eigenvalue problem — which is what COMSOL's `ewfd` boundary mode
analysis does. EIM approximates it with two 1D slab solves:

1. Solve the **vertical** slab (film = Si3N4, "substrate" = SiO2 BOX,
   "cladding" = analyte) → n1(n_clad), the index "under the ridge."
2. Solve a **lateral** slab of width w, core index n1, cladding index
   n_SiO2 on both sides (the strip is fully etched to the BOX outside the
   ridge) → N_eff, the final 2D effective index.

Marcatili (1969) showed this decomposition is accurate to a few percent
when w/h is large (here w/h ≈ 6.8) and the mode is far from cutoff — both
satisfied here. Chiang (1994) is the standard review of when EIM breaks
down (near cutoff, high-index-contrast corners, TM-dominant regimes) —
worth reading before trusting EIM outside this regime.

## 4. Confinement factor (exact, from the slab mode profile)

The evanescent-sensing signal is set by how much optical power sits in
the analyte. Given the normalized mode profile above, the power
confinement factor in each region is an exact overlap integral:

```
Γ_region = ∫_region |E_y|² dx  /  ∫_(-∞)^(∞) |E_y|² dx
```

Each of the three integrals (substrate, film, cladding) has a closed
form in terms of κ, γ_s, γ_c, h — implemented exactly (no numerical
quadrature) in `slab_confinement_factors()`. Γ_fluid + Γ_core + Γ_sub = 1
by construction; this is checked in `tests/test_mode_solver.py`.

## 5. Bulk refractive-index sensitivity (first-order perturbation theory)

For a small cladding-index perturbation Δn_clad, first-order perturbation
theory on the vector Helmholtz operator gives

```
Δn_eff ≈ Γ_fluid · Δn_clad          (Δβ = k0 Δn_eff)
```

i.e. the confinement factor **is** the bulk sensitivity of the effective
index, to first order. The resonance-wavelength sensitivity follows from
the ring resonance condition m λ = N_eff L (L = 2πR):

```
S_bulk ≡ dλ_res/dn_clad = (λ_res / n_group) · Γ_fluid   [nm / RIU]
```

using n_group rather than n_eff in the denominator because n_group
governs the *rate* at which phase accumulates with wavelength around
resonance (standard result — see Bogaerts et al., "Silicon microring
resonators," *Laser Photonics Rev.* 6, 47 (2012), eq. 12). `mode_solver.py`
computes S_bulk directly by finite-differencing λ_res across an n_clad
sweep rather than invoking this formula symbolically, which is a useful
cross-check: the two should agree.

**Important pitfall documented and fixed in this work**: converting
N_eff → λ_res requires the ring mode integer m = round(N_eff·L/λ0). If m
is *re-rounded independently at every sweep point* rather than resolved
once and held fixed, then the rounding operation itself injects spurious
jumps of order one FSR whenever N_eff drifts across a half-integer
boundary — this is exactly what happened in the original linear
placeholder model, producing a fitted S_bulk with the **wrong sign**. See
`docs/VALIDATION.md` for the numbers. `mode_solver.py`'s
`bulk_sensitivity_sweep()` resolves m once from the first sweep point.

## 6. Ring-bus coupling, Lorentzian lineshape, and Q factor

The transmission of a bus waveguide side-coupled to a ring is derived
from coupled-mode theory in time (Haus, *Waves and Fields in
Optoelectronics*, 1984, Ch. 7). With round-trip amplitude transmission a
and self-coupling coefficient r (through-port field per round trip),
steady state gives

```
T(λ) = (a² − 2ar cos φ + r²) / (1 − 2ar cos φ + (ar)²),  φ = 2π N_eff L / λ
```

Near a single resonance this reduces to a **Lorentzian notch** in
wavelength, which is what `RingResonator.transmission()` implements
directly (an approximation valid when the linewidth is much smaller than
the FSR — true here: linewidth ≈ λ0/Q ≈ 1550/17000 ≈ 91 pm, FSR ≈ 3.5 nm,
ratio ≈ 40×, so the Lorentzian approximation is well justified and this
is worth stating explicitly rather than assuming).

The loaded Q factor decomposes as

```
1/Q_loaded = 1/Q_intrinsic + 1/Q_coupling
```

Q_intrinsic is set by material absorption, sidewall-roughness scattering,
and bend radiation loss. Sidewall roughness scattering (usually dominant
in SiN strip waveguides at this width) follows the Payne–Lacey model
(Payne & Lacey, *Opt. Quantum Electron.* 26, 977 (1994)):

```
α_scatter ∝ (Δn²) · σ² · L_c · (waveguide/mode overlap terms)
```

where σ and L_c are the RMS sidewall roughness amplitude and correlation
length. **This work does not attempt to predict Q_intrinsic from first
principles** — σ and L_c depend on the specific etch process at the
foundry and are not knowable a priori; this is exactly the sort of
number you calibrate empirically (checklist item in
`COMSOL_DESIGN_SPEC.md` §7). Q = 1.7×10⁴ is retained as a literature
anchor (Butko 2024), not a derived quantity — flagged explicitly here so
it isn't confused with the mode-solver outputs, which *are* derived.

## 7. Limit of detection (3σ rule)

Given a wavelength-interrogation system with 1σ resolution δλ, and
assuming the noise floor (not the linewidth) sets the practical
detection limit, the standard 3σ LOD is

```
LOD (RIU) = 3 δλ / S_bulk
```

implemented directly in `RingResonator.limit_of_detection_RIU()`. This
assumes shot-noise/electronic-noise-limited detection rather than
resonance-fitting-limited detection; for spectrally-fit Lorentzian
centroids the achievable δλ can be much finer than the raw wavelength
step (centroid fitting routinely resolves sub-pm shifts with adequate
SNR) — worth noting as a caveat rather than asserting the naive floor.

## 8. What is exact vs. approximate in this stack

| Quantity | Method | Status |
|---|---|---|
| Vertical slab n_eff, Γ_fluid | Transcendental slab equation, closed-form mode-profile integrals | Exact for the 1D sub-problem |
| 2D strip N_eff | Effective Index Method (2 slab solves) | Approximate, ~1-5% vs. full 2D FEM for this aspect ratio (Chiang 1994) |
| S_bulk | Finite-difference of λ_res across sweep, mode order pinned | Inherits EIM approximation; corrected sign/mode-order bug (§5) |
| Q_intrinsic | Literature anchor (Butko 2024) | Not derived — flagged, not a numerical result of this code |
| Ring transmission lineshape | Coupled-mode theory, Lorentzian limit | Exact in the narrow-linewidth limit, justified numerically in §6 |

The COMSOL LiveLink script (`comsol/build_and_sweep_model.py`) solves the
full 2D vectorial eigenvalue problem for the same cross-section and
should be run to bound the EIM error empirically rather than taking the
~1-5% literature figure on faith for this specific geometry.
