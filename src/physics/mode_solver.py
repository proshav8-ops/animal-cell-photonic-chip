"""Semi-analytic vectorial-adjacent mode solver for the SiN strip waveguide.

Replaces the linear placeholder in ``foundry_design.py``
(``n_eff_est = 1.72 + 0.35 * dn``, flagged in that file and in
``COMSOL_DESIGN_SPEC.md`` as "replace with COMSOL") with a real solve of
Maxwell's equations on the waveguide cross-section.

Method
------
Effective Index Method (EIM), built from two applications of the exact
transcendental dispersion relation for a 3-layer (asymmetric) planar
dielectric slab:

1. **Vertical slab** -- solve the TE0 mode of the 220 nm Si3N4 film
   sandwiched between the SiO2 BOX (substrate side) and the analyte/
   cladding (top side). This gives the "under-the-ridge" effective index
   n1(n_clad) and, from the analytic mode profile, the exact evanescent-
   field confinement factor in each region (Gamma_fluid is the number
   that matters for biosensing).
2. **Lateral slab** -- treat n1 as the "core" index of a second slab of
   width w_wg = 1.5 um, cladded symmetrically by SiO2 (n = 1.444) on both
   sides (the strip is fully etched to the BOX outside the ridge). Solving
   this slab gives the final 2D effective index N_eff of the quasi-TE
   strip mode.

This is the same method used for first-pass strip-waveguide design in the
integrated-photonics literature before committing to a full 2D vectorial
FEM solve. It is exact for the two 1D sub-problems and approximate only in
how it stitches them together -- EIM typically agrees with full-vectorial
FEM (COMSOL, Lumerical MODE) to within a few percent for waveguides with
width >> height, which holds here (1500 nm >> 220 nm).

The companion COMSOL LiveLink script (``comsol/build_and_sweep_model.py``)
solves the *same* cross-section as a full 2D full-vectorial FEM eigenvalue
problem, giving a ground-truth cross-check against this closed-form model.
Report both numbers side by side -- do not present EIM alone as "the"
answer.

Governing equation (full derivation in docs/PHYSICS_THEORY.md)
----------------------------------------------------------------
For a TE mode (E_y transverse, no E_x/E_z) of a 3-layer asymmetric slab of
thickness h, core index n_f, substrate index n_s, cladding index n_c, at
free-space wavenumber k0 = 2*pi/lambda0, define

    kappa   = sqrt((n_f k0)^2 - beta^2)        (core, oscillatory)
    gamma_s = sqrt(beta^2 - (n_s k0)^2)         (substrate, evanescent)
    gamma_c = sqrt(beta^2 - (n_c k0)^2)         (cladding,  evanescent)

The eigenvalue beta = n_eff * k0 must satisfy

    kappa * h = m*pi + arctan(gamma_s / kappa) + arctan(gamma_c / kappa)

for mode order m = 0, 1, 2, .... This is the standard TE dispersion
relation for an asymmetric 3-layer slab waveguide (Kogelnik; Okamoto,
*Fundamentals of Optical Waveguides*, Ch. 2; Chuang, *Physics of Photonic
Devices*, Ch. 7). It is the same characteristic equation used for
step-index fiber LP-mode cutoff and for tapered/hollow-core fiber
mode-matching problems -- one 1D eigenvalue equation, several waveguide
geometries.

References
----------
- Okamoto, K. *Fundamentals of Optical Waveguides*, 2nd ed., Academic
  Press (2006) -- slab dispersion relation and mode-profile integrals.
- Chiang, K.S. "Review of numerical and approximate methods for the modal
  analysis of general optical dielectric waveguides." *Opt. Quantum
  Electron.* 26, S113-S134 (1994) -- EIM accuracy and validity regime.
- Marcatili, E.A.J. "Dielectric rectangular waveguide and directional
  coupler for integrated optics." *Bell Syst. Tech. J.* 48, 2071-2102
  (1969) -- original EIM formulation for rectangular waveguides.
- Bryan et al., *ACS Sensors* (2023); Butko et al., *Appl. Sci.* 14, 6082
  (2024) -- literature anchors for the same 220 nm x 1.5 um SiN geometry.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq


# --------------------------------------------------------------------------
# Core 1D slab solver
# --------------------------------------------------------------------------

def _te_slab_residual(n_eff: float, k0: float, h: float,
                       n_core: float, n_sub: float, n_clad: float,
                       m: int = 0) -> float:
    """Residual of the TE asymmetric-slab characteristic equation.

    Root (residual == 0) gives the effective index of TE mode order m.
    Returns nan outside the guided-mode window.
    """
    beta = n_eff * k0
    kappa2 = (n_core * k0) ** 2 - beta ** 2
    gamma_s2 = beta ** 2 - (n_sub * k0) ** 2
    gamma_c2 = beta ** 2 - (n_clad * k0) ** 2
    if kappa2 <= 0 or gamma_s2 < 0 or gamma_c2 < 0:
        return np.nan
    kappa = np.sqrt(kappa2)
    gamma_s = np.sqrt(gamma_s2)
    gamma_c = np.sqrt(gamma_c2)
    return kappa * h - (m * np.pi + np.arctan(gamma_s / kappa) + np.arctan(gamma_c / kappa))


def solve_te_slab(h_nm: float, n_core: float, n_sub: float, n_clad: float,
                   wavelength_nm: float, m: int = 0,
                   n_scan: int = 6000) -> float | None:
    """Solve the TE_m effective index of a 3-layer asymmetric slab.

    Parameters
    ----------
    h_nm : slab (film) thickness in nm
    n_core, n_sub, n_clad : refractive indices of film, substrate, cladding
    wavelength_nm : free-space wavelength in nm
    m : mode order (0 = fundamental)

    Returns None if mode m is below cutoff at this thickness/wavelength
    (physically meaningful -- e.g. confirms single-mode operation).
    """
    k0 = 2.0 * np.pi / wavelength_nm
    n_hi = n_core - 1e-7
    n_lo = max(n_sub, n_clad) + 1e-7
    if n_lo >= n_hi:
        return None
    ns = np.linspace(n_lo, n_hi, n_scan)
    vals = np.array([_te_slab_residual(n, k0, h_nm, n_core, n_sub, n_clad, m) for n in ns])
    finite = ~np.isnan(vals)
    ns, vals = ns[finite], vals[finite]
    for i in range(len(ns) - 1):
        if vals[i] == 0:
            return ns[i]
        if vals[i] * vals[i + 1] < 0:
            return brentq(
                lambda n: _te_slab_residual(n, k0, h_nm, n_core, n_sub, n_clad, m),
                ns[i], ns[i + 1],
            )
    return None


def slab_confinement_factors(h_nm: float, n_core: float, n_sub: float,
                              n_clad: float, wavelength_nm: float,
                              n_eff: float) -> tuple[float, float, float]:
    """Exact analytic confinement factors (substrate, core, cladding) for
    the TE0 asymmetric-slab mode, from closed-form mode-profile overlap
    integrals (Okamoto Ch. 2). Returns (Gamma_sub, Gamma_core, Gamma_clad);
    the three values sum to 1.
    """
    k0 = 2.0 * np.pi / wavelength_nm
    beta = n_eff * k0
    kappa = np.sqrt((n_core * k0) ** 2 - beta ** 2)
    gamma_s = np.sqrt(beta ** 2 - (n_sub * k0) ** 2)
    gamma_c = np.sqrt(beta ** 2 - (n_clad * k0) ** 2)
    h = h_nm

    I_sub = 1.0 / (2.0 * gamma_s)
    I_core = (
        (h / 2.0 + np.sin(2 * kappa * h) / (4 * kappa))
        + 2.0 * (gamma_s / kappa) * (np.sin(kappa * h) ** 2 / (2 * kappa))
        + (gamma_s / kappa) ** 2 * (h / 2.0 - np.sin(2 * kappa * h) / (4 * kappa))
    )
    E_h = np.cos(kappa * h) + (gamma_s / kappa) * np.sin(kappa * h)
    I_clad = E_h ** 2 / (2.0 * gamma_c)

    I_tot = I_sub + I_core + I_clad
    return I_sub / I_tot, I_core / I_tot, I_clad / I_tot


# --------------------------------------------------------------------------
# Effective Index Method: full 2D strip-waveguide effective index
# --------------------------------------------------------------------------

@dataclass(frozen=True)
class EIMResult:
    n_clad: float
    wavelength_nm: float
    n_vertical: float          # n1: TE0 index of the under-ridge vertical slab
    n_eff_2d: float            # N_eff: final strip-waveguide effective index
    gamma_fluid: float         # cladding-side confinement of the vertical slab
    gamma_core: float
    gamma_sub: float
    mode_order: int
    resonance_wavelength_nm: float
    n_group: float


def two_d_effective_index(
    n_clad: float,
    wavelength_nm: float = 1550.0,
    h_nm: float = 220.0,
    w_nm: float = 1500.0,
    n_core: float = 1.98,
    n_box: float = 1.444,
    n_lateral_clad: float = 1.444,
    ring_radius_um: float = 60.0,
    m: int = 0,
    ring_mode_order: int | None = None,
) -> EIMResult:
    """Effective Index Method solve of the SiN strip waveguide.

    Reproduces (and replaces) the linear placeholder in
    ``foundry_design.py.export_comsol_sweep_template``.

    ``ring_mode_order`` pins the azimuthal mode integer m_ring used to
    convert N_eff into a resonance wavelength. **This must be fixed across
    a sweep, not recomputed per point.** The original placeholder in
    foundry_design.py recomputed ``m = round(N_eff * L / lambda0)``
    independently at every n_clad; because N_eff changes by only ~1e-4
    across a realistic bulk-RI sweep, that rounding occasionally flips the
    nearest integer between adjacent points and injects a spurious ~1 FSR
    (~3.5 nm) jump into the "resonance wavelength" -- large enough to flip
    the sign of a fitted S_bulk. Always resolve m_ring once (e.g. at the
    reference/first cladding index) and hold it fixed for the rest of the
    sweep, exactly as a real instrument does (it tracks one physical
    resonance dip, it does not re-identify the mode integer at each step).
    """
    n1 = solve_te_slab(h_nm, n_core, n_box, n_clad, wavelength_nm, m)
    if n1 is None:
        raise ValueError(
            f"No guided vertical mode at n_clad={n_clad}, h={h_nm} nm -- "
            "check that n_core > max(n_box, n_clad)."
        )
    gamma_sub, gamma_core, gamma_fluid = slab_confinement_factors(
        h_nm, n_core, n_box, n_clad, wavelength_nm, n1
    )

    N_eff = solve_te_slab(w_nm, n1, n_lateral_clad, n_lateral_clad, wavelength_nm, m)
    if N_eff is None:
        raise ValueError("No guided lateral (2D) mode -- check waveguide width/indices.")

    L_nm = 2.0 * np.pi * ring_radius_um * 1000.0
    mode_order = ring_mode_order if ring_mode_order is not None else round(N_eff * L_nm / wavelength_nm)
    lam_res = N_eff * L_nm / mode_order

    # Group index by central-difference wavelength perturbation of N_eff
    d_lambda = 1.0  # nm
    n1_p = solve_te_slab(h_nm, n_core, n_box, n_clad, wavelength_nm + d_lambda, m)
    N_p = solve_te_slab(w_nm, n1_p, n_lateral_clad, n_lateral_clad, wavelength_nm + d_lambda, m)
    n1_m = solve_te_slab(h_nm, n_core, n_box, n_clad, wavelength_nm - d_lambda, m)
    N_m = solve_te_slab(w_nm, n1_m, n_lateral_clad, n_lateral_clad, wavelength_nm - d_lambda, m)
    dN_dlambda = (N_p - N_m) / (2 * d_lambda)
    n_group = N_eff - wavelength_nm * dN_dlambda

    return EIMResult(
        n_clad=n_clad,
        wavelength_nm=wavelength_nm,
        n_vertical=n1,
        n_eff_2d=N_eff,
        gamma_fluid=gamma_fluid,
        gamma_core=gamma_core,
        gamma_sub=gamma_sub,
        mode_order=mode_order,
        resonance_wavelength_nm=lam_res,
        n_group=n_group,
    )


def bulk_sensitivity_sweep(
    n_clad_values,
    wavelength_nm: float = 1550.0,
    **kwargs,
):
    """Run the EIM solve across a cladding-index sweep (bulk RI calibration
    sweep, mirrors the parametric sweep in COMSOL_DESIGN_SPEC.md section 3.5).

    Resolves the ring azimuthal mode order m_ring once, from the first
    sweep point, and holds it fixed for every subsequent point (see the
    docstring of ``two_d_effective_index`` for why this matters -- letting
    each point round to its own nearest integer silently corrupts the
    fitted sensitivity).
    """
    n_clad_values = list(n_clad_values)
    if not n_clad_values:
        return []
    first = two_d_effective_index(n_clad_values[0], wavelength_nm, **kwargs)
    results = [first]
    for n in n_clad_values[1:]:
        results.append(
            two_d_effective_index(n, wavelength_nm, ring_mode_order=first.mode_order, **kwargs)
        )
    return results


def fit_bulk_sensitivity_nm_per_riu(results) -> float:
    """Bulk sensitivity S = d(lambda_res)/d(n_clad) in nm/RIU."""
    n = np.array([r.n_clad for r in results], dtype=float)
    lam = np.array([r.resonance_wavelength_nm for r in results], dtype=float)
    return float(np.polyfit(n, lam, 1)[0])


def check_single_mode(
    h_nm: float,
    n_core: float,
    n_sub: float,
    n_clad: float,
    wavelength_nm: float,
) -> bool:
    """True when the vertical slab is single-mode (TE0 guided, TE1 cutoff)."""
    te0 = solve_te_slab(h_nm, n_core, n_sub, n_clad, wavelength_nm, m=0)
    te1 = solve_te_slab(h_nm, n_core, n_sub, n_clad, wavelength_nm, m=1)
    return te0 is not None and te1 is None