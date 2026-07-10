"""Physics validation tests for src/physics/mode_solver.py.

These are not just "does it run" tests -- each one checks a known
physical limit or a cross-check against an independent literature value,
which is what makes the mode solver defensible as a COMSOL replacement/
cross-check rather than a black box.
"""

import numpy as np
import pytest

from src.physics.mode_solver import (
    solve_te_slab,
    slab_confinement_factors,
    two_d_effective_index,
    bulk_sensitivity_sweep,
    fit_bulk_sensitivity_nm_per_riu,
    check_single_mode,
)

WAVELENGTH = 1550.0
H_CORE = 220.0
N_CORE = 1.98
N_BOX = 1.444
N_WATER = 1.318


def test_vertical_mode_index_between_cladding_and_core():
    """n_eff must lie strictly between the highest cladding index and the
    core index -- a basic guided-mode sanity bound."""
    n_eff = solve_te_slab(H_CORE, N_CORE, N_BOX, N_WATER, WAVELENGTH, m=0)
    assert n_eff is not None
    assert N_BOX < n_eff < N_CORE


def test_vertical_single_mode_operation():
    """The 220 nm SiN film at 1550 nm must be vertically single-mode
    (TE1 below cutoff) -- this is a real design requirement for clean
    ring-resonator spectra, not previously checked anywhere in the repo."""
    assert check_single_mode(H_CORE, N_CORE, N_BOX, N_WATER, WAVELENGTH) is True


def test_confinement_factors_sum_to_one():
    n_eff = solve_te_slab(H_CORE, N_CORE, N_BOX, N_WATER, WAVELENGTH, m=0)
    gs, gc, gf = slab_confinement_factors(H_CORE, N_CORE, N_BOX, N_WATER, WAVELENGTH, n_eff)
    assert gs + gc + gf == pytest.approx(1.0, abs=1e-9)
    assert 0 < gf < 1  # some field must reach the analyte for biosensing to work at all


def test_thicker_film_increases_core_confinement():
    """Physical monotonicity check: a thicker guiding film pulls more
    field into the core and less into the evanescent cladding tail."""
    n_thin = solve_te_slab(150.0, N_CORE, N_BOX, N_WATER, WAVELENGTH, m=0)
    n_thick = solve_te_slab(300.0, N_CORE, N_BOX, N_WATER, WAVELENGTH, m=0)
    _, _, gf_thin = slab_confinement_factors(150.0, N_CORE, N_BOX, N_WATER, WAVELENGTH, n_thin)
    _, _, gf_thick = slab_confinement_factors(300.0, N_CORE, N_BOX, N_WATER, WAVELENGTH, n_thick)
    assert gf_thick < gf_thin
    assert n_thick > n_thin  # thicker film -> higher effective index, approaching n_core


def test_bulk_sensitivity_within_literature_envelope():
    """The independently-derived S_bulk should land within (or very close
    to) the 100-180 nm/RIU envelope spanned by the three literature
    anchors for chemically similar SiN strip geometries."""
    results = bulk_sensitivity_sweep([1.318, 1.320, 1.322, 1.324, 1.326])
    S = fit_bulk_sensitivity_nm_per_riu(results)
    assert 90.0 < S < 200.0


def test_resonance_shift_direction():
    """Increasing cladding RI must red-shift the resonance (physical
    sign convention check) -- catches accidental sign errors in the
    perturbation/EIM chain."""
    r_low = two_d_effective_index(1.318, WAVELENGTH)
    r_high = two_d_effective_index(1.326, WAVELENGTH)
    assert r_high.resonance_wavelength_nm > r_low.resonance_wavelength_nm


def test_group_index_exceeds_effective_index():
    """Normal dispersion in this wavelength range means n_group > n_eff
    (n_g = n_eff - lambda dn_eff/dlambda, with dn_eff/dlambda < 0)."""
    r = two_d_effective_index(1.318, WAVELENGTH)
    assert r.n_group > r.n_eff_2d


def test_no_guided_mode_when_cladding_index_too_high():
    """If cladding index exceeds core index, there is no guided mode --
    solver should return None rather than a spurious root."""
    n_eff = solve_te_slab(H_CORE, N_CORE, N_BOX, n_clad=2.5, wavelength_nm=WAVELENGTH, m=0)
    assert n_eff is None
