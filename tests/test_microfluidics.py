"""Tests for microfluidics FEM and foundry design."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.microfluidics import TissueChipDiffusionSolver, geometry_from_cognetti
from src.physics.foundry_design import design_summary, geometry_from_spec


def test_geometry_layers_sum():
    g = geometry_from_cognetti()
    bounds = g.layer_bounds_um()
    assert bounds["basal"][0] == 0.0
    assert bounds["apical"][1] == pytest.approx(g.total_height_um)


def test_diffusion_fem_increases_at_sensor():
    solver = TissueChipDiffusionSolver(nx=20, ny=30)
    result = solver.solve(
        duration_s=3600,
        dt_s=60.0,
        secretion_rate_ng_per_mL_per_s=10.0,
        secretion_onset_s=0.0,
    )
    assert result.sensor_concentration[-1] > result.sensor_concentration[0]


def test_diffusion_field_nonnegative():
    solver = TissueChipDiffusionSolver(nx=15, ny=25)
    result = solver.solve(duration_s=600, dt_s=30.0, secretion_rate_ng_per_mL_per_s=5.0)
    assert np.all(result.final_field >= 0)


def test_foundry_fsr_reasonable():
    geom = geometry_from_spec()
    fsr = geom.estimate_fsr_nm()
    assert 2.0 < fsr < 5.0


def test_design_summary_keys():
    s = design_summary()
    assert "ring_radius_um" in s
    assert s["multiplex_channels"] == 28
