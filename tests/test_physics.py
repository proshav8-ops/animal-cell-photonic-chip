"""Tests for photonic tissue-chip physics and reference data."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.chemistry.protein_solution import protein_solution_ri
from src.materials.ri_database import load_sucrose_calibration, sucrose_ri_at_20C
from src.physics.ring_resonator import RingResonator, RingResonatorParams
from src.simulation.tissue_chip_sim import simulate_bulk_sucrose_calibration


def test_sucrose_monotonic():
    df = load_sucrose_calibration()
    n = df["refractive_index_nD20"].values
    assert np.all(np.diff(n) > 0)


def test_barer_protein_ri():
    n = protein_solution_ri(10.0)  # 10 g/dL
    assert 1.35 < n < 1.36


def test_ring_shift_linear():
    ring = RingResonator(RingResonatorParams(bulk_sensitivity_nm_per_RIU=100.0))
    assert ring.resonance_shift_nm(0.01) == pytest.approx(1.0)


def test_bryan_sucrose_shift_order_of_magnitude():
    result = simulate_bulk_sucrose_calibration(anchor="bryan2023")
    shift_10pct = result["resonance_shift_nm"][-1]
    # Bryan reports ~2.4 nm shift at 10% sucrose
    assert 1.5 < shift_10pct < 3.5


def test_literature_lod_butko():
    ring = RingResonator(RingResonatorParams.from_literature("butko2024"))
    # Butko 2024 reports device LOD ~7.99e-4 RIU (~30 pm effective resolution)
    lod = ring.limit_of_detection_RIU(wavelength_resolution_pm=30.0)
    assert 5e-4 < lod < 1.2e-3
