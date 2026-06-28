#!/usr/bin/env python3
"""Verify embedded reference datasets and print literature anchors."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.materials.ri_database import load_device_spec, load_refractive_indices, load_sucrose_calibration
from src.physics.ring_resonator import RingResonator, RingResonatorParams


def main() -> None:
    ri = load_refractive_indices()
    sucrose = load_sucrose_calibration()
    cognetti = load_device_spec("cognetti")
    bryan = load_device_spec("bryan")

    print("=== Reference data inventory ===\n")
    print(f"Materials in RI database: {len(ri['materials'])}")
    print(f"Sucrose calibration points: {len(sucrose)} (ICUMSA)")
    print(f"Cognetti platform: {cognetti['platform']}")
    print(f"  DOI: {cognetti['reference']['doi']}")
    print(f"  IL-6 LOD: {cognetti['limits_of_detection_ng_per_mL']['IL-6']} ng/mL")
    print(f"Bryan ACS Sensors bulk sensitivity: {bryan['bulk_sensitivity_nm_per_RIU']['mean']} nm/RIU")

    print("\n=== Ring resonator presets ===")
    for anchor in ("butko2024", "bryan2023", "cognetti2023"):
        ring = RingResonator(RingResonatorParams.from_literature(anchor))  # type: ignore[arg-type]
        lod = ring.limit_of_detection_RIU(wavelength_resolution_pm=1.0)
        print(
            f"  {anchor}: S={ring.params.bulk_sensitivity_nm_per_RIU} nm/RIU, "
            f"Q={ring.params.Q_factor:.2e}, LOD~{lod:.2e} RIU @ 1 pm resolution"
        )


if __name__ == "__main__":
    main()
