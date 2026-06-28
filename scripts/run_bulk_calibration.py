#!/usr/bin/env python3
"""Run bulk sucrose calibration simulation (ICUMSA data + literature SiN rings)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.simulation.tissue_chip_sim import simulate_bulk_sucrose_calibration


def main() -> None:
    parser = argparse.ArgumentParser(description="Bulk sucrose RI calibration simulation")
    parser.add_argument(
        "--anchor",
        choices=["bryan2023", "butko2024", "cognetti2023"],
        default="bryan2023",
        help="Literature device preset",
    )
    parser.add_argument("--json", action="store_true", help="Print JSON output")
    args = parser.parse_args()

    result = simulate_bulk_sucrose_calibration(anchor=args.anchor)
    if args.json:
        print(json.dumps(result, indent=2))
        return

    print(f"Bulk calibration — anchor: {args.anchor}")
    print(f"Sensitivity: {result['sensitivity_nm_per_RIU']} nm/RIU")
    print(f"{'C%':>6}  {'n_D20':>8}  {'dlam_nm':>10}")
    for c, n, dlam in zip(
        result["concentration_wt_percent"],
        result["refractive_index"],
        result["resonance_shift_nm"],
    ):
        print(f"{c:6.1f}  {n:8.5f}  {dlam:10.4f}")


if __name__ == "__main__":
    main()
