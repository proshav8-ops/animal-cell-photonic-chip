#!/usr/bin/env python3
"""Simulate 16HBE monolayer barrier formation on a microring."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.simulation.tissue_chip_sim import simulate_barrier_formation


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hours", type=float, default=72.0)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()

    result = simulate_barrier_formation(duration_hours=args.hours)
    delta_n = result.refractive_index[-1] - result.refractive_index[0]
    delta_lambda = result.resonance_wavelength_nm[-1] - result.resonance_wavelength_nm[0]

    print("Barrier formation simulation (16HBE on SiN microring)")
    print(f"  Duration: {args.hours} h")
    print(f"  Δn (cladding): {delta_n:.5f} RIU")
    print(f"  Δλ (resonance): {delta_lambda:.4f} nm")
    print(f"  Final λ_res: {result.resonance_wavelength_nm[-1]:.4f} nm")

    if args.plot:
        import matplotlib.pyplot as plt

        fig, ax1 = plt.subplots(figsize=(8, 4))
        ax1.plot(result.time_hours, result.refractive_index, "b-", label="cladding n")
        ax1.set_xlabel("Time (h)")
        ax1.set_ylabel("Refractive index")
        ax2 = ax1.twinx()
        ax2.plot(result.time_hours, result.resonance_wavelength_noisy_nm, "r.", ms=3, label="λ_res (noisy)")
        ax2.set_ylabel("Resonance wavelength (nm)")
        fig.suptitle("Monolayer formation — Cognetti-style tissue chip")
        fig.tight_layout()
        out = ROOT / "outputs" / "barrier_formation.png"
        out.parent.mkdir(exist_ok=True)
        fig.savefig(out, dpi=150)
        print(f"  Plot saved: {out}")


if __name__ == "__main__":
    main()
