#!/usr/bin/env python3
"""Simulate LPS-stimulated cytokine secretion on photonic tissue chip."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.biology.cytokine_assay import lod_ng_per_mL
from src.simulation.tissue_chip_sim import simulate_lps_cytokine_response


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cytokine", default="IL-6", choices=["IL-6", "IL-1beta"])
    parser.add_argument("--hours", type=float, default=12.0)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()

    result = simulate_lps_cytokine_response(duration_hours=args.hours, cytokine=args.cytokine)
    peak_conc = float(result.refractive_index.max())
    peak_shift = float(result.resonance_wavelength_nm.max() - result.resonance_wavelength_nm[0])
    lod = lod_ng_per_mL(args.cytokine)

    print(f"LPS cytokine response — {args.cytokine}")
    print(f"  Literature LOD: {lod} ng/mL (Cognetti et al. 2023)")
    print(f"  Peak modeled concentration: {peak_conc:.2f} ng/mL")
    print(f"  Peak Δλ: {peak_shift:.4f} nm")
    print(f"  Sampling: ~19 s (Cognetti photonic readout)")

    if args.plot:
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(8, 4))
        ax.plot(result.time_hours, result.resonance_wavelength_noisy_nm, "k.", ms=4)
        ax.set_xlabel("Time after LPS (h)")
        ax.set_ylabel("Resonance wavelength (nm)")
        ax.set_title(f"{args.cytokine} — photonic tissue chip simulation")
        out = ROOT / "outputs" / f"lps_{args.cytokine.replace('-', '').lower()}.png"
        out.parent.mkdir(exist_ok=True)
        fig.savefig(out, dpi=150)
        print(f"  Plot saved: {out}")


if __name__ == "__main__":
    main()
