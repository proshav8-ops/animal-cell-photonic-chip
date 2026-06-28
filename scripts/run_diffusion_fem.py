#!/usr/bin/env python3
"""Run 2D diffusion FEM for dual-channel tissue chip."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.microfluidics import TissueChipDiffusionSolver, geometry_from_cognetti


def main() -> None:
    parser = argparse.ArgumentParser(description="Dual-channel diffusion FEM")
    parser.add_argument("--hours", type=float, default=2.0)
    parser.add_argument("--secretion", type=float, default=5.0, help="ng/mL/s in apical")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()

    geom = geometry_from_cognetti()
    solver = TissueChipDiffusionSolver(geometry=geom, nx=40, ny=60)
    result = solver.solve(
        duration_s=args.hours * 3600,
        dt_s=30.0,
        secretion_rate_ng_per_mL_per_s=args.secretion,
        secretion_onset_s=600.0,
    )

    peak = float(result.sensor_concentration.max())
    print("Dual-channel diffusion FEM (Cognetti geometry)")
    print(f"  Duration: {args.hours} h")
    print(f"  Peak sensor concentration: {peak:.3f} ng/mL")
    print(f"  Membrane D factor: {geom.membrane_diffusivity_factor:.3f}")

    if args.plot:
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        t_h = result.time_s / 3600
        axes[0].plot(t_h, result.sensor_concentration, label="basal sensor")
        axes[0].plot(t_h, result.apical_mean_concentration, "--", label="apical mean")
        axes[0].set_xlabel("Time (h)")
        axes[0].set_ylabel("Concentration (ng/mL)")
        axes[0].legend()
        axes[0].set_title("Transient diffusion")

        X, Y = np.meshgrid(result.x_um, result.y_um)

        im = axes[1].pcolormesh(X, Y, result.final_field, shading="auto", cmap="viridis")
        axes[1].set_xlabel("x (um)")
        axes[1].set_ylabel("y (um)")
        axes[1].set_title("Final concentration field")
        fig.colorbar(im, ax=axes[1], label="ng/mL")
        fig.tight_layout()
        out = ROOT / "outputs" / "diffusion_fem.png"
        fig.savefig(out, dpi=150)
        print(f"  Plot: {out}")


if __name__ == "__main__":
    main()
