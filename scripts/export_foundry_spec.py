#!/usr/bin/env python3
"""Export foundry design summary and COMSOL sweep template."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.physics.foundry_design import (
    comsol_parameter_table,
    design_summary,
    export_comsol_sweep_template,
    geometry_from_spec,
)


def main() -> None:
    out_dir = ROOT / "outputs"
    out_dir.mkdir(exist_ok=True)

    summary = design_summary()
    geom = geometry_from_spec()
    sweep_path = export_comsol_sweep_template(out_dir / "comsol_sweep_template.csv")

    print("=== Foundry Design Summary ===")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    print("\n=== COMSOL Global Parameters ===")
    for row in comsol_parameter_table():
        print(f"  {row['name']} = {row['value']} [{row['unit']}]")

    print(f"\n  Ring circumference: {geom.circumference_um:.2f} um")
    print(f"  Estimated FSR: {geom.estimate_fsr_nm():.3f} nm")

    summary_path = out_dir / "foundry_design_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nWrote {summary_path}")
    print(f"Wrote {sweep_path}")


if __name__ == "__main__":
    main()
