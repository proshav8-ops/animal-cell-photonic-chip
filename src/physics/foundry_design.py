"""Foundry-ready SiN microring design parameters and COMSOL export helpers."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DATA_ROOT = Path(__file__).resolve().parents[2] / "data"


@dataclass(frozen=True)
class WaveguideGeometry:
    width_um: float
    height_nm: float
    n_core: float
    n_clad_sio2: float
    n_clad_fluid: float


@dataclass(frozen=True)
class MicroringGeometry:
    radius_um: float
    coupling_gap_nm: float
    waveguide: WaveguideGeometry
    wavelength_nm: float = 1550.0

    @property
    def circumference_um(self) -> float:
        return 2.0 * np.pi * self.radius_um

    @property
    def optical_path_length_um(self) -> float:
        return self.circumference_um

    def estimate_fsr_nm(self, n_group: float = 1.85) -> float:
        L_m = self.circumference_um * 1e-6
        return self.wavelength_nm**2 / (n_group * L_m * 1e9)

    def estimate_mode_order(self, n_eff: float = 1.72) -> int:
        return int(round(n_eff * self.circumference_um * 1e3 / self.wavelength_nm))

    def resonance_wavelength_nm(self, n_eff: float = 1.72, mode_order: int | None = None) -> float:
        m = mode_order if mode_order is not None else self.estimate_mode_order(n_eff)
        path_nm = self.circumference_um * 1e3
        return n_eff * path_nm / m


def load_foundry_spec() -> dict:
    path = DATA_ROOT / "materials" / "foundry_design_spec.json"
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def geometry_from_spec() -> MicroringGeometry:
    spec = load_foundry_spec()
    stack = spec["layer_stack"]
    ring = spec["microring"]
    wg = WaveguideGeometry(
        width_um=ring["waveguide_width_um"],
        height_nm=ring["waveguide_height_nm"],
        n_core=stack["waveguide_core"]["n_at_1550nm"],
        n_clad_sio2=stack["BOX"]["n_at_1550nm"],
        n_clad_fluid=stack["fluidic_cladding"]["n_at_1550nm"],
    )
    return MicroringGeometry(
        radius_um=ring["radius_um"],
        coupling_gap_nm=ring["coupling_gap_nm"],
        waveguide=wg,
        wavelength_nm=spec["_meta"]["wavelength_nm"],
    )


def comsol_parameter_table() -> list[dict]:
    """Parameters to enter in COMSOL Global Definitions > Parameters."""
    spec = load_foundry_spec()
    ring = spec["microring"]
    stack = spec["layer_stack"]
    geom2d = spec["comsol_study"]["geometry_2d_cross_section"]
    return [
        {"name": "lambda0", "value": spec["_meta"]["wavelength_nm"], "unit": "nm"},
        {"name": "f0", "value": "c_const/lambda0", "unit": "Hz", "notes": "expression in COMSOL"},
        {"name": "w_domain", "value": geom2d["w_domain_um"], "unit": "um"},
        {"name": "w_wg", "value": ring["waveguide_width_um"], "unit": "um"},
        {"name": "h_wg", "value": ring["waveguide_height_nm"], "unit": "nm"},
        {"name": "h_BOX", "value": stack["BOX"]["thickness_um"], "unit": "um"},
        {"name": "h_clad", "value": geom2d["h_clad_um"], "unit": "um"},
        {"name": "h_fluid", "value": geom2d["h_fluid_um"], "unit": "um"},
        {"name": "R_ring", "value": ring["radius_um"], "unit": "um"},
        {"name": "gap", "value": ring["coupling_gap_nm"], "unit": "nm"},
        {"name": "n_SiN", "value": stack["waveguide_core"]["n_at_1550nm"], "unit": "1"},
        {"name": "n_SiO2", "value": stack["BOX"]["n_at_1550nm"], "unit": "1"},
        {"name": "n_fluid", "value": stack["fluidic_cladding"]["n_at_1550nm"], "unit": "1"},
    ]


def export_comsol_sweep_template(output_path: Path) -> Path:
    """CSV sweep from the EIM mode solver (cross-check with COMSOL FEM)."""
    from src.physics.mode_solver import bulk_sensitivity_sweep

    spec = load_foundry_spec()
    n_values = spec["comsol_study"]["parametric_sweep"]["n_clad"]
    geom = geometry_from_spec()

    results = bulk_sensitivity_sweep(
        n_values,
        wavelength_nm=geom.wavelength_nm,
        h_nm=geom.waveguide.height_nm,
        w_nm=geom.waveguide.width_um * 1000.0,
        n_core=geom.waveguide.n_core,
        n_box=geom.waveguide.n_clad_sio2,
        n_lateral_clad=geom.waveguide.n_clad_sio2,
        ring_radius_um=geom.radius_um,
    )

    rows = ["n_clad,n_eff_2d,gamma_fluid,resonance_nm"]
    for r in results:
        rows.append(f"{r.n_clad},{r.n_eff_2d:.6f},{r.gamma_fluid:.5f},{r.resonance_wavelength_nm:.4f}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return output_path


def design_summary() -> dict:
    spec = load_foundry_spec()
    geom = geometry_from_spec()
    return {
        "ring_radius_um": geom.radius_um,
        "coupling_gap_nm": geom.coupling_gap_nm,
        "waveguide_um_x_nm": f"{geom.waveguide.width_um} x {geom.waveguide.height_nm}",
        "estimated_fsr_nm": round(geom.estimate_fsr_nm(), 3),
        "mode_order": geom.estimate_mode_order(),
        "resonance_nm_at_n_eff_1.72": round(geom.resonance_wavelength_nm(), 3),
        "multiplex_channels": spec["multiplex"]["channel_count"],
        "die_mm": spec["die_size_mm"],
        "target_sensitivity_nm_per_RIU": spec["microring"]["target_bulk_sensitivity_nm_per_RIU"],
    }
