"""Dual-channel microfluidic geometry (Cognetti 2023 tissue chip template)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class TissueChipGeometry:
    """Cross-section dimensions for apical / membrane / basal stack."""

    channel_length_mm: float = 10.0
    channel_width_mm: float = 1.0
    apical_height_um: float = 200.0
    basal_height_um: float = 100.0
    membrane_thickness_um: float = 0.1
    pore_diameter_nm: float = 30.0
    porosity: float = 0.25
    tortuosity: float = 2.0

    @property
    def total_height_um(self) -> float:
        return self.apical_height_um + self.basal_height_um + self.membrane_thickness_um

    @property
    def membrane_diffusivity_factor(self) -> float:
        """Effective diffusion reduction in nanoporous SiN (Bruggeman-style)."""
        eps = self.porosity
        tau = self.tortuosity
        return eps / tau

    def layer_bounds_um(self) -> dict[str, tuple[float, float]]:
        """Y-intervals (basal bottom = 0) for each region."""
        h_basal = self.basal_height_um
        h_mem = self.membrane_thickness_um
        h_apical = self.apical_height_um
        return {
            "basal": (0.0, h_basal),
            "membrane": (h_basal, h_basal + h_mem),
            "apical": (h_basal + h_mem, h_basal + h_mem + h_apical),
        }

    def mesh_shape(self, dx_um: float = 10.0, dy_um: float = 2.0) -> tuple[int, int]:
        nx = max(4, int(self.channel_width_mm * 1000 / dx_um))
        ny = max(8, int(self.total_height_um / dy_um))
        return nx, ny

    def to_plotly_cross_section(self) -> dict:
        """Rectangles for dashboard schematic (normalized x)."""
        bounds = self.layer_bounds_um()
        total = self.total_height_um
        layers = []
        colors = {"basal": "#4C78A8", "membrane": "#F58518", "apical": "#54A24B"}
        for name, (y0, y1) in bounds.items():
            layers.append({
                "name": name,
                "y0_frac": y0 / total,
                "y1_frac": y1 / total,
                "color": colors[name],
            })
        return {"layers": layers, "total_height_um": total}


def geometry_from_cognetti() -> TissueChipGeometry:
    """Default geometry aligned with Cognetti/SiMPore NPN membrane platform."""
    return TissueChipGeometry(
        membrane_thickness_um=0.1,
        pore_diameter_nm=30.0,
        porosity=0.25,
        tortuosity=2.0,
    )
