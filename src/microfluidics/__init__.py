"""Dual-channel tissue-chip microfluidics and diffusion FEM."""

from .diffusion_fem import DiffusionFEMResult, TissueChipDiffusionSolver
from .geometry import TissueChipGeometry, geometry_from_cognetti

__all__ = [
    "TissueChipGeometry",
    "geometry_from_cognetti",
    "TissueChipDiffusionSolver",
    "DiffusionFEMResult",
]
