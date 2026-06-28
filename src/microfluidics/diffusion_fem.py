"""2D finite-difference diffusion FEM for dual-channel tissue chip.

Solves transient diffusion with region-dependent diffusivity:
  dc/dt = div(D grad c) + S

Regions: basal channel, nanoporous membrane, apical channel (Cognetti layout).
Reference D for IL-6 in PBS ~ 8e-11 m^2/s; use 3e-10 m^2/s as order-of-magnitude
for small cytokines in media at 37 C.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from src.microfluidics.geometry import TissueChipGeometry


@dataclass
class DiffusionFEMResult:
    time_s: np.ndarray
    sensor_concentration: np.ndarray
    apical_mean_concentration: np.ndarray
    final_field: np.ndarray
    x_um: np.ndarray
    y_um: np.ndarray
    geometry: TissueChipGeometry


class TissueChipDiffusionSolver:
    """Implicit backward-Euler 2D diffusion on structured grid."""

    def __init__(
        self,
        geometry: TissueChipGeometry | None = None,
        D_aqueous_m2_per_s: float = 3e-10,
        nx: int | None = None,
        ny: int | None = None,
    ) -> None:
        self.geometry = geometry or TissueChipGeometry()
        if nx is None or ny is None:
            nx_auto, ny_auto = self.geometry.mesh_shape()
            nx = nx or nx_auto
            ny = ny or ny_auto
        self.nx = nx
        self.ny = ny
        self.D_aqueous = D_aqueous_m2_per_s
        self._build_grid()

    def _build_grid(self) -> None:
        g = self.geometry
        self.dx = g.channel_width_mm * 1e-3 / (self.nx - 1)
        self.dy = g.total_height_um * 1e-6 / (self.ny - 1)
        self.x_um = np.linspace(0, g.channel_width_mm * 1000, self.nx)
        self.y_um = np.linspace(0, g.total_height_um, self.ny)
        self.D_field = self._diffusivity_field()
        self.laplacian = self._build_laplacian()

    def _diffusivity_field(self) -> np.ndarray:
        g = self.geometry
        bounds = g.layer_bounds_um()
        D = np.zeros((self.ny, self.nx))
        y = self.y_um
        D_aq = self.D_aqueous
        D_mem = D_aq * g.membrane_diffusivity_factor
        for j, yj in enumerate(y):
            if yj <= bounds["basal"][1]:
                D[j, :] = D_aq
            elif yj <= bounds["membrane"][1]:
                D[j, :] = D_mem
            else:
                D[j, :] = D_aq
        return D

    def _build_laplacian(self) -> sparse.csr_matrix:
        nx, ny = self.nx, self.ny
        dx, dy = self.dx, self.dy
        N = nx * ny
        rows, cols, data = [], [], []

        def idx(i: int, j: int) -> int:
            return j * nx + i

        for j in range(ny):
            for i in range(nx):
                k = idx(i, j)
                Dc = self.D_field[j, i]
                # Neumann (zero-flux) boundaries: mirror ghost cells
                i_w = max(i - 1, 0)
                i_e = min(i + 1, nx - 1)
                j_s = max(j - 1, 0)
                j_n = min(j + 1, ny - 1)
                D_w = 0.5 * (Dc + self.D_field[j, i_w])
                D_e = 0.5 * (Dc + self.D_field[j, i_e])
                D_s = 0.5 * (Dc + self.D_field[j_s, i])
                D_n = 0.5 * (Dc + self.D_field[j_n, i])
                coeff = (
                    -(D_w + D_e) / dx**2
                    - (D_s + D_n) / dy**2
                )
                rows.append(k)
                cols.append(k)
                data.append(coeff)
                for nbr, D_face, dist in (
                    (idx(i_w, j), D_w, dx),
                    (idx(i_e, j), D_e, dx),
                    (idx(i, j_s), D_s, dy),
                    (idx(i, j_n), D_n, dy),
                ):
                    rows.append(k)
                    cols.append(nbr)
                    data.append(D_face / dist**2)

        return sparse.csr_matrix((data, (rows, cols)), shape=(N, N))

    def _apical_mask(self) -> np.ndarray:
        bounds = self.geometry.layer_bounds_um()["apical"]
        return (self.y_um >= bounds[0]) & (self.y_um <= bounds[1])

    def _basal_sensor_indices(self) -> np.ndarray:
        """Bottom row of basal channel (photonic sensor surface)."""
        y0 = self.geometry.layer_bounds_um()["basal"][0]
        j = int(np.argmin(np.abs(self.y_um - y0)))
        return np.array([j * self.nx + i for i in range(self.nx)])

    def solve(
        self,
        duration_s: float,
        dt_s: float,
        secretion_rate_ng_per_mL_per_s: float = 0.0,
        secretion_onset_s: float = 0.0,
        initial_concentration: float = 0.0,
    ) -> DiffusionFEMResult:
        nx, ny = self.nx, self.ny
        N = nx * ny
        n_steps = max(1, int(np.ceil(duration_s / dt_s)))
        times = np.linspace(0, duration_s, n_steps + 1)
        c = np.full(N, initial_concentration, dtype=float)
        apical_idx = np.where(self._apical_mask())[0]
        sensor_idx = self._basal_sensor_indices()

        sensor_trace = np.zeros(len(times))
        apical_trace = np.zeros(len(times))
        sensor_trace[0] = c[sensor_idx].mean()
        apical_trace[0] = c[apical_idx].mean()

        M = sparse.eye(N) - dt_s * self.laplacian

        for step in range(1, len(times)):
            t = times[step]
            source = np.zeros(N)
            if secretion_rate_ng_per_mL_per_s > 0 and t >= secretion_onset_s:
                # Uniform source in apical fluid (ng/mL/s -> same units)
                vol_scale = 1.0 / max(len(apical_idx), 1)
                source[apical_idx] = secretion_rate_ng_per_mL_per_s * vol_scale
            rhs = c + dt_s * source
            c = spsolve(M, rhs)
            c = np.clip(c, 0.0, None)
            sensor_trace[step] = c[sensor_idx].mean()
            apical_trace[step] = c[apical_idx].mean()

        field = c.reshape(ny, nx)
        return DiffusionFEMResult(
            time_s=times,
            sensor_concentration=sensor_trace,
            apical_mean_concentration=apical_trace,
            final_field=field,
            x_um=self.x_um,
            y_um=self.y_um,
            geometry=self.geometry,
        )
