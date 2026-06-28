"""
Streamlit dashboard — Animal Cell on Photonic Chip.

Pages: Overview, Bulk Calibration, Barrier Formation, LPS Response,
       Diffusion FEM, Foundry Design.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from src.biology.cytokine_assay import lod_ng_per_mL
from src.instrumentation.noise_model import add_measurement_noise
from src.materials.ri_database import load_device_spec, load_sucrose_calibration
from src.microfluidics import TissueChipDiffusionSolver, geometry_from_cognetti
from src.physics.foundry_design import comsol_parameter_table, design_summary, geometry_from_spec
from src.physics.ring_resonator import RingResonator, RingResonatorParams
from src.simulation.tissue_chip_sim import (
    simulate_barrier_formation,
    simulate_bulk_sucrose_calibration,
    simulate_lps_cytokine_response,
)

ROOT = Path(__file__).resolve().parent

st.set_page_config(
    page_title="Animal Cell Photonic Chip",
    page_icon="🔬",
    layout="wide",
)

PAGES = [
    "Overview",
    "Bulk Calibration",
    "Barrier Formation",
    "LPS Response",
    "Diffusion FEM",
    "Foundry Design",
]


def _ring_spectrum_figure(ring: RingResonator, delta_n: float = 0.0) -> go.Figure:
    lam0 = ring.resonance_wavelength_nm
    shift = ring.resonance_shift_nm(delta_n)
    wl = np.linspace(lam0 - 0.15, lam0 + 0.15, 400)
    T = ring.transmission(wl, lambda0_nm=lam0 + shift)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=wl, y=T, mode="lines", name="Transmission", line=dict(color="#4C78A8")))
    fig.add_vline(x=lam0 + shift, line_dash="dash", line_color="#E45756", annotation_text="resonance")
    fig.update_layout(
        title=f"Microring transmission (dn={delta_n:.4f} RIU)",
        xaxis_title="Wavelength (nm)",
        yaxis_title="Transmission",
        template="plotly_white",
        height=400,
    )
    return fig


def page_overview() -> None:
    st.title("Animal Cell on Photonic Chip")
    st.markdown(
        "Live mammalian cell culture + **Si₃N₄ microring** label-free sensing. "
        "Parameters anchored to [Cognetti *Lab Chip* 2023](https://doi.org/10.1039/D2LC00864E), "
        "[Bryan *ACS Sensors* 2023](https://doi.org/10.1021/acssensors.2c02276), "
        "and [Butko *Appl. Sci.* 2024](https://doi.org/10.3390/app14146082)."
    )
    cognetti = load_device_spec("cognetti")
    summary = design_summary()

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Multiplex channels", summary["multiplex_channels"])
    c2.metric("Ring radius", f"{summary['ring_radius_um']} um")
    c3.metric("IL-6 LOD", f"{cognetti['limits_of_detection_ng_per_mL']['IL-6']} ng/mL")
    c4.metric("Target S_bulk", f"{summary['target_sensitivity_nm_per_RIU']} nm/RIU")

    geom = geometry_from_cognetti()
    schematic = geom.to_plotly_cross_section()
    fig = go.Figure()
    for layer in schematic["layers"]:
        fig.add_shape(
            type="rect", x0=0, x1=1, y0=layer["y0_frac"], y1=layer["y1_frac"],
            fillcolor=layer["color"], opacity=0.7, line_width=1,
        )
        fig.add_annotation(
            x=0.5, y=(layer["y0_frac"] + layer["y1_frac"]) / 2,
            text=layer["name"], showarrow=False, font=dict(color="white"),
        )
    fig.update_layout(
        title="Dual-channel cross-section (Cognetti layout)",
        xaxis=dict(visible=False), yaxis=dict(title="Height (normalized)", range=[0, 1]),
        height=300, template="plotly_white",
    )
    st.plotly_chart(fig, use_container_width=True)


def page_bulk_calibration() -> None:
    st.header("Bulk sucrose calibration")
    anchor = st.selectbox("Literature device preset", ["bryan2023", "butko2024", "cognetti2023"])
    result = simulate_bulk_sucrose_calibration(anchor=anchor)

    df = pd.DataFrame({
        "sucrose_wt_percent": result["concentration_wt_percent"],
        "n_D20": result["refractive_index"],
        "delta_lambda_nm": result["resonance_shift_nm"],
    })
    fig = make_subplots(specs=[[{"secondary_y": True}]])
    fig.add_trace(go.Scatter(x=df["sucrose_wt_percent"], y=df["n_D20"], name="n (ICUMSA)"), secondary_y=False)
    fig.add_trace(go.Scatter(x=df["sucrose_wt_percent"], y=df["delta_lambda_nm"], name="delta_lambda", line=dict(dash="dash")), secondary_y=True)
    fig.update_xaxes(title_text="Sucrose (wt%)")
    fig.update_yaxes(title_text="Refractive index", secondary_y=False)
    fig.update_yaxes(title_text="Resonance shift (nm)", secondary_y=True)
    fig.update_layout(title=f"Bulk calibration — {result['sensitivity_nm_per_RIU']} nm/RIU", template="plotly_white", height=450)
    st.plotly_chart(fig, use_container_width=True)
    st.dataframe(df, use_container_width=True)

    ring = RingResonator(RingResonatorParams.from_literature(anchor))  # type: ignore[arg-type]
    dn10 = df["n_D20"].iloc[-1] - df["n_D20"].iloc[0]
    st.plotly_chart(_ring_spectrum_figure(ring, delta_n=dn10), use_container_width=True)


def page_barrier_formation() -> None:
    st.header("16HBE barrier formation")
    hours = st.slider("Culture duration (h)", 24, 120, 72)
    seed = st.number_input("Noise seed", 0, 999, 1)
    res = simulate_barrier_formation(duration_hours=float(hours), seed=int(seed))

    fig = make_subplots(specs=[[{"secondary_y": True}]])
    fig.add_trace(go.Scatter(x=res.time_hours, y=res.refractive_index, name="cladding n"), secondary_y=False)
    fig.add_trace(go.Scatter(x=res.time_hours, y=res.resonance_wavelength_noisy_nm, mode="markers", name="lambda_res", marker=dict(size=4)), secondary_y=True)
    fig.update_xaxes(title_text="Time (h)")
    fig.update_yaxes(title_text="Refractive index", secondary_y=False)
    fig.update_yaxes(title_text="Resonance wavelength (nm)", secondary_y=True)
    fig.update_layout(title="Monolayer formation on microring", template="plotly_white", height=450)
    st.plotly_chart(fig, use_container_width=True)

    dn = res.refractive_index[-1] - res.refractive_index[0]
    dlam = res.resonance_wavelength_nm[-1] - res.resonance_wavelength_nm[0]
    st.info(f"Total shift: dn = {dn:.5f} RIU, delta_lambda = {dlam:.4f} nm")


def page_lps_response() -> None:
    st.header("LPS cytokine response")
    cytokine = st.selectbox("Cytokine", ["IL-6", "IL-1beta"])
    hours = st.slider("Duration (h)", 1, 24, 12)
    res = simulate_lps_cytokine_response(duration_hours=float(hours), cytokine=cytokine)

    lod = lod_ng_per_mL(cytokine)
    fig = make_subplots(specs=[[{"secondary_y": True}]])
    fig.add_trace(go.Scatter(x=res.time_hours, y=res.refractive_index, name="conc (model)"), secondary_y=False)
    fig.add_trace(go.Scatter(x=res.time_hours, y=res.resonance_wavelength_noisy_nm, mode="markers", name="lambda_res", marker=dict(size=3)), secondary_y=True)
    fig.add_hline(y=lod, line_dash="dot", line_color="red", annotation_text=f"LOD {lod} ng/mL", secondary_y=False)
    fig.update_layout(title=f"LPS -> {cytokine} (Cognetti sampling ~19 s)", template="plotly_white", height=450)
    st.plotly_chart(fig, use_container_width=True)


def page_diffusion_fem() -> None:
    st.header("Dual-channel diffusion FEM")
    geom = geometry_from_cognetti()
    c1, c2, c3 = st.columns(3)
    c1.metric("Apical height", f"{geom.apical_height_um} um")
    c2.metric("Membrane", f"{geom.membrane_thickness_um} um (30 nm pores)")
    c3.metric("D_mem factor", f"{geom.membrane_diffusivity_factor:.3f}")

    hours = st.slider("Simulation time (h)", 0.5, 8.0, 2.0, 0.5)
    secretion = st.slider("Secretion rate (ng/mL/s)", 0.0, 20.0, 5.0, 0.5)

    if st.button("Run FEM", type="primary"):
        with st.spinner("Solving 2D diffusion..."):
            solver = TissueChipDiffusionSolver(geometry=geom, nx=50, ny=70)
            result = solver.solve(
                duration_s=hours * 3600,
                dt_s=20.0,
                secretion_rate_ng_per_mL_per_s=secretion,
                secretion_onset_s=300.0,
            )
        st.session_state["fem_result"] = result

    result = st.session_state.get("fem_result")
    if result is None:
        st.caption("Click **Run FEM** to solve the transient diffusion equation.")
        return

    t_h = result.time_s / 3600
    fig = make_subplots(specs=[[{"secondary_y": False}]])
    fig.add_trace(go.Scatter(x=t_h, y=result.sensor_concentration, name="basal sensor"))
    fig.add_trace(go.Scatter(x=t_h, y=result.apical_mean_concentration, name="apical mean", line=dict(dash="dash")))
    fig.update_layout(title="Analyte transport to photonic channel", xaxis_title="Time (h)", yaxis_title="ng/mL", template="plotly_white", height=380)
    st.plotly_chart(fig, use_container_width=True)

    fig2 = go.Figure(data=go.Heatmap(
        z=result.final_field,
        x=result.x_um,
        y=result.y_um,
        colorscale="Viridis",
        colorbar=dict(title="ng/mL"),
    ))
    fig2.update_layout(title="Final concentration field", xaxis_title="x (um)", yaxis_title="y (um)", height=400)
    st.plotly_chart(fig2, use_container_width=True)


def page_foundry_design() -> None:
    st.header("Foundry & COMSOL design")
    summary = design_summary()
    st.json(summary)

    params = comsol_parameter_table()
    st.subheader("COMSOL global parameters")
    st.dataframe(pd.DataFrame(params), use_container_width=True)

    geom = geometry_from_spec()
    st.subheader("Ring estimates")
    st.write({
        "circumference_um": round(geom.circumference_um, 2),
        "fsr_nm": round(geom.estimate_fsr_nm(), 3),
        "mode_order": geom.estimate_mode_order(),
        "resonance_nm": round(geom.resonance_wavelength_nm(), 3),
    })
    st.markdown("Full spec: `docs/COMSOL_DESIGN_SPEC.md` and `data/materials/foundry_design_spec.json`")

    ring = RingResonator(RingResonatorParams.from_literature("butko2024"))
    st.plotly_chart(_ring_spectrum_figure(ring), use_container_width=True)


def main() -> None:
    page = st.sidebar.radio("Navigate", PAGES)
    st.sidebar.markdown("---")
    st.sidebar.caption("[GitHub repo](https://github.com/proshav8-ops/animal-cell-photonic-chip)")

    {
        "Overview": page_overview,
        "Bulk Calibration": page_bulk_calibration,
        "Barrier Formation": page_barrier_formation,
        "LPS Response": page_lps_response,
        "Diffusion FEM": page_diffusion_fem,
        "Foundry Design": page_foundry_design,
    }[page]()


if __name__ == "__main__":
    main()
