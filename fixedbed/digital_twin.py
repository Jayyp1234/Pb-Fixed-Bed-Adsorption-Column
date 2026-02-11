"""
Digital Twin: Fixed-Bed Adsorption Column
==========================================
Interactive real-time simulator for Pb(II) removal on MFSAC.
Run:  streamlit run digital_twin.py
"""

import sys, os, time, io, json
import numpy as np
import pandas as pd
import streamlit as st
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# ---------------------------------------------------------------------------
# Add project source to path
# ---------------------------------------------------------------------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from src.params import (
    params as BASE_PARAMS, compute_derived, langmuir_qstar, kLDF_at_T, R_GAS,
)
from src.model import run_simulation

# ---------------------------------------------------------------------------
# Calibrated defaults (from results/calibration/calibration_results.json)
# ---------------------------------------------------------------------------
CAL_kLDF = 3.927e-4
CAL_qmax_kg = 5.729e-4

# ---------------------------------------------------------------------------
# Color palette (colorblind-friendly)
# ---------------------------------------------------------------------------
C_BLUE    = "#2563EB"
C_ORANGE  = "#EA580C"
C_GREEN   = "#16A34A"
C_PURPLE  = "#9333EA"
C_RED     = "#DC2626"
C_TEAL    = "#0891B2"
C_PINK    = "#DB2777"
C_GREY    = "#6B7280"
BG_CARD   = "#F8FAFC"

# ---------------------------------------------------------------------------
# Page config
# ---------------------------------------------------------------------------
st.set_page_config(
    page_title="Fixed-Bed Digital Twin",
    page_icon="🧪",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ---------------------------------------------------------------------------
# Custom CSS for a clean, modern look
# ---------------------------------------------------------------------------
st.markdown("""
<style>
/* Global */
.block-container { padding-top: 1.5rem; }

/* Metric cards */
.metric-card {
    background: linear-gradient(135deg, #F0F9FF 0%, #E0F2FE 100%);
    border-left: 4px solid #2563EB;
    border-radius: 8px;
    padding: 12px 16px;
    margin-bottom: 8px;
}
.metric-card h4 { margin:0; font-size:0.8rem; color:#64748B; text-transform:uppercase; letter-spacing:0.05em; }
.metric-card .val { font-size:1.6rem; font-weight:700; color:#1E293B; margin:2px 0; }
.metric-card .unit { font-size:0.75rem; color:#94A3B8; }

/* Status badge */
.badge-pass { background:#DCFCE7; color:#166534; padding:2px 10px; border-radius:12px; font-weight:600; font-size:0.8rem; }
.badge-warn { background:#FEF3C7; color:#92400E; padding:2px 10px; border-radius:12px; font-weight:600; font-size:0.8rem; }
.badge-fail { background:#FEE2E2; color:#991B1B; padding:2px 10px; border-radius:12px; font-weight:600; font-size:0.8rem; }

/* Section headers */
.section-hdr { font-size:1.05rem; font-weight:700; color:#1E293B; border-bottom:2px solid #E2E8F0; padding-bottom:6px; margin-bottom:12px; }

/* Helper tooltips */
.help-tip {
    background:#EFF6FF; border:1px solid #BFDBFE; border-radius:8px;
    padding:10px 14px; margin-bottom:12px; font-size:0.85rem; color:#1E40AF;
}

/* Column schematic */
.column-svg { text-align:center; margin:8px 0; }

/* Sidebar section dividers */
.sidebar-section { margin-top:10px; padding-top:6px; border-top:1px solid #E2E8F0; }
</style>
""", unsafe_allow_html=True)


# ===================================================================
#  SIDEBAR CONTROLS
# ===================================================================
with st.sidebar:
    # --- Header ---
    st.markdown("## 🧪 Control Panel")
    st.markdown('<div class="help-tip">Adjust the sliders below, then press '
                '<b>Run Simulation</b>. Hover over any ❓ for explanations.</div>',
                unsafe_allow_html=True)

    # --- Presets ---
    st.markdown('<div class="sidebar-section"></div>', unsafe_allow_html=True)
    preset = st.selectbox(
        "Quick Presets",
        ["Custom", "Baseline (Curve A)", "Low pH Stress", "Hot Summer",
         "High Flow", "Best Operation"],
        help="Pick a preset to auto-fill all inputs, or choose Custom to set your own.",
    )

    preset_map = {
        "Baseline (Curve A)":  dict(C0=100, L=4.5, Q=1.0, pH=5.5, T=30),
        "Low pH Stress":       dict(C0=100, L=4.5, Q=1.0, pH=3.0, T=30),
        "Hot Summer":          dict(C0=100, L=4.5, Q=1.0, pH=5.5, T=45),
        "High Flow":           dict(C0=100, L=4.5, Q=3.0, pH=5.5, T=30),
        "Best Operation":      dict(C0=100, L=4.5, Q=3.0, pH=7.0, T=42),
    }

    if preset != "Custom" and preset in preset_map:
        defs = preset_map[preset]
    else:
        defs = dict(C0=100, L=4.5, Q=1.0, pH=5.5, T=30)

    # --- Operating conditions ---
    st.markdown("### Operating Conditions")

    C0_mgL = st.slider(
        "Inlet Concentration (mg/L)",
        min_value=10, max_value=500, value=defs['C0'], step=10,
        help="Pb²⁺ concentration entering the column. Higher values saturate the bed faster.",
    )
    pH_val = st.slider(
        "Feed pH",
        min_value=2.0, max_value=9.0, value=float(defs['pH']), step=0.5,
        help="Solution pH. Higher pH increases adsorption capacity but pH>7 may cause precipitation.",
    )
    T_C = st.slider(
        "Temperature (°C)",
        min_value=10, max_value=50, value=defs['T'], step=1,
        help="Operating temperature. This system is endothermic — higher T improves performance.",
    )
    Q_mLmin = st.slider(
        "Flow Rate (mL/min)",
        min_value=0.5, max_value=5.0, value=float(defs['Q']), step=0.25,
        help="Volumetric flow rate through the column. Lower flow = longer contact time = better removal.",
    )

    # --- Column design ---
    st.markdown('<div class="sidebar-section"></div>', unsafe_allow_html=True)
    st.markdown("### Column Design")

    L_cm = st.slider(
        "Bed Height (cm)",
        min_value=1.0, max_value=10.0, value=float(defs['L']), step=0.5,
        help="Height of the packed adsorbent bed. Taller beds treat more water per cycle.",
    )
    D_cm = st.slider(
        "Column Diameter (cm)",
        min_value=2.0, max_value=10.0, value=4.5, step=0.5,
        help="Internal diameter of the column.",
    )

    # --- Simulation settings ---
    st.markdown('<div class="sidebar-section"></div>', unsafe_allow_html=True)
    st.markdown("### Simulation Settings")

    t_end_min = st.slider(
        "Simulation Time (min)",
        min_value=60, max_value=1500, value=700, step=50,
        help="How long to simulate. Increase if the curve hasn't reached full breakthrough.",
    )
    Nz = st.select_slider(
        "Grid Resolution",
        options=[20, 40, 60, 80],
        value=40,
        help="Number of spatial nodes. 40 is fast and accurate; 80 is highest fidelity.",
    )

    # --- Run button ---
    st.markdown('<div class="sidebar-section"></div>', unsafe_allow_html=True)
    run_btn = st.button("▶  Run Simulation", use_container_width=True, type="primary")

    # --- Comparison history ---
    st.markdown('<div class="sidebar-section"></div>', unsafe_allow_html=True)
    compare_mode = st.checkbox("Enable Comparison Mode",
        help="Keep previous runs on the chart to compare up to 5 scenarios side-by-side.")
    if st.button("Clear All Comparisons", use_container_width=True):
        st.session_state.pop('history', None)
        st.rerun()


# ===================================================================
#  HELPER: build params dict from sidebar values
# ===================================================================
def build_params():
    p = BASE_PARAMS.copy()
    p['C0']  = C0_mgL / 1000.0       # mg/L -> kg/m3
    p['pH']  = pH_val
    p['T']   = T_C + 273.15          # C -> K
    p['Q']   = Q_mLmin / 6e7         # mL/min -> m3/s
    p['L']   = L_cm / 100.0          # cm -> m
    p['D']   = D_cm / 100.0          # cm -> m
    p['Nz']  = Nz
    p['rtol'] = 1e-6
    p['atol'] = 1e-8
    p['kLDF_ref'] = CAL_kLDF
    p['qmax_ref'] = CAL_qmax_kg
    derived = compute_derived(p)
    p['DL'] = derived['DL']
    return p, derived


# ===================================================================
#  HELPER: find breakthrough metrics
# ===================================================================
def find_time_at(t, C, threshold):
    idx = np.where(C >= threshold)[0]
    return float(t[idx[0]]) if len(idx) > 0 else None

def compute_metrics(result, p, t_service=200.0):
    t_min  = result['time_min']
    C_out  = result['C_outlet']
    t_s    = result['time_s']

    tb  = find_time_at(t_min, C_out, 0.05)
    t50 = find_time_at(t_min, C_out, 0.50)
    te  = find_time_at(t_min, C_out, 0.95)

    mask = t_s <= t_service * 60
    if np.sum(mask) > 1:
        eta = 1.0 - float(np.trapz(C_out[mask], t_s[mask])) / (t_service * 60)
    else:
        eta = None

    Vb_mL = p['Q'] * tb * 60 * 1e6 if tb else None       # mL
    mass_removed = Vb_mL * p['C0'] * 1e3 if Vb_mL else None  # mg

    return dict(tb=tb, t50=t50, te=te, eta=eta,
                Vb_mL=Vb_mL, mass_mg=mass_removed)


# ===================================================================
#  HELPER: make metric card HTML
# ===================================================================
def metric_html(label, value, unit="", fmt=".1f"):
    if value is None:
        val_str = "—"
    elif isinstance(value, str):
        val_str = value
    else:
        val_str = f"{value:{fmt}}"
    return (f'<div class="metric-card"><h4>{label}</h4>'
            f'<div class="val">{val_str}</div>'
            f'<div class="unit">{unit}</div></div>')


# ===================================================================
#  HELPER: column schematic SVG
# ===================================================================
def column_svg(L_cm, D_cm, fill_pct=0):
    """Tiny inline SVG of the column cross-section."""
    h = min(max(int(L_cm * 18), 40), 180)
    w = min(max(int(D_cm * 12), 30), 120)
    fill_h = int(h * fill_pct / 100)
    return (
        f'<svg width="{w+20}" height="{h+40}" viewBox="0 0 {w+20} {h+40}">'
        f'<rect x="10" y="10" width="{w}" height="{h}" rx="4" '
        f'fill="#E0F2FE" stroke="#2563EB" stroke-width="2"/>'
        f'<rect x="10" y="{10+h-fill_h}" width="{w}" height="{fill_h}" rx="0" '
        f'fill="#93C5FD" opacity="0.5"/>'
        # inlet arrow
        f'<line x1="{10+w//2}" y1="0" x2="{10+w//2}" y2="10" stroke="#2563EB" stroke-width="2" marker-end="url(#arr)"/>'
        # outlet arrow
        f'<line x1="{10+w//2}" y1="{10+h}" x2="{10+w//2}" y2="{10+h+20}" stroke="#EA580C" stroke-width="2" marker-end="url(#arr2)"/>'
        # dots for packing
        f'<circle cx="{10+w//4}" cy="{10+h//3}" r="3" fill="#64748B" opacity="0.3"/>'
        f'<circle cx="{10+3*w//4}" cy="{10+h//3}" r="3" fill="#64748B" opacity="0.3"/>'
        f'<circle cx="{10+w//2}" cy="{10+2*h//3}" r="3" fill="#64748B" opacity="0.3"/>'
        f'<circle cx="{10+w//4}" cy="{10+2*h//3}" r="3" fill="#64748B" opacity="0.3"/>'
        f'<circle cx="{10+3*w//4}" cy="{10+h//2}" r="3" fill="#64748B" opacity="0.3"/>'
        # labels
        f'<text x="{10+w+4}" y="{10+h//2+4}" font-size="10" fill="#64748B">{L_cm:.1f} cm</text>'
        f'<text x="{10+w//2-8}" y="{10+h+35}" font-size="9" fill="#EA580C">outlet</text>'
        f'<text x="{10+w//2-6}" y="8" font-size="9" fill="#2563EB">inlet</text>'
        # arrow markers
        f'<defs><marker id="arr" markerWidth="6" markerHeight="6" refX="3" refY="3" orient="auto">'
        f'<path d="M0,0 L6,3 L0,6 Z" fill="#2563EB"/></marker>'
        f'<marker id="arr2" markerWidth="6" markerHeight="6" refX="3" refY="3" orient="auto">'
        f'<path d="M0,0 L6,3 L0,6 Z" fill="#EA580C"/></marker></defs>'
        f'</svg>'
    )


# ===================================================================
#  MAIN LAYOUT
# ===================================================================

# --- Title bar ---
title_col1, title_col2 = st.columns([3, 1])
with title_col1:
    st.markdown("# Fixed-Bed Adsorption Column — Digital Twin")
    st.markdown("**Pb(II) removal on MFSAC** &nbsp;|&nbsp; "
                "Chowdhury et al. (2012) &nbsp;|&nbsp; "
                "Calibrated MOL model")
with title_col2:
    st.markdown("")  # spacer


# --- Show current settings summary ---
p_cur, d_cur = build_params()

top1, top2, top3, top4 = st.columns(4)
with top1:
    st.markdown(metric_html("Feed Concentration", C0_mgL, "mg/L Pb²⁺", ".0f"),
                unsafe_allow_html=True)
with top2:
    st.markdown(metric_html("pH", pH_val, "", ".1f"), unsafe_allow_html=True)
with top3:
    st.markdown(metric_html("Temperature", T_C, "°C", ".0f"), unsafe_allow_html=True)
with top4:
    st.markdown(metric_html("Flow Rate", Q_mLmin, "mL/min", ".2f"), unsafe_allow_html=True)


# ===================================================================
#  RUN SIMULATION
# ===================================================================
if run_btn:
    p, derived = build_params()
    t_end_s = t_end_min * 60

    with st.spinner("Running simulation..."):
        t0 = time.time()
        result = run_simulation(p, t_end=t_end_s, verbose=False)
        wall = time.time() - t0

    metrics = compute_metrics(result, p)

    # Store in session state
    st.session_state['last_result'] = result
    st.session_state['last_metrics'] = metrics
    st.session_state['last_params'] = p
    st.session_state['last_derived'] = derived
    st.session_state['last_wall'] = wall

    # History for comparison
    if 'history' not in st.session_state:
        st.session_state['history'] = []
    label = (f"C₀={C0_mgL} pH={pH_val} T={T_C}°C "
             f"Q={Q_mLmin} L={L_cm}")
    if compare_mode:
        if len(st.session_state['history']) >= 5:
            st.session_state['history'].pop(0)
        st.session_state['history'].append(dict(
            label=label, time=result['time_min'], cout=result['C_outlet'],
            metrics=metrics, color=None,
        ))
    else:
        st.session_state['history'] = [dict(
            label=label, time=result['time_min'], cout=result['C_outlet'],
            metrics=metrics, color=None,
        )]


# ===================================================================
#  DISPLAY RESULTS  (only if we have data)
# ===================================================================
if 'last_result' not in st.session_state:
    # Show welcome state
    st.markdown("---")
    wc1, wc2, wc3 = st.columns([1, 2, 1])
    with wc2:
        st.markdown("""
        <div style="text-align:center; padding:40px 20px;">
            <div style="font-size:3rem;">🧪</div>
            <h3 style="color:#1E293B;">Welcome to the Digital Twin</h3>
            <p style="color:#64748B; max-width:500px; margin:auto;">
                This simulator lets you explore how a fixed-bed adsorption column
                removes lead (Pb²⁺) from water under different conditions.
            </p>
            <br>
            <p style="color:#2563EB; font-weight:600;">
                👈  Adjust the sliders on the left, then press <b>Run Simulation</b>
            </p>
            <br>
            <details>
                <summary style="cursor:pointer; color:#64748B; font-size:0.9rem;">
                    ℹ️  How does it work?
                </summary>
                <div style="text-align:left; color:#64748B; font-size:0.85rem; padding:12px; max-width:500px; margin:auto;">
                    <p>The model solves the <b>advection-dispersion equation</b>
                    coupled with <b>Langmuir adsorption</b> and <b>Linear Driving
                    Force (LDF)</b> mass transfer kinetics.</p>
                    <p>Key parameters (<i>k<sub>LDF</sub></i> and <i>q<sub>max</sub></i>)
                    were calibrated against experimental data from Chowdhury et al. (2012).
                    The model predicts how the outlet concentration of lead changes over time
                    — the <b>breakthrough curve</b>.</p>
                    <p><b>Breakthrough time (t<sub>b</sub>)</b> is when the outlet reaches
                    5% of the inlet — after this point the effluent may exceed drinking water
                    limits.</p>
                </div>
            </details>
        </div>
        """, unsafe_allow_html=True)
    st.stop()

# --- Retrieve stored data ---
result  = st.session_state['last_result']
metrics = st.session_state['last_metrics']
p       = st.session_state['last_params']
derived = st.session_state['last_derived']
wall    = st.session_state['last_wall']
history = st.session_state.get('history', [])

# Assign colors to history
palette = [C_BLUE, C_ORANGE, C_GREEN, C_PURPLE, C_TEAL]
for i, h in enumerate(history):
    h['color'] = palette[i % len(palette)]


# ===================================================================
#  ROW 1:  Key Performance Metrics
# ===================================================================
st.markdown("---")
st.markdown('<div class="section-hdr">Performance Summary</div>', unsafe_allow_html=True)

m1, m2, m3, m4, m5, m6 = st.columns(6)
with m1:
    if metrics['tb']:
        badge = ('<span class="badge-pass">Safe</span>' if metrics['tb'] > 60
                 else '<span class="badge-warn">Short</span>' if metrics['tb'] > 20
                 else '<span class="badge-fail">Critical</span>')
    else:
        badge = '<span class="badge-fail">No breakthrough</span>'
    st.markdown(metric_html("Breakthrough Time", metrics['tb'], "minutes") + badge,
                unsafe_allow_html=True)
with m2:
    st.markdown(metric_html("50% Exhaustion", metrics['t50'], "minutes"),
                unsafe_allow_html=True)
with m3:
    st.markdown(metric_html("Full Exhaustion", metrics['te'], "minutes"),
                unsafe_allow_html=True)
with m4:
    eta_pct = metrics['eta'] * 100 if metrics['eta'] is not None else None
    st.markdown(metric_html("Removal Efficiency", eta_pct, "%  (at 200 min)"),
                unsafe_allow_html=True)
with m5:
    st.markdown(metric_html("Volume Treated", metrics['Vb_mL'], "mL before breakthrough"),
                unsafe_allow_html=True)
with m6:
    st.markdown(metric_html("Solver Time", wall, "seconds", ".2f"),
                unsafe_allow_html=True)


# ===================================================================
#  ROW 2:  Breakthrough Curve + Column Schematic
# ===================================================================
st.markdown("---")
chart_col, info_col = st.columns([3, 1])

with chart_col:
    st.markdown('<div class="section-hdr">Breakthrough Curve (C/C₀ vs Time)</div>',
                unsafe_allow_html=True)

    fig = go.Figure()

    # Comparison traces
    for h in history:
        fig.add_trace(go.Scatter(
            x=h['time'], y=h['cout'],
            mode='lines', name=h['label'],
            line=dict(color=h['color'], width=2.5),
        ))

    # Threshold lines
    fig.add_hline(y=0.05, line_dash="dash", line_color=C_RED, opacity=0.5,
                  annotation_text="  5% breakthrough", annotation_position="right")
    fig.add_hline(y=0.95, line_dash="dash", line_color=C_GREY, opacity=0.3,
                  annotation_text="  95% exhaustion", annotation_position="right")

    # Breakthrough marker
    if metrics['tb']:
        fig.add_vline(x=metrics['tb'], line_dash="dot", line_color=C_RED, opacity=0.4)

    fig.update_layout(
        xaxis_title="Time (min)",
        yaxis_title="C / C₀  (outlet / inlet)",
        yaxis_range=[-0.02, 1.08],
        height=420,
        margin=dict(l=60, r=30, t=30, b=50),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="left", x=0),
        hovermode="x unified",
        template="plotly_white",
    )
    st.plotly_chart(fig, use_container_width=True)

with info_col:
    st.markdown('<div class="section-hdr">Column</div>', unsafe_allow_html=True)

    # Saturation estimate
    if metrics['te'] and metrics['tb']:
        fill_pct = min(100, max(0, int(
            (result['time_min'][-1] / metrics['te']) * 100)))
    else:
        fill_pct = 0
    st.markdown(f'<div class="column-svg">{column_svg(L_cm, D_cm, fill_pct)}</div>',
                unsafe_allow_html=True)

    st.markdown(f"""
    | Property | Value |
    |----------|-------|
    | Diameter | {D_cm:.1f} cm |
    | Bed height | {L_cm:.1f} cm |
    | Void fraction | {p['eps_b']:.2f} |
    | EBCT | {derived['EBCT']/60:.1f} min |
    | Pe | {derived['Pe']:.1f} |
    | Re | {derived['Re']:.4f} |
    """)


# ===================================================================
#  ROW 3:  Spatial Profiles (tabs)
# ===================================================================
st.markdown("---")
st.markdown('<div class="section-hdr">Detailed Analysis</div>', unsafe_allow_html=True)

tab_spatial, tab_loading, tab_isotherm, tab_compare, tab_export = st.tabs([
    "📊 Spatial Profiles", "⚗️ Bed Loading", "📈 Isotherm",
    "🔀 Comparison Table", "💾 Export",
])

with tab_spatial:
    st.markdown("Concentration and loading profiles inside the column at selected time snapshots.")

    Nz_cur = p['Nz']
    z_mm = result['z'] * 1000  # mm

    # Pick 5 snapshots
    t_arr = result['time_min']
    snap_targets = [0.1, 0.25, 0.5, 0.75, 0.95]
    if metrics['te']:
        snap_times = [metrics['te'] * f for f in snap_targets]
    else:
        snap_times = [t_arr[-1] * f for f in snap_targets]

    fig_sp = make_subplots(rows=1, cols=2,
                           subplot_titles=("Liquid Concentration C(z)", "Solid Loading q(z)"))

    colors_sp = [C_BLUE, C_TEAL, C_GREEN, C_ORANGE, C_RED]
    for i, ts in enumerate(snap_times):
        idx = np.argmin(np.abs(t_arr - ts))
        C_profile = result['C_field'][:, idx] / p['C0']
        q_profile = result['q_field'][:, idx] * 1000  # mg/g

        fig_sp.add_trace(go.Scatter(
            x=z_mm, y=C_profile, mode='lines', name=f"t={t_arr[idx]:.0f} min",
            line=dict(color=colors_sp[i], width=2),
        ), row=1, col=1)
        fig_sp.add_trace(go.Scatter(
            x=z_mm, y=q_profile, mode='lines', name=f"t={t_arr[idx]:.0f} min",
            line=dict(color=colors_sp[i], width=2), showlegend=False,
        ), row=1, col=2)

    fig_sp.update_xaxes(title_text="Position z (mm)", row=1, col=1)
    fig_sp.update_xaxes(title_text="Position z (mm)", row=1, col=2)
    fig_sp.update_yaxes(title_text="C / C₀", row=1, col=1)
    fig_sp.update_yaxes(title_text="q (mg/g)", row=1, col=2)
    fig_sp.update_layout(height=380, template="plotly_white",
                         margin=dict(l=60, r=30, t=40, b=50))
    st.plotly_chart(fig_sp, use_container_width=True)

with tab_loading:
    st.markdown("How the bed fills up over time — watch the mass transfer zone propagate.")

    # Heatmap of q(z, t)
    q_mg = result['q_field'] * 1000  # mg/g
    fig_heat = go.Figure(data=go.Heatmap(
        z=q_mg, x=result['time_min'], y=z_mm,
        colorscale="Viridis", colorbar_title="q (mg/g)",
    ))
    fig_heat.update_layout(
        xaxis_title="Time (min)", yaxis_title="Position z (mm)",
        height=380, template="plotly_white",
        margin=dict(l=60, r=30, t=30, b=50),
    )
    st.plotly_chart(fig_heat, use_container_width=True)

    # Utilization bar
    q_final = result['q_field'][:, -1]  # last time step
    qstar_at_C0 = langmuir_qstar(np.array([p['C0']]), p)[0]
    if qstar_at_C0 > 0:
        avg_util = float(np.mean(q_final) / qstar_at_C0 * 100)
    else:
        avg_util = 0.0
    st.progress(min(avg_util / 100, 1.0),
                text=f"Average bed utilization: {avg_util:.1f}%")

with tab_isotherm:
    st.markdown("Langmuir isotherm under current pH & temperature conditions.")

    C_range = np.linspace(0, p['C0'] * 1.5, 200)
    qstar_curve = langmuir_qstar(C_range, p) * 1000  # mg/g

    fig_iso = go.Figure()
    fig_iso.add_trace(go.Scatter(
        x=C_range * 1000, y=qstar_curve,
        mode='lines', name='q*(C)', line=dict(color=C_BLUE, width=3),
    ))
    # Operating point
    qstar_op = langmuir_qstar(np.array([p['C0']]), p)[0] * 1000
    fig_iso.add_trace(go.Scatter(
        x=[p['C0'] * 1000], y=[qstar_op],
        mode='markers', name=f'Operating point',
        marker=dict(size=12, color=C_RED, symbol='star'),
    ))
    fig_iso.update_layout(
        xaxis_title="C (mg/L)", yaxis_title="q* (mg/g)",
        height=350, template="plotly_white",
        margin=dict(l=60, r=30, t=30, b=50),
    )
    st.plotly_chart(fig_iso, use_container_width=True)

    col_i1, col_i2 = st.columns(2)
    with col_i1:
        st.markdown(f"**q\*(C₀)** = {qstar_op:.4f} mg/g")
        qmax_eff = p['qmax_ref'] * 1000
        st.markdown(f"**q_max_eff** = {qmax_eff:.4f} mg/g")
    with col_i2:
        k_ldf = kLDF_at_T(p)
        st.markdown(f"**k_LDF(T)** = {k_ldf:.4e} s⁻¹")
        st.markdown(f"**D_L** = {derived['DL']:.2e} m²/s")

with tab_compare:
    if len(history) > 1:
        st.markdown("Side-by-side comparison of all runs in this session.")
        rows = []
        for h in history:
            m = h['metrics']
            rows.append({
                'Scenario': h['label'],
                'tᵦ (min)': f"{m['tb']:.1f}" if m['tb'] else "—",
                't₅₀ (min)': f"{m['t50']:.1f}" if m['t50'] else "—",
                'η (%)': f"{m['eta']*100:.1f}" if m['eta'] else "—",
                'V treated (mL)': f"{m['Vb_mL']:.1f}" if m['Vb_mL'] else "—",
            })
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)
    else:
        st.info("Run at least 2 simulations with **Comparison Mode** enabled to see a table.")

with tab_export:
    st.markdown("Download your simulation results.")

    # CSV export
    df_out = pd.DataFrame({
        'time_min': result['time_min'],
        'C_over_C0': result['C_outlet'],
    })
    csv_buf = io.StringIO()
    df_out.to_csv(csv_buf, index=False)
    st.download_button(
        "⬇  Download Breakthrough Curve (CSV)",
        data=csv_buf.getvalue(),
        file_name="breakthrough_curve.csv",
        mime="text/csv",
    )

    # Metrics JSON
    metrics_export = {
        'breakthrough_time_min': metrics['tb'],
        '50pct_exhaustion_min': metrics['t50'],
        'full_exhaustion_min': metrics['te'],
        'removal_efficiency_pct': metrics['eta'] * 100 if metrics['eta'] else None,
        'volume_treated_mL': metrics['Vb_mL'],
        'mass_removed_mg': metrics['mass_mg'],
        'settings': {
            'C0_mg_L': C0_mgL, 'pH': pH_val, 'T_C': T_C,
            'Q_mL_min': Q_mLmin, 'L_cm': L_cm, 'D_cm': D_cm,
        },
    }
    st.download_button(
        "⬇  Download Metrics (JSON)",
        data=json.dumps(metrics_export, indent=2),
        file_name="simulation_metrics.json",
        mime="application/json",
    )


# ===================================================================
#  ROW 4:  Educational sidebar / bottom notes
# ===================================================================
st.markdown("---")
with st.expander("📚  How to read these results (click to expand)"):
    st.markdown("""
    ### Understanding the Breakthrough Curve

    The **breakthrough curve** shows the ratio of outlet to inlet concentration (C/C₀)
    over time. Here's what to look for:

    | Phase | C/C₀ | What's happening |
    |-------|-------|-----------------|
    | **Clean bed** | ≈ 0 | The adsorbent is capturing nearly all the lead |
    | **Breakthrough** | = 0.05 | Effluent starts exceeding safe limits — **time to regenerate** |
    | **Transition** | 0.05 → 0.95 | Mass transfer zone passing through the outlet |
    | **Exhaustion** | ≈ 1.0 | Bed is fully saturated, no more removal |

    ### What affects performance?

    | Factor | Effect on breakthrough time |
    |--------|---------------------------|
    | **↑ pH** | Longer breakthrough (better) — less competition from H⁺ ions |
    | **↑ Temperature** | Longer breakthrough — this system is endothermic |
    | **↑ Flow rate** | Shorter breakthrough — less contact time |
    | **↑ Bed height** | Longer breakthrough — more adsorbent available |
    | **↑ Concentration** | Shorter breakthrough — bed saturates faster |

    ### Performance badges

    - 🟢 **Safe** — breakthrough time > 60 min (typical service interval)
    - 🟡 **Short** — breakthrough time 20–60 min (may need attention)
    - 🔴 **Critical** — breakthrough time < 20 min (column needs redesign or regeneration)
    """)

st.caption("Fixed-Bed Digital Twin v1.0 — Calibrated against Chowdhury et al. (2012) data. "
           "Model: 1D advection-dispersion with Langmuir + LDF kinetics.")
