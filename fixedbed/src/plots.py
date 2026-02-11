"""
Publication-Quality Figures Module
All figures: 300 DPI, Arial/sans-serif, colorblind-friendly palette.
"""

import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

COLORS = plt.cm.tab10.colors
DPI = 300
FONT_LABEL = 12
FONT_TICK = 10


def _style_ax(ax, xlabel='', ylabel='', title=''):
    ax.set_xlabel(xlabel, fontsize=FONT_LABEL)
    ax.set_ylabel(ylabel, fontsize=FONT_LABEL)
    if title:
        ax.set_title(title, fontweight='bold', fontsize=13)
    ax.tick_params(labelsize=FONT_TICK)
    ax.grid(True, alpha=0.3)


def plot_calibration(cal_result, save_path='calibration_fit.png'):
    """2-panel: fit + residuals."""
    dt = cal_result['data_t']
    dc = cal_result['data_C']
    sim = cal_result['sim_result']

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    ax = axes[0]
    ax.plot(dt, dc, 'o', color=COLORS[3], ms=4, alpha=0.7, label='Yoon-Nelson data')
    ax.plot(sim['time_min'], sim['C_outlet'], '-', color=COLORS[0], lw=2, label='MOL model')
    _style_ax(ax, 'Time (min)', 'C/C$_0$', '(a) Calibration: Curve A')
    ax.set_ylim(-0.02, 1.05)
    ax.legend(fontsize=10)
    kLDF = cal_result['kLDF_opt']
    qmax = cal_result['qmax_opt_mg_g']
    ax.text(0.05, 0.95,
            f"k_LDF = {kLDF:.3e} s$^{{-1}}$\n"
            f"q_max = {qmax:.2f} mg/g\n"
            f"RMSE = {cal_result['rmse']:.4f}\n"
            f"R$^2$ = {cal_result['r2']:.4f}",
            transform=ax.transAxes, fontsize=9, va='top',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    ax = axes[1]
    model_interp = np.interp(dt, sim['time_min'], sim['C_outlet'])
    residuals = dc - model_interp
    ax.stem(dt, residuals, linefmt='b-', markerfmt='bo', basefmt='k-')
    ax.axhline(0, color='k', lw=0.8)
    ax.axhline(0.03, color='r', ls='--', lw=0.8, alpha=0.5, label='+/- 3%')
    ax.axhline(-0.03, color='r', ls='--', lw=0.8, alpha=0.5)
    _style_ax(ax, 'Time (min)', 'Residual (data - model)', '(b) Residual Analysis')
    ax.legend(fontsize=9)

    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_validation(val_results, save_path='validation_curves.png'):
    """4-panel: one per validation curve."""
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    labels = ['B', 'C', 'D', 'E']

    for idx, (label, ax) in enumerate(zip(labels, axes.flat)):
        vr = val_results[label]
        dt = vr['data_t']
        dc = vr['data_C']
        sim = vr['sim']
        m = vr['metrics']

        ax.plot(dt, dc, 'o', color=COLORS[3], ms=3, alpha=0.7, label='Data')
        ax.plot(sim['time_min'], sim['C_outlet'], '-', color=COLORS[0], lw=2, label='Model')
        _style_ax(ax, 'Time (min)', 'C/C$_0$', f'Curve {label}: {m["label"]}')
        ax.set_ylim(-0.02, 1.05)
        ax.legend(fontsize=9, loc='lower right')
        ax.text(0.05, 0.95,
                f"R$^2$ = {m['r2']:.4f}\nRMSE = {m['rmse']:.4f}",
                transform=ax.transAxes, fontsize=9, va='top',
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_grid_convergence(nz_values, tb_values, save_path='grid_convergence.png'):
    """Grid convergence study plot."""
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(nz_values, tb_values, 'o-', color=COLORS[0], lw=2, ms=8)
    _style_ax(ax, 'Number of spatial nodes (Nz)', 'Breakthrough time t$_b$ (min)',
              'Grid Convergence Study')
    if len(tb_values) > 1:
        converged = tb_values[-1]
        ax.axhline(converged, color='r', ls='--', alpha=0.5, label=f'Nz=120: {converged:.1f} min')
        ax.legend(fontsize=10)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_breakthrough_family(sim_dict, param_name, param_values, param_labels,
                              save_path='breakthrough_family.png', title=''):
    """Overlay breakthrough curves for a parameter sweep."""
    fig, ax = plt.subplots(figsize=(10, 6))
    cmap = plt.cm.viridis(np.linspace(0.1, 0.9, len(param_values)))

    for i, (val, lab) in enumerate(zip(param_values, param_labels)):
        r = sim_dict[val]
        ax.plot(r['time_min'], r['C_outlet'], '-', color=cmap[i], lw=2, label=lab)

    _style_ax(ax, 'Time (min)', 'C/C$_0$', title)
    ax.set_ylim(-0.02, 1.05)
    ax.legend(fontsize=9, loc='lower right')
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_tornado(baseline_tb, param_perturbations, save_path='tornado_plot.png'):
    """Tornado/spider plot of parameter sensitivities on t_b."""
    fig, ax = plt.subplots(figsize=(10, 6))

    names = list(param_perturbations.keys())
    low_vals = []
    high_vals = []
    for name in names:
        low, high = param_perturbations[name]
        low_vals.append((low - baseline_tb) / baseline_tb * 100)
        high_vals.append((high - baseline_tb) / baseline_tb * 100)

    y_pos = np.arange(len(names))
    low_vals = np.array(low_vals)
    high_vals = np.array(high_vals)

    ax.barh(y_pos, high_vals, align='center', color=COLORS[0], alpha=0.7, label='+20%')
    ax.barh(y_pos, low_vals, align='center', color=COLORS[3], alpha=0.7, label='-20%')
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names)
    ax.axvline(0, color='k', lw=0.8)
    _style_ax(ax, 'Change in t$_b$ (%)', '', 'Sensitivity Tornado Plot')
    ax.legend(fontsize=10)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_contour(x_vals, y_vals, z_grid, xlabel, ylabel, zlabel,
                  save_path='contour.png', title=''):
    """Contour plot for interaction studies."""
    fig, ax = plt.subplots(figsize=(10, 6))
    X, Y = np.meshgrid(x_vals, y_vals)
    cf = ax.contourf(X, Y, z_grid, levels=15, cmap='viridis')
    cb = plt.colorbar(cf, ax=ax, label=zlabel)
    cs = ax.contour(X, Y, z_grid, levels=10, colors='k', linewidths=0.5, alpha=0.5)
    ax.clabel(cs, inline=True, fontsize=8)
    _style_ax(ax, xlabel, ylabel, title)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_operating_envelope(x_vals, y_vals, eta_grid, xlabel, ylabel,
                             save_path='operating_envelope.png', title='', threshold=0.95):
    """Operating envelope with shaded feasible region."""
    fig, ax = plt.subplots(figsize=(10, 6))
    X, Y = np.meshgrid(x_vals, y_vals)
    ax.contourf(X, Y, eta_grid, levels=15, cmap='RdYlGn')
    plt.colorbar(ax.contourf(X, Y, eta_grid, levels=15, cmap='RdYlGn'), ax=ax,
                 label='Removal efficiency')
    ax.contour(X, Y, eta_grid, levels=[threshold], colors='k', linewidths=2)
    ax.contourf(X, Y, eta_grid, levels=[threshold, 1.0], colors='none',
                hatches=['//'], alpha=0.0)
    _style_ax(ax, xlabel, ylabel, title)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_dynamic_response(sim, title, save_path, t_shock_min=None,
                           ylabel='C/C$_0$', ylim=None):
    """Single-panel dynamic scenario plot."""
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(sim['time_min'], sim['C_outlet'], '-', color=COLORS[0], lw=2)
    if t_shock_min is not None:
        ax.axvline(t_shock_min, color='r', ls='--', lw=1.5, alpha=0.7, label='Shock')
        ax.legend(fontsize=10)
    _style_ax(ax, 'Time (min)', ylabel, title)
    if ylim:
        ax.set_ylim(ylim)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_pareto_2d(df, x_col, y_col, xlabel, ylabel, save_path, title=''):
    """2D Pareto front scatter."""
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.scatter(df[x_col], df[y_col], c=COLORS[0], s=20, alpha=0.7)
    _style_ax(ax, xlabel, ylabel, title)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_pareto_3d(df, save_path='pareto_3d.png'):
    """3D Pareto front scatter."""
    fig = plt.figure(figsize=(12, 8))
    ax = fig.add_subplot(111, projection='3d')
    sc = ax.scatter(df['removal_eta'], df['cost_proxy'], df['V_treated_m3'],
                    c=df['removal_eta'], cmap='viridis', s=20, alpha=0.7)
    ax.set_xlabel('Removal efficiency', fontsize=FONT_LABEL)
    ax.set_ylabel('Cost proxy', fontsize=FONT_LABEL)
    ax.set_zlabel('Volume treated (m3)', fontsize=FONT_LABEL)
    ax.set_title('3D Pareto Front', fontweight='bold', fontsize=13)
    plt.colorbar(sc, ax=ax, label='Removal', shrink=0.6)
    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")


def plot_summary_dashboard(cal_result, val_results, sweep_df, pareto_df, save_path):
    """Summary 2x3 dashboard."""
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))

    # (0,0) Calibration fit
    ax = axes[0, 0]
    sim = cal_result['sim_result']
    ax.plot(cal_result['data_t'], cal_result['data_C'], 'o', color=COLORS[3], ms=3, alpha=0.6)
    ax.plot(sim['time_min'], sim['C_outlet'], '-', color=COLORS[0], lw=2)
    _style_ax(ax, 'Time (min)', 'C/C$_0$', 'Calibration Fit')
    ax.set_ylim(-0.02, 1.05)

    # (0,1) Validation R2 bar chart
    ax = axes[0, 1]
    labels_v = ['B', 'C', 'D', 'E']
    r2_vals = [val_results[lb]['metrics']['r2'] for lb in labels_v]
    bars = ax.bar(labels_v, r2_vals, color=[COLORS[i] for i in range(4)])
    ax.axhline(0.90, color='r', ls='--', alpha=0.5, label='Target R2=0.90')
    _style_ax(ax, 'Curve', 'R$^2$', 'Validation R$^2$')
    ax.set_ylim(0.8, 1.0)
    ax.legend(fontsize=9)

    # (0,2) Sensitivity: pH effect on tb
    ax = axes[0, 2]
    if sweep_df is not None and 'pH' in sweep_df.columns:
        ph_data = sweep_df[(sweep_df['exp_id'] >= 2) & (sweep_df['exp_id'] <= 8)]
        if len(ph_data) > 0 and 'tb_min' in ph_data.columns:
            ax.plot(ph_data['pH'], ph_data['tb_min'], 'o-', color=COLORS[0], lw=2)
    _style_ax(ax, 'pH', 't$_b$ (min)', 'pH Effect on Breakthrough')

    # (1,0) Sensitivity: T effect
    ax = axes[1, 0]
    if sweep_df is not None and 'T' in sweep_df.columns:
        t_data = sweep_df[(sweep_df['exp_id'] >= 9) & (sweep_df['exp_id'] <= 15)]
        if len(t_data) > 0 and 'tb_min' in t_data.columns:
            ax.plot(t_data['T'] - 273.15, t_data['tb_min'], 'o-', color=COLORS[1], lw=2)
    _style_ax(ax, 'Temperature (C)', 't$_b$ (min)', 'Temperature Effect')

    # (1,1) Sensitivity: Q effect
    ax = axes[1, 1]
    if sweep_df is not None and 'Q' in sweep_df.columns:
        q_data = sweep_df[(sweep_df['exp_id'] >= 16) & (sweep_df['exp_id'] <= 20)]
        if len(q_data) > 0 and 'tb_min' in q_data.columns:
            ax.plot(q_data['Q'] * 6e7, q_data['tb_min'], 'o-', color=COLORS[2], lw=2)
    _style_ax(ax, 'Flow rate (mL/min)', 't$_b$ (min)', 'Flow Rate Effect')

    # (1,2) Pareto front (2D)
    ax = axes[1, 2]
    if pareto_df is not None and len(pareto_df) > 0:
        ax.scatter(pareto_df['removal_eta'], pareto_df['cost_proxy'],
                   c=COLORS[0], s=15, alpha=0.6)
    _style_ax(ax, 'Removal efficiency', 'Cost proxy', 'Pareto Front')

    plt.tight_layout()
    plt.savefig(save_path, dpi=DPI, bbox_inches='tight')
    plt.close()
    print(f"Saved: {save_path}")
