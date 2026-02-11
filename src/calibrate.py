"""
Calibration Module
===================
Fits model parameters (k_LDF, q_max_eff) against experimental
breakthrough curve data using scipy.optimize.

Two-parameter calibration:
  1. k_LDF: LDF mass transfer coefficient [s⁻¹]
  2. q_max_eff: Column-effective maximum capacity [kg/kg]
     (typically < batch Langmuir q_max due to dynamic conditions)

Objective: minimize RMSE between model and experimental C/C₀ vs time.
"""

import numpy as np
from scipy.optimize import differential_evolution, minimize
import os
import sys
import time

from params import params as base_params, curve_conditions
from model import run_simulation


def load_curve_data(label, data_dir='../curves'):
    """Load reconstructed breakthrough curve data."""
    fpath = os.path.join(data_dir, f'curve_{label}.csv')
    if not os.path.exists(fpath):
        # Try absolute path
        fpath = f'/home/claude/curves/curve_{label}.csv'
    data = np.loadtxt(fpath, delimiter=',', skiprows=7)  # skip header lines
    return data[:, 0], data[:, 1]  # time_min, C_over_C0


def compute_rmse(model_t, model_C, data_t, data_C):
    """Compute RMSE by interpolating model onto data time points."""
    model_C_interp = np.interp(data_t, model_t, model_C)
    residuals = model_C_interp - data_C
    rmse = np.sqrt(np.mean(residuals**2))
    return rmse


def compute_r2(model_t, model_C, data_t, data_C):
    """Compute R² by interpolating model onto data time points."""
    model_C_interp = np.interp(data_t, model_t, model_C)
    ss_res = np.sum((data_C - model_C_interp)**2)
    ss_tot = np.sum((data_C - np.mean(data_C))**2)
    return 1.0 - ss_res / ss_tot


def objective(x, base_p, data_t, data_C, curve_label, verbose=False):
    """
    Objective function for calibration.

    Parameters
    ----------
    x : array-like
        [log10(k_LDF), log10(q_max_eff_mg_g)]
        Using log-space for better optimization landscape
    base_p : dict
        Base parameter dictionary
    data_t, data_C : arrays
        Experimental breakthrough curve (time in min, C/C0)
    curve_label : str
        Curve identifier (for setting operating conditions)

    Returns
    -------
    rmse : float
        Root mean square error
    """
    log_kLDF, log_qmax = x
    kLDF = 10**log_kLDF
    qmax_mg_g = 10**log_qmax
    qmax_kg_kg = qmax_mg_g / 1000.0  # convert mg/g -> kg/kg... no

    # Unit conversion: mg/g = g/kg = 1e-3 kg/kg
    qmax_kg_kg = qmax_mg_g * 1e-3  # e.g., 7 mg/g = 0.007 kg/kg

    # Build parameter dict for this curve
    p = base_p.copy()
    cond = curve_conditions[curve_label]
    p['C0'] = cond['C0']
    p['L'] = cond['L']
    p['Q'] = cond['Q']
    p['kLDF_ref'] = kLDF
    p['qmax_ref'] = qmax_kg_kg

    # Determine simulation end time (1.5x the last data point)
    t_end = data_t[-1] * 1.5 * 60  # convert to seconds

    try:
        result = run_simulation(p, t_end=t_end, verbose=False)
        rmse = compute_rmse(result['time_min'], result['C_outlet'], data_t, data_C)
    except Exception as e:
        if verbose:
            print(f"  Solver failed: {e}")
        rmse = 10.0  # penalty for failed runs

    if verbose:
        print(f"  k_LDF={kLDF:.3e}, qmax={qmax_mg_g:.2f} mg/g -> RMSE={rmse:.6f}")

    return rmse


def calibrate_curve_A(data_dir='../curves', method='differential_evolution',
                       verbose=True):
    """
    Run two-parameter calibration against Curve A.

    Returns
    -------
    result : dict
        'kLDF_opt': optimal k_LDF [s⁻¹]
        'qmax_opt_mg_g': optimal q_max [mg/g]
        'qmax_opt_kg_kg': optimal q_max [kg/kg]
        'rmse': final RMSE
        'r2': R² of fit
        'params': optimized parameter dict
    """
    # Load data
    data_t, data_C = load_curve_data('A', data_dir)

    if verbose:
        print("=" * 60)
        print("CALIBRATION: Curve A (C₀=100, L=4.5, Q=1)")
        print("=" * 60)
        print(f"Data points: {len(data_t)}")
        print(f"Time range: {data_t[0]:.0f} - {data_t[-1]:.0f} min")
        print(f"Calibrating: k_LDF and q_max_eff")
        print()

    # Parameter bounds (in log10 space)
    # k_LDF: 1e-5 to 1e-2 s⁻¹
    # q_max: 3 to 30 mg/g
    bounds = [
        (-5, -2),          # log10(k_LDF)
        (np.log10(3), np.log10(30)),  # log10(q_max in mg/g)
    ]

    t_start = time.time()

    if method == 'differential_evolution':
        # Global optimization (robust, no initial guess needed)
        callback_count = [0]

        def callback(xk, convergence=None):
            callback_count[0] += 1
            if verbose and callback_count[0] % 5 == 0:
                kLDF = 10**xk[0]
                qmax = 10**xk[1]
                obj = objective(xk, base_params, data_t, data_C, 'A')
                print(f"  Gen {callback_count[0]}: k_LDF={kLDF:.3e}, "
                      f"qmax={qmax:.2f} mg/g, RMSE={obj:.6f}")

        if verbose:
            print("Running differential evolution (global search)...")

        opt = differential_evolution(
            objective, bounds,
            args=(base_params, data_t, data_C, 'A', False),
            maxiter=50,
            tol=1e-6,
            seed=42,
            polish=True,
            callback=callback if verbose else None,
            workers=1,
        )
    else:
        # Local optimization from educated initial guess
        x0 = [np.log10(8e-5), np.log10(7.0)]  # k_LDF~8e-5, qmax~7 mg/g
        if verbose:
            print(f"Running Nelder-Mead from initial guess...")
            print(f"  k_LDF_0 = {10**x0[0]:.3e}, qmax_0 = {10**x0[1]:.2f} mg/g")

        opt = minimize(
            objective, x0,
            args=(base_params, data_t, data_C, 'A', False),
            method='Nelder-Mead',
            bounds=bounds,
            options={'maxiter': 200, 'xatol': 1e-4, 'fatol': 1e-6},
        )

    elapsed = time.time() - t_start

    # Extract optimal parameters
    kLDF_opt = 10**opt.x[0]
    qmax_opt = 10**opt.x[1]  # mg/g
    rmse = opt.fun

    # Compute R²
    p_opt = base_params.copy()
    cond = curve_conditions['A']
    p_opt['C0'] = cond['C0']
    p_opt['L'] = cond['L']
    p_opt['Q'] = cond['Q']
    p_opt['kLDF_ref'] = kLDF_opt
    p_opt['qmax_ref'] = qmax_opt * 1e-3  # to kg/kg

    result_sim = run_simulation(p_opt, t_end=data_t[-1]*1.5*60, verbose=False)
    r2 = compute_r2(result_sim['time_min'], result_sim['C_outlet'], data_t, data_C)

    if verbose:
        print()
        print("=" * 60)
        print("CALIBRATION RESULTS")
        print("=" * 60)
        print(f"Optimal k_LDF:  {kLDF_opt:.6e} s⁻¹")
        print(f"Optimal q_max:  {qmax_opt:.4f} mg/g (batch: 25.00 mg/g)")
        print(f"Column efficiency: {qmax_opt/25.0:.1%}")
        print(f"RMSE:           {rmse:.6f}")
        print(f"R²:             {r2:.6f}")
        print(f"Elapsed time:   {elapsed:.1f} s")
        print(f"Function evals: {opt.nfev}")
        print(f"Converged:      {opt.success}")

    return {
        'kLDF_opt': kLDF_opt,
        'qmax_opt_mg_g': qmax_opt,
        'qmax_opt_kg_kg': qmax_opt * 1e-3,
        'rmse': rmse,
        'r2': r2,
        'params': p_opt,
        'sim_result': result_sim,
        'data_t': data_t,
        'data_C': data_C,
        'opt_result': opt,
    }


def plot_calibration(cal_result, save_path='calibration_fit.png'):
    """Plot calibration result: model vs data."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    data_t = cal_result['data_t']
    data_C = cal_result['data_C']
    sim = cal_result['sim_result']

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    # Panel A: Breakthrough curve fit
    ax = axes[0]
    ax.plot(data_t, data_C, 'ro', ms=4, alpha=0.7, label='Yoon-Nelson reconstruction')
    ax.plot(sim['time_min'], sim['C_outlet'], 'b-', lw=2, label='MOL model (calibrated)')
    ax.set_xlabel('Time (min)', fontsize=12)
    ax.set_ylabel('C/C₀', fontsize=12)
    ax.set_title('(a) Calibration: Curve A', fontweight='bold', fontsize=13)
    ax.legend(fontsize=10)
    ax.set_xlim(0, max(data_t) * 1.1)
    ax.set_ylim(-0.02, 1.05)
    ax.grid(True, alpha=0.3)

    # Add parameter annotation
    kLDF = cal_result['kLDF_opt']
    qmax = cal_result['qmax_opt_mg_g']
    rmse = cal_result['rmse']
    r2 = cal_result['r2']
    ax.text(0.05, 0.95,
            f"k_LDF = {kLDF:.3e} s⁻¹\n"
            f"q_max = {qmax:.2f} mg/g\n"
            f"RMSE = {rmse:.4f}\n"
            f"R² = {r2:.4f}",
            transform=ax.transAxes, fontsize=9, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    # Panel B: Residuals
    ax = axes[1]
    model_C_interp = np.interp(data_t, sim['time_min'], sim['C_outlet'])
    residuals = data_C - model_C_interp
    ax.stem(data_t, residuals, linefmt='b-', markerfmt='bo', basefmt='k-',
            label='Residuals')
    ax.axhline(0, color='k', lw=0.8)
    ax.axhline(0.03, color='r', ls='--', lw=0.8, alpha=0.5, label='±3% target')
    ax.axhline(-0.03, color='r', ls='--', lw=0.8, alpha=0.5)
    ax.set_xlabel('Time (min)', fontsize=12)
    ax.set_ylabel('Residual (data − model)', fontsize=12)
    ax.set_title('(b) Residual Analysis', fontweight='bold', fontsize=13)
    ax.legend(fontsize=9)
    ax.set_xlim(0, max(data_t) * 1.1)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(save_path, dpi=200, bbox_inches='tight')
    print(f"Calibration plot saved: {save_path}")
    plt.close()


# =============================================================================
# MAIN
# =============================================================================
if __name__ == '__main__':
    print("Starting calibration...\n")

    # Run calibration
    cal = calibrate_curve_A(
        data_dir='/home/claude/curves',
        method='differential_evolution',
        verbose=True,
    )

    # Plot
    plot_calibration(cal, save_path='/home/claude/fixedbed/calibration_fit.png')

    # Save optimal parameters
    print("\n--- OPTIMAL PARAMETER DICT UPDATE ---")
    print(f"params['kLDF_ref'] = {cal['kLDF_opt']:.6e}")
    print(f"params['qmax_ref'] = {cal['qmax_opt_kg_kg']:.6e}  # {cal['qmax_opt_mg_g']:.4f} mg/g")
