"""
Calibration Module: Two-parameter fit (k_LDF, q_max_eff) against Curve A
using differential_evolution.
"""

import numpy as np
import json
import os
import time
from scipy.optimize import differential_evolution

from .params import params as base_params, curve_conditions, compute_derived
from .model import run_simulation


def load_curve_data(label, data_dir=None):
    """Load breakthrough curve data from CSV."""
    if data_dir is None:
        data_dir = os.path.join(os.path.dirname(__file__), '..', 'data')
    fpath = os.path.join(data_dir, f'curve_{label}.csv')
    data = np.loadtxt(fpath, delimiter=',', skiprows=7)
    return data[:, 0], data[:, 1]


def compute_rmse(model_t, model_C, data_t, data_C):
    model_C_interp = np.interp(data_t, model_t, model_C)
    return np.sqrt(np.mean((model_C_interp - data_C)**2))


def compute_r2(model_t, model_C, data_t, data_C):
    model_C_interp = np.interp(data_t, model_t, model_C)
    ss_res = np.sum((data_C - model_C_interp)**2)
    ss_tot = np.sum((data_C - np.mean(data_C))**2)
    if ss_tot == 0:
        return 0.0
    return 1.0 - ss_res / ss_tot


def objective(x, base_p, data_t, data_C, curve_label, nz_cal=40):
    """Objective: RMSE in log10 parameter space."""
    log_kLDF, log_qmax = x
    kLDF = 10**log_kLDF
    qmax_mg_g = 10**log_qmax
    qmax_kg_kg = qmax_mg_g * 1e-3

    p = base_p.copy()
    cond = curve_conditions[curve_label]
    p['C0'] = cond['C0']
    p['L'] = cond['L']
    p['Q'] = cond['Q']
    p['kLDF_ref'] = kLDF
    p['qmax_ref'] = qmax_kg_kg
    p['Nz'] = nz_cal
    p['rtol'] = 1e-6
    p['atol'] = 1e-8

    derived = compute_derived(p)
    p['DL'] = derived['DL']

    t_end = data_t[-1] * 1.5 * 60

    try:
        result = run_simulation(p, t_end=t_end, verbose=False)
        rmse = compute_rmse(result['time_min'], result['C_outlet'], data_t, data_C)
    except Exception:
        rmse = 10.0
    return rmse


def calibrate_curve_A(data_dir=None, verbose=True):
    """Run two-parameter calibration against Curve A."""
    data_t, data_C = load_curve_data('A', data_dir)

    if verbose:
        print("=" * 60)
        print("CALIBRATION: Curve A (C0=100, L=4.5, Q=1)")
        print("=" * 60)
        print(f"Data points: {len(data_t)}, Time range: {data_t[0]:.0f}-{data_t[-1]:.0f} min")

    # With corrected rho_p=1100, eps_b=0.38, the sink is ~1795
    # so q_max_eff needs to be very small (~0.3-2 mg/g)
    bounds = [
        (-5, -1),                        # log10(k_LDF): 1e-5 to 0.1 s^-1
        (np.log10(0.1), np.log10(30)),   # log10(q_max): 0.1 to 30 mg/g
    ]

    gen_count = [0]

    def callback(xk, convergence=None):
        gen_count[0] += 1
        if verbose and gen_count[0] % 10 == 0:
            kLDF = 10**xk[0]
            qmax = 10**xk[1]
            print(f"  Gen {gen_count[0]}: k_LDF={kLDF:.3e}, qmax={qmax:.2f} mg/g")

    t_start = time.time()

    opt = differential_evolution(
        objective, bounds,
        args=(base_params, data_t, data_C, 'A', 40),
        popsize=10,
        maxiter=30,
        tol=1e-5,
        seed=42,
        polish=True,
        callback=callback if verbose else None,
        workers=1,
    )

    elapsed = time.time() - t_start

    kLDF_opt = 10**opt.x[0]
    qmax_opt = 10**opt.x[1]
    rmse = opt.fun

    # Final simulation for R2
    p_opt = base_params.copy()
    cond = curve_conditions['A']
    p_opt['C0'] = cond['C0']
    p_opt['L'] = cond['L']
    p_opt['Q'] = cond['Q']
    p_opt['kLDF_ref'] = kLDF_opt
    p_opt['qmax_ref'] = qmax_opt * 1e-3
    derived = compute_derived(p_opt)
    p_opt['DL'] = derived['DL']

    result_sim = run_simulation(p_opt, t_end=data_t[-1] * 1.5 * 60, verbose=False)
    r2 = compute_r2(result_sim['time_min'], result_sim['C_outlet'], data_t, data_C)

    if verbose:
        print()
        print("CALIBRATION RESULTS")
        print(f"  k_LDF_opt:  {kLDF_opt:.6e} 1/s")
        print(f"  q_max_opt:  {qmax_opt:.4f} mg/g (batch: 25.00)")
        print(f"  Efficiency: {qmax_opt/25.0:.1%}")
        print(f"  RMSE:       {rmse:.6f}")
        print(f"  R2:         {r2:.6f}")
        print(f"  Wall time:  {elapsed:.1f} s")
        print(f"  Converged:  {opt.success}")

    return {
        'kLDF_opt': kLDF_opt,
        'qmax_opt_mg_g': qmax_opt,
        'qmax_opt_kg_kg': qmax_opt * 1e-3,
        'rmse': float(rmse),
        'r2': float(r2),
        'params': p_opt,
        'sim_result': result_sim,
        'data_t': data_t,
        'data_C': data_C,
        'elapsed': elapsed,
    }


def save_calibration(cal_result, output_dir):
    """Save calibration results to JSON."""
    os.makedirs(output_dir, exist_ok=True)
    info = {
        'kLDF_opt_per_s': cal_result['kLDF_opt'],
        'qmax_opt_mg_g': cal_result['qmax_opt_mg_g'],
        'qmax_opt_kg_kg': cal_result['qmax_opt_kg_kg'],
        'rmse': cal_result['rmse'],
        'r2': cal_result['r2'],
        'column_efficiency_pct': cal_result['qmax_opt_mg_g'] / 25.0 * 100,
        'elapsed_s': cal_result['elapsed'],
    }
    fpath = os.path.join(output_dir, 'calibration_results.json')
    with open(fpath, 'w') as f:
        json.dump(info, f, indent=2)
    print(f"Saved: {fpath}")
