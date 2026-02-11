"""
Validation Module: Blind prediction of Curves B-E using calibrated parameters.
NO re-fitting allowed -- k_LDF and q_max_eff are frozen from calibration.
"""

import numpy as np
import json
import os

from .params import params as base_params, curve_conditions, compute_derived
from .model import run_simulation
from .calibrate import load_curve_data, compute_rmse, compute_r2


def find_breakthrough_time(time_arr, C_arr, threshold):
    """Find time when C/C0 first reaches a threshold."""
    idx = np.where(C_arr >= threshold)[0]
    if len(idx) == 0:
        return np.nan
    return time_arr[idx[0]]


def validate_curve(curve_label, kLDF_opt, qmax_opt_kg_kg, data_dir=None, verbose=True):
    """Run blind prediction for one validation curve."""
    data_t, data_C = load_curve_data(curve_label, data_dir)

    p = base_params.copy()
    cond = curve_conditions[curve_label]
    p['C0'] = cond['C0']
    p['L'] = cond['L']
    p['Q'] = cond['Q']
    p['kLDF_ref'] = kLDF_opt
    p['qmax_ref'] = qmax_opt_kg_kg
    derived = compute_derived(p)
    p['DL'] = derived['DL']

    t_end = data_t[-1] * 1.5 * 60
    result = run_simulation(p, t_end=t_end, verbose=False)

    rmse = compute_rmse(result['time_min'], result['C_outlet'], data_t, data_C)
    r2 = compute_r2(result['time_min'], result['C_outlet'], data_t, data_C)

    # Breakthrough / exhaustion times
    tb_model = find_breakthrough_time(result['time_min'], result['C_outlet'], 0.05)
    te_model = find_breakthrough_time(result['time_min'], result['C_outlet'], 0.95)
    tb_data = find_breakthrough_time(data_t, data_C, 0.05)
    te_data = find_breakthrough_time(data_t, data_C, 0.95)

    dtb_rel = abs(tb_model - tb_data) / tb_data if not np.isnan(tb_data) and tb_data > 0 else np.nan
    dte_rel = abs(te_model - te_data) / te_data if not np.isnan(te_data) and te_data > 0 else np.nan

    metrics = {
        'curve': curve_label,
        'label': cond['label'],
        'rmse': float(rmse),
        'r2': float(r2),
        'tb_model_min': float(tb_model) if not np.isnan(tb_model) else None,
        'tb_data_min': float(tb_data) if not np.isnan(tb_data) else None,
        'te_model_min': float(te_model) if not np.isnan(te_model) else None,
        'te_data_min': float(te_data) if not np.isnan(te_data) else None,
        'dtb_rel': float(dtb_rel) if not np.isnan(dtb_rel) else None,
        'dte_rel': float(dte_rel) if not np.isnan(dte_rel) else None,
    }

    if verbose:
        print(f"  Curve {curve_label}: R2={r2:.4f}, RMSE={rmse:.4f}, "
              f"tb_err={dtb_rel*100:.1f}%" if dtb_rel is not None and not np.isnan(dtb_rel)
              else f"  Curve {curve_label}: R2={r2:.4f}, RMSE={rmse:.4f}")

    return metrics, result, data_t, data_C


def validate_all(kLDF_opt, qmax_opt_kg_kg, data_dir=None, verbose=True):
    """Run validation on all curves B-E."""
    if verbose:
        print("=" * 60)
        print("VALIDATION: Blind prediction of Curves B-E")
        print("=" * 60)
        print(f"  k_LDF = {kLDF_opt:.6e} 1/s (frozen)")
        print(f"  q_max = {qmax_opt_kg_kg*1000:.4f} mg/g (frozen)")
        print()

    results = {}
    for label in ['B', 'C', 'D', 'E']:
        metrics, sim, dt, dc = validate_curve(
            label, kLDF_opt, qmax_opt_kg_kg, data_dir, verbose)
        results[label] = {
            'metrics': metrics,
            'sim': sim,
            'data_t': dt,
            'data_C': dc,
        }

    if verbose:
        print()
        passed = all(
            results[lb]['metrics']['r2'] >= (0.85 if lb == 'E' else 0.90)
            for lb in ['B', 'C', 'D', 'E']
        )
        print(f"Validation {'PASSED' if passed else 'NEEDS REVIEW'}")

    return results


def save_validation(val_results, output_dir):
    """Save validation summary to JSON."""
    os.makedirs(output_dir, exist_ok=True)
    summary = {label: val_results[label]['metrics'] for label in val_results}
    fpath = os.path.join(output_dir, 'validation_summary.json')
    with open(fpath, 'w') as f:
        json.dump(summary, f, indent=2)
    print(f"Saved: {fpath}")
