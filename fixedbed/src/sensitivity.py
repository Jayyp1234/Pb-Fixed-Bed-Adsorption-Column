"""
Sensitivity Analysis Module: 53-experiment campaign
Covers pH sweeps, T sweeps, Q sweeps, interactions, and dynamic scenarios.
"""

import numpy as np
import os
import json
import pandas as pd

from .params import params as base_params, compute_derived, kLDF_at_T
from .model import run_simulation


def _make_run_params(kLDF_opt, qmax_opt_kg_kg, **overrides):
    """Build params dict with calibrated values and optional overrides."""
    p = base_params.copy()
    p['kLDF_ref'] = kLDF_opt
    p['qmax_ref'] = qmax_opt_kg_kg
    for k, v in overrides.items():
        p[k] = v
    derived = compute_derived(p)
    p['DL'] = derived['DL']
    return p


def _extract_metrics(result, p, service_time_min=200.0):
    """Extract key metrics from a simulation result."""
    t_min = result['time_min']
    C_out = result['C_outlet']

    tb = _find_time(t_min, C_out, 0.05)
    t50 = _find_time(t_min, C_out, 0.50)
    te = _find_time(t_min, C_out, 0.95)

    # Removal efficiency at service time
    idx_service = np.searchsorted(t_min, service_time_min)
    if idx_service >= len(t_min):
        idx_service = len(t_min) - 1
    # eta = 1 - integral(C_out)/( C0 * t_service )
    t_s = result['time_s']
    mask = t_s <= service_time_min * 60
    if np.sum(mask) > 1:
        eta = 1.0 - np.trapz(C_out[mask], t_s[mask]) / (service_time_min * 60)
    else:
        eta = np.nan

    Vb = p['Q'] * tb * 60 if not np.isnan(tb) else np.nan

    return {
        'tb_min': float(tb) if not np.isnan(tb) else None,
        't50_min': float(t50) if not np.isnan(t50) else None,
        'te_min': float(te) if not np.isnan(te) else None,
        'eta_200': float(eta) if not np.isnan(eta) else None,
        'Vb_m3': float(Vb) if not np.isnan(Vb) else None,
    }


def _find_time(t, C, threshold):
    idx = np.where(C >= threshold)[0]
    if len(idx) == 0:
        return np.nan
    return t[idx[0]]


def run_sweep_campaign(kLDF_opt, qmax_opt_kg_kg, verbose=True):
    """Run the full 53-experiment sensitivity campaign."""
    all_results = []

    def _run_one(exp_id, desc, extra_kw, t_end_min=700):
        p = _make_run_params(kLDF_opt, qmax_opt_kg_kg, **extra_kw)
        derived = compute_derived(p)
        t_end = t_end_min * 60
        r = run_simulation(p, t_end=t_end, verbose=False)
        m = _extract_metrics(r, p)
        m['exp_id'] = exp_id
        m['description'] = desc
        m.update(extra_kw)
        if verbose:
            tb_str = f"{m['tb_min']:.1f}" if m['tb_min'] else "N/A"
            print(f"  [{exp_id:2d}] {desc:45s} tb={tb_str} min")
        return m, r

    if verbose:
        print("=" * 60)
        print("SENSITIVITY ANALYSIS: 53-Experiment Campaign")
        print("=" * 60)

    sim_results = {}

    # Group 1: Baseline
    m, r = _run_one(1, "Baseline", {})
    all_results.append(m)
    sim_results[1] = r

    # Group 2: pH Sweep (7 runs)
    if verbose:
        print("\n--- pH Sweep ---")
    for i, pH_val in enumerate([3, 4, 5, 5.5, 6, 7, 8], start=2):
        m, r = _run_one(i, f"pH={pH_val}", {'pH': pH_val})
        all_results.append(m)
        sim_results[i] = r

    # Group 3: Temperature Sweep (7 runs)
    if verbose:
        print("\n--- Temperature Sweep ---")
    for i, T_val in enumerate([288.15, 293.15, 298.15, 303.15, 308.15, 313.15, 318.15], start=9):
        m, r = _run_one(i, f"T={T_val-273.15:.0f} C", {'T': T_val})
        all_results.append(m)
        sim_results[i] = r

    # Group 4: Flow Rate Sweep (5 runs)
    if verbose:
        print("\n--- Flow Rate Sweep ---")
    Q_base = 1.667e-8
    for i, mult in enumerate([0.5, 1.0, 1.5, 2.0, 3.0], start=16):
        Q_val = Q_base * mult
        m, r = _run_one(i, f"Q={mult}x ({Q_val*6e7:.1f} mL/min)", {'Q': Q_val}, t_end_min=700/mult)
        all_results.append(m)
        sim_results[i] = r

    # Group 5a: pH-T Interaction (12 runs)
    if verbose:
        print("\n--- pH-T Interaction ---")
    exp_id = 21
    for pH_val in [4, 6, 8]:
        for T_val in [288.15, 298.15, 308.15, 318.15]:
            m, r = _run_one(exp_id, f"pH={pH_val}, T={T_val-273.15:.0f} C",
                            {'pH': pH_val, 'T': T_val})
            all_results.append(m)
            sim_results[exp_id] = r
            exp_id += 1

    # Group 5b: pH-Flow Interaction (9 runs)
    if verbose:
        print("\n--- pH-Flow Interaction ---")
    for pH_val in [4, 6, 8]:
        for Q_mult in [0.5, 1.0, 2.0]:
            Q_val = Q_base * Q_mult
            m, r = _run_one(exp_id, f"pH={pH_val}, Q={Q_mult}x",
                            {'pH': pH_val, 'Q': Q_val}, t_end_min=700/Q_mult)
            all_results.append(m)
            sim_results[exp_id] = r
            exp_id += 1

    # Group 5c: T-Flow Interaction (8 runs)
    if verbose:
        print("\n--- T-Flow Interaction ---")
    for T_val in [288.15, 298.15, 308.15, 318.15]:
        for Q_mult in [0.5, 2.0]:
            Q_val = Q_base * Q_mult
            m, r = _run_one(exp_id, f"T={T_val-273.15:.0f} C, Q={Q_mult}x",
                            {'T': T_val, 'Q': Q_val}, t_end_min=700/Q_mult)
            all_results.append(m)
            sim_results[exp_id] = r
            exp_id += 1

    # Total so far: 1+7+7+5+12+9+8 = 49 parametric runs
    # Group 6: Dynamic Scenarios (4 runs) - handled separately
    if verbose:
        print(f"\nParametric experiments: {len(all_results)}")

    return all_results, sim_results


def run_dynamic_scenarios(kLDF_opt, qmax_opt_kg_kg, verbose=True):
    """Run 4 dynamic scenarios (6a-6d)."""
    if verbose:
        print("\n--- Dynamic Scenarios ---")

    results = {}

    # 6a: Startup transient (standard simulation, capture q(z,t) snapshots)
    p = _make_run_params(kLDF_opt, qmax_opt_kg_kg)
    derived = compute_derived(p)
    t_end = derived['EBCT'] * 10
    snapshots_min = [5, 10, 20, 30]
    t_eval = np.sort(np.unique(np.concatenate([
        np.linspace(0, t_end, 500),
        np.array([s * 60 for s in snapshots_min])
    ])))
    r = run_simulation(p, t_end=t_end, t_eval=t_eval, verbose=False)
    # Time to 1% C0 at outlet
    t_1pct = _find_time(r['time_min'], r['C_outlet'], 0.01)
    results['6a'] = {'sim': r, 't_1pct_min': t_1pct, 'snapshots_min': snapshots_min}
    if verbose:
        print(f"  6a Startup: t(1% breakthrough) = {t_1pct:.1f} min")

    # 6b: Concentration shock at 0.5*t_b
    tb_baseline = _find_time(r['time_min'], r['C_outlet'], 0.05)
    t_shock = 0.5 * tb_baseline * 60  # in seconds

    def C_feed_shock(t):
        return p['C0'] if t < t_shock else 2.0 * p['C0']

    p_shock = _make_run_params(kLDF_opt, qmax_opt_kg_kg)
    t_end_shock = tb_baseline * 2.0 * 60
    r_shock = run_simulation(p_shock, t_end=t_end_shock, verbose=False,
                              C_feed_func=C_feed_shock)
    results['6b'] = {'sim': r_shock, 't_shock_min': t_shock / 60}
    if verbose:
        print(f"  6b Conc shock at t={t_shock/60:.1f} min, C0 doubled")

    # 6c: pH step-change (5.5 -> 3.0)
    def pH_step(t):
        return 5.5 if t < t_shock else 3.0

    p_pH = _make_run_params(kLDF_opt, qmax_opt_kg_kg)
    r_pH = run_simulation(p_pH, t_end=t_end_shock, verbose=False,
                           pH_func=pH_step)
    # Check for desorption spike
    max_cout = np.max(r_pH['C_outlet'])
    results['6c'] = {'sim': r_pH, 't_shock_min': t_shock / 60, 'max_C_over_C0': float(max_cout)}
    if verbose:
        print(f"  6c pH step 5.5->3.0 at t={t_shock/60:.1f} min, max C/C0={max_cout:.3f}")

    # 6d: Seasonal temperature variation (1 year)
    t_year = 365.25 * 24 * 3600
    t_end_season = t_year
    # Coarser time resolution for year-long sim
    t_eval_season = np.linspace(0, t_end_season, 1000)

    def T_seasonal(t):
        return 303.15 + 10.0 * np.sin(2 * np.pi * t / t_year)

    p_season = _make_run_params(kLDF_opt, qmax_opt_kg_kg)
    # Use coarser grid for speed
    p_season['Nz'] = 40
    p_season['rtol'] = 1e-6
    p_season['atol'] = 1e-8
    try:
        r_season = run_simulation(p_season, t_end=t_end_season, t_eval=t_eval_season,
                                   verbose=False, T_func=T_seasonal)
        results['6d'] = {'sim': r_season}
        if verbose:
            print(f"  6d Seasonal T: 1-year simulation complete")
    except Exception as e:
        if verbose:
            print(f"  6d Seasonal T: FAILED - {e}")
        results['6d'] = None

    return results


def save_sweep_results(all_results, output_dir):
    """Save sweep results to CSV."""
    os.makedirs(output_dir, exist_ok=True)
    df = pd.DataFrame(all_results)
    fpath = os.path.join(output_dir, 'sweep_results.csv')
    df.to_csv(fpath, index=False)
    print(f"Saved: {fpath}")
    return df
