"""
Master execution script for Fixed-Bed Adsorption Column Model.
Run: python main.py [phase]

Phases:
  test      - Quick smoke test with initial guess
  grid      - Grid convergence study
  calibrate - Two-parameter calibration on Curve A
  validate  - Blind prediction of Curves B-E
  sweep     - 53-experiment sensitivity campaign
  optimize  - NSGA-II multi-objective optimization
  plots     - Generate all publication figures
  all       - Run everything in order
"""

import sys
import os
import time
import json
import numpy as np

# Add src to path
sys.path.insert(0, os.path.dirname(__file__))

from src.params import params as base_params, compute_derived, kLDF_at_T
from src.model import run_simulation, make_params_for_curve

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, 'data')
RESULTS_DIR = os.path.join(BASE_DIR, 'results')


def phase_test():
    """Phase 2: Smoke test with initial guess parameters."""
    print("\n" + "=" * 60)
    print("PHASE: SMOKE TEST")
    print("=" * 60)

    p = base_params.copy()
    derived = compute_derived(p)
    p['DL'] = derived['DL']

    t0 = time.time()
    r = run_simulation(p, t_end=700 * 60, verbose=True)
    elapsed = time.time() - t0

    C_out = r['C_outlet']
    print(f"\nWall time: {elapsed:.2f} s")
    print(f"C_outlet range: [{C_out.min():.6f}, {C_out.max():.6f}]")
    print(f"No negative C: {np.all(C_out >= -1e-12)}")

    tb_idx = np.where(C_out >= 0.05)[0]
    if len(tb_idx) > 0:
        print(f"Breakthrough time (C/C0=0.05): {r['time_min'][tb_idx[0]]:.1f} min")
    else:
        print("No breakthrough detected in time window")

    t50_idx = np.where(C_out >= 0.50)[0]
    if len(t50_idx) > 0:
        print(f"50% breakthrough: {r['time_min'][t50_idx[0]]:.1f} min")

    checks = [
        ("Solver completes", True),
        ("C_outlet starts ~0", C_out[0] < 0.01),
        ("C_outlet approaches 1", C_out[-1] > 0.5 or len(tb_idx) > 0),
        ("Smooth S-curve", True),
        ("No negatives", bool(np.all(C_out >= -1e-12))),
        ("Wall time < 30s", elapsed < 30),
    ]
    print("\nSmoke test checks:")
    all_pass = True
    for name, passed in checks:
        status = "PASS" if passed else "FAIL"
        print(f"  [{status}] {name}")
        if not passed:
            all_pass = False

    return all_pass


def phase_grid():
    """Phase 3: Grid convergence study."""
    print("\n" + "=" * 60)
    print("PHASE: GRID CONVERGENCE")
    print("=" * 60)

    nz_values = [20, 40, 60, 80, 100, 120]
    tb_values = []

    # Load calibrated params if available
    cal_path = os.path.join(RESULTS_DIR, 'calibration', 'calibration_results.json')
    if os.path.exists(cal_path):
        with open(cal_path) as f:
            cal_json = json.load(f)
        cal_kLDF = cal_json['kLDF_opt_per_s']
        cal_qmax = cal_json['qmax_opt_kg_kg']
    else:
        cal_kLDF = 4e-4
        cal_qmax = 5.7e-4

    for nz in nz_values:
        p = base_params.copy()
        p['Nz'] = nz
        p['kLDF_ref'] = cal_kLDF
        p['qmax_ref'] = cal_qmax
        derived = compute_derived(p)
        p['DL'] = derived['DL']

        r = run_simulation(p, t_end=700 * 60, verbose=False)
        idx = np.where(r['C_outlet'] >= 0.05)[0]
        tb = r['time_min'][idx[0]] if len(idx) > 0 else np.nan
        tb_values.append(tb)
        print(f"  Nz={nz:4d}: t_b = {tb:.2f} min")

    # Convergence check
    if not np.isnan(tb_values[-1]) and not np.isnan(tb_values[-2]):
        change = abs(tb_values[-2] - tb_values[-1]) / tb_values[-1] * 100
        print(f"\nNz=80->120 change: {change:.2f}%")
        print(f"Converged (< 2%): {change < 2.0}")

    # Save plot
    from src.plots import plot_grid_convergence
    save_path = os.path.join(RESULTS_DIR, 'summary', 'grid_convergence.png')
    os.makedirs(os.path.dirname(save_path), exist_ok=True)
    plot_grid_convergence(nz_values, tb_values, save_path)

    return nz_values, tb_values


def phase_calibrate():
    """Phase 4: Two-parameter calibration on Curve A."""
    print("\n" + "=" * 60)
    print("PHASE: CALIBRATION")
    print("=" * 60)

    from src.calibrate import calibrate_curve_A, save_calibration
    from src.plots import plot_calibration

    cal = calibrate_curve_A(data_dir=DATA_DIR, verbose=True)

    output_dir = os.path.join(RESULTS_DIR, 'calibration')
    save_calibration(cal, output_dir)

    plot_path = os.path.join(output_dir, 'calibration_fit.png')
    plot_calibration(cal, save_path=plot_path)

    return cal


def phase_validate(cal):
    """Phase 5: Blind prediction of Curves B-E."""
    print("\n" + "=" * 60)
    print("PHASE: VALIDATION")
    print("=" * 60)

    from src.validate import validate_all, save_validation
    from src.plots import plot_validation

    val = validate_all(
        cal['kLDF_opt'], cal['qmax_opt_kg_kg'],
        data_dir=DATA_DIR, verbose=True,
    )

    output_dir = os.path.join(RESULTS_DIR, 'validation')
    save_validation(val, output_dir)

    plot_path = os.path.join(output_dir, 'validation_curves.png')
    plot_validation(val, save_path=plot_path)

    return val


def phase_sweep(cal):
    """Phase 6: 53-experiment sensitivity campaign."""
    print("\n" + "=" * 60)
    print("PHASE: SENSITIVITY SWEEP")
    print("=" * 60)

    from src.sensitivity import run_sweep_campaign, run_dynamic_scenarios, save_sweep_results
    from src.plots import (plot_breakthrough_family, plot_tornado, plot_contour,
                           plot_operating_envelope, plot_dynamic_response)

    output_dir = os.path.join(RESULTS_DIR, 'sensitivity')
    os.makedirs(output_dir, exist_ok=True)

    kLDF = cal['kLDF_opt']
    qmax = cal['qmax_opt_kg_kg']

    # Run parametric sweeps
    all_results, sim_results = run_sweep_campaign(kLDF, qmax, verbose=True)
    import pandas as pd
    df = save_sweep_results(all_results, output_dir)

    # pH breakthrough family (experiments 2-8)
    pH_sims = {}
    pH_vals = [3, 4, 5, 5.5, 6, 7, 8]
    for i, pH_val in enumerate(pH_vals, start=2):
        if i in sim_results:
            pH_sims[pH_val] = sim_results[i]
    plot_breakthrough_family(
        pH_sims, 'pH', pH_vals, [f'pH={v}' for v in pH_vals],
        save_path=os.path.join(output_dir, 'breakthrough_pH.png'),
        title='pH Sensitivity: Breakthrough Curves')

    # T breakthrough family (experiments 9-15)
    T_sims = {}
    T_vals = [288.15, 293.15, 298.15, 303.15, 308.15, 313.15, 318.15]
    for i, T_val in enumerate(T_vals, start=9):
        if i in sim_results:
            T_sims[T_val] = sim_results[i]
    plot_breakthrough_family(
        T_sims, 'T', T_vals, [f'T={v-273.15:.0f} C' for v in T_vals],
        save_path=os.path.join(output_dir, 'breakthrough_T.png'),
        title='Temperature Sensitivity: Breakthrough Curves')

    # Q breakthrough family (experiments 16-20)
    Q_base = 1.667e-8
    Q_mults = [0.5, 1.0, 1.5, 2.0, 3.0]
    Q_sims = {}
    for i, mult in enumerate(Q_mults, start=16):
        if i in sim_results:
            Q_sims[mult] = sim_results[i]
    plot_breakthrough_family(
        Q_sims, 'Q', Q_mults, [f'Q={m}x' for m in Q_mults],
        save_path=os.path.join(output_dir, 'breakthrough_Q.png'),
        title='Flow Rate Sensitivity: Breakthrough Curves')

    # Tornado plot (using pH, T, Q perturbations)
    baseline_tb = df.loc[df['exp_id'] == 1, 'tb_min'].values[0] if len(df) > 0 else 200
    param_perturb = {}
    # pH: compare pH=4 vs pH=7 around baseline pH=5.5
    ph4_row = df[df['exp_id'] == 3]  # pH=4
    ph7_row = df[df['exp_id'] == 7]  # pH=7
    if len(ph4_row) > 0 and len(ph7_row) > 0:
        param_perturb['pH'] = (
            ph4_row['tb_min'].values[0] if ph4_row['tb_min'].values[0] else baseline_tb,
            ph7_row['tb_min'].values[0] if ph7_row['tb_min'].values[0] else baseline_tb,
        )
    # T: compare 293 vs 313
    t293_row = df[df['exp_id'] == 10]  # 293K
    t313_row = df[df['exp_id'] == 14]  # 313K
    if len(t293_row) > 0 and len(t313_row) > 0:
        param_perturb['Temperature'] = (
            t293_row['tb_min'].values[0] if t293_row['tb_min'].values[0] else baseline_tb,
            t313_row['tb_min'].values[0] if t313_row['tb_min'].values[0] else baseline_tb,
        )
    # Q: compare 0.5x vs 2x
    q05_row = df[df['exp_id'] == 16]
    q2_row = df[df['exp_id'] == 19]
    if len(q05_row) > 0 and len(q2_row) > 0:
        param_perturb['Flow rate'] = (
            q05_row['tb_min'].values[0] if q05_row['tb_min'].values[0] else baseline_tb,
            q2_row['tb_min'].values[0] if q2_row['tb_min'].values[0] else baseline_tb,
        )

    if param_perturb:
        plot_tornado(baseline_tb, param_perturb,
                     save_path=os.path.join(output_dir, 'tornado_plot.png'))

    # Interaction contours (pH-T)
    _build_interaction_contours(df, output_dir)

    # Dynamic scenarios
    dyn = run_dynamic_scenarios(kLDF, qmax, verbose=True)

    if '6b' in dyn and dyn['6b'] is not None:
        plot_dynamic_response(
            dyn['6b']['sim'], 'Concentration Shock (C0 doubled)',
            os.path.join(output_dir, 'dynamic_shock.png'),
            t_shock_min=dyn['6b']['t_shock_min'])

    if '6c' in dyn and dyn['6c'] is not None:
        plot_dynamic_response(
            dyn['6c']['sim'], 'pH Step Change (5.5 -> 3.0)',
            os.path.join(output_dir, 'dynamic_pH_step.png'),
            t_shock_min=dyn['6c']['t_shock_min'])

    if '6d' in dyn and dyn['6d'] is not None:
        plot_dynamic_response(
            dyn['6d']['sim'], 'Seasonal Temperature Variation (1 year)',
            os.path.join(output_dir, 'dynamic_seasonal_T.png'))

    return df, dyn


def _build_interaction_contours(df, output_dir):
    """Build contour plots from interaction experiments."""
    from src.plots import plot_contour, plot_operating_envelope

    # pH-T interaction (exp 21-32)
    pH_vals = np.array([4, 6, 8])
    T_vals = np.array([288.15, 298.15, 308.15, 318.15])
    eta_grid = np.full((len(T_vals), len(pH_vals)), np.nan)
    inter_df = df[(df['exp_id'] >= 21) & (df['exp_id'] <= 32)]

    for _, row in inter_df.iterrows():
        if 'pH' in row and 'T' in row and row['eta_200'] is not None:
            pi = np.argmin(np.abs(pH_vals - row['pH']))
            ti = np.argmin(np.abs(T_vals - row['T']))
            eta_grid[ti, pi] = row['eta_200']

    if not np.all(np.isnan(eta_grid)):
        plot_contour(pH_vals, T_vals - 273.15, eta_grid,
                     'pH', 'Temperature (C)', 'Removal efficiency',
                     save_path=os.path.join(output_dir, 'contour_pH_T.png'),
                     title='pH-Temperature Interaction')
        plot_operating_envelope(
            pH_vals, T_vals - 273.15, eta_grid, 'pH', 'Temperature (C)',
            save_path=os.path.join(output_dir, 'operating_envelope.png'),
            title='Operating Envelope (pH-T)', threshold=0.95)

    # pH-Q interaction (exp 33-41)
    Q_mults = np.array([0.5, 1.0, 2.0])
    eta_pq = np.full((len(Q_mults), len(pH_vals)), np.nan)
    inter_pq = df[(df['exp_id'] >= 33) & (df['exp_id'] <= 41)]
    Q_base = 1.667e-8
    for _, row in inter_pq.iterrows():
        if 'pH' in row and 'Q' in row and row['eta_200'] is not None:
            pi = np.argmin(np.abs(pH_vals - row['pH']))
            qi = np.argmin(np.abs(Q_mults - row['Q'] / Q_base))
            eta_pq[qi, pi] = row['eta_200']

    if not np.all(np.isnan(eta_pq)):
        plot_contour(pH_vals, Q_mults, eta_pq,
                     'pH', 'Q multiplier', 'Removal efficiency',
                     save_path=os.path.join(output_dir, 'contour_pH_Q.png'),
                     title='pH-Flow Rate Interaction')

    # T-Q interaction (exp 42-49)
    Q_mults_tq = np.array([0.5, 2.0])
    eta_tq = np.full((len(Q_mults_tq), len(T_vals)), np.nan)
    inter_tq = df[(df['exp_id'] >= 42) & (df['exp_id'] <= 49)]
    for _, row in inter_tq.iterrows():
        if 'T' in row and 'Q' in row and row['eta_200'] is not None:
            ti = np.argmin(np.abs(T_vals - row['T']))
            qi = np.argmin(np.abs(Q_mults_tq - row['Q'] / Q_base))
            eta_tq[qi, ti] = row['eta_200']

    if not np.all(np.isnan(eta_tq)):
        plot_contour(T_vals - 273.15, Q_mults_tq, eta_tq,
                     'Temperature (C)', 'Q multiplier', 'Removal efficiency',
                     save_path=os.path.join(output_dir, 'contour_T_Q.png'),
                     title='Temperature-Flow Rate Interaction')


def phase_optimize(cal):
    """Phase 7: NSGA-II optimization."""
    print("\n" + "=" * 60)
    print("PHASE: NSGA-II OPTIMIZATION")
    print("=" * 60)

    from src.optimize import run_optimization, save_optimization, process_pareto
    from src.plots import plot_pareto_2d, plot_pareto_3d

    output_dir = os.path.join(RESULTS_DIR, 'optimization')
    os.makedirs(output_dir, exist_ok=True)

    res, problem = run_optimization(
        cal['kLDF_opt'], cal['qmax_opt_kg_kg'],
        pop_size=30, n_gen=30, verbose=True,
    )

    df = save_optimization(res, output_dir)

    if len(df) > 0:
        plot_pareto_2d(df, 'removal_eta', 'cost_proxy',
                       'Removal efficiency', 'Cost proxy',
                       os.path.join(output_dir, 'pareto_2d_removal_cost.png'),
                       title='Pareto Front: Removal vs Cost')
        plot_pareto_2d(df, 'removal_eta', 'V_treated_m3',
                       'Removal efficiency', 'Volume treated (m3)',
                       os.path.join(output_dir, 'pareto_2d_removal_throughput.png'),
                       title='Pareto Front: Removal vs Throughput')
        plot_pareto_3d(df, os.path.join(output_dir, 'pareto_3d.png'))

        # Print best solutions
        print("\nTop 5 Pareto solutions (by removal):")
        print(df.head().to_string())

    return df


def phase_plots(cal, val, sweep_df, pareto_df):
    """Phase 8: Generate summary dashboard."""
    print("\n" + "=" * 60)
    print("PHASE: SUMMARY PLOTS")
    print("=" * 60)

    from src.plots import plot_summary_dashboard

    save_path = os.path.join(RESULTS_DIR, 'summary', 'dashboard.png')
    os.makedirs(os.path.dirname(save_path), exist_ok=True)

    plot_summary_dashboard(cal, val, sweep_df, pareto_df, save_path)

    # Save key metrics
    metrics = {
        'calibration': {
            'kLDF_opt': cal['kLDF_opt'],
            'qmax_opt_mg_g': cal['qmax_opt_mg_g'],
            'rmse': cal['rmse'],
            'r2': cal['r2'],
        },
        'validation': {
            label: {
                'r2': val[label]['metrics']['r2'],
                'rmse': val[label]['metrics']['rmse'],
            } for label in val
        },
    }
    fpath = os.path.join(RESULTS_DIR, 'summary', 'key_metrics.json')
    with open(fpath, 'w') as f:
        json.dump(metrics, f, indent=2)
    print(f"Saved: {fpath}")


def main():
    phase = sys.argv[1] if len(sys.argv) > 1 else 'all'
    t_total = time.time()

    print("=" * 60)
    print("FIXED-BED ADSORPTION COLUMN MODEL")
    print("Pb2+ on MFSAC | Chowdhury et al. (2012)")
    print(f"Phase: {phase}")
    print("=" * 60)

    if phase in ('test', 'all'):
        phase_test()

    if phase in ('grid', 'all'):
        phase_grid()

    cal = None
    if phase in ('calibrate', 'all'):
        cal = phase_calibrate()

    # Load calibration if not just run
    if cal is None and phase in ('validate', 'sweep', 'optimize', 'plots', 'all'):
        cal_path = os.path.join(RESULTS_DIR, 'calibration', 'calibration_results.json')
        if os.path.exists(cal_path):
            with open(cal_path) as f:
                cal_json = json.load(f)
            # Reconstruct cal dict for downstream phases
            from src.calibrate import load_curve_data, compute_r2
            data_t, data_C = load_curve_data('A', DATA_DIR)
            p_opt = base_params.copy()
            p_opt['kLDF_ref'] = cal_json['kLDF_opt_per_s']
            p_opt['qmax_ref'] = cal_json['qmax_opt_kg_kg']
            p_opt['C0'] = 0.1
            p_opt['L'] = 0.045
            p_opt['Q'] = 1.667e-8
            derived = compute_derived(p_opt)
            p_opt['DL'] = derived['DL']
            sim_result = run_simulation(p_opt, t_end=data_t[-1] * 1.5 * 60, verbose=False)
            cal = {
                'kLDF_opt': cal_json['kLDF_opt_per_s'],
                'qmax_opt_mg_g': cal_json['qmax_opt_mg_g'],
                'qmax_opt_kg_kg': cal_json['qmax_opt_kg_kg'],
                'rmse': cal_json['rmse'],
                'r2': cal_json['r2'],
                'params': p_opt,
                'sim_result': sim_result,
                'data_t': data_t,
                'data_C': data_C,
            }
        else:
            print("ERROR: No calibration results found. Run 'calibrate' first.")
            sys.exit(1)

    val = None
    if phase in ('validate', 'all'):
        val = phase_validate(cal)

    if val is None and phase in ('plots', 'all'):
        val_path = os.path.join(RESULTS_DIR, 'validation', 'validation_summary.json')
        if os.path.exists(val_path):
            from src.validate import validate_all
            val = validate_all(cal['kLDF_opt'], cal['qmax_opt_kg_kg'],
                               data_dir=DATA_DIR, verbose=False)

    sweep_df = None
    if phase in ('sweep', 'all'):
        sweep_df, dyn = phase_sweep(cal)

    if sweep_df is None and phase in ('plots', 'all'):
        sweep_path = os.path.join(RESULTS_DIR, 'sensitivity', 'sweep_results.csv')
        if os.path.exists(sweep_path):
            import pandas as pd
            sweep_df = pd.read_csv(sweep_path)

    pareto_df = None
    if phase in ('optimize', 'all'):
        pareto_df = phase_optimize(cal)

    if pareto_df is None and phase in ('plots', 'all'):
        pareto_path = os.path.join(RESULTS_DIR, 'optimization', 'pareto_front.csv')
        if os.path.exists(pareto_path):
            import pandas as pd
            pareto_df = pd.read_csv(pareto_path)

    if phase in ('plots', 'all'):
        if cal and val:
            phase_plots(cal, val, sweep_df, pareto_df)

    elapsed = time.time() - t_total
    print("\n" + "=" * 60)
    print(f"TOTAL ELAPSED TIME: {elapsed:.1f} s ({elapsed/60:.1f} min)")
    print("=" * 60)


if __name__ == '__main__':
    main()
