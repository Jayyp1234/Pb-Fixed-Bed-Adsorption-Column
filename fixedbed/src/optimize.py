"""
NSGA-II Multi-Objective Optimization Module
Decision variables: pH, T, Q
Objectives: maximize removal, minimize cost, maximize throughput
"""

import numpy as np
import os
import json
import pandas as pd

from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import Problem
from pymoo.optimize import minimize as pymoo_minimize
from pymoo.termination import get_termination

from .params import params as base_params, compute_derived
from .model import run_simulation
from .sensitivity import _find_time


class FixedBedProblem(Problem):
    def __init__(self, kLDF_opt, qmax_opt_kg_kg, service_time_min=200.0):
        super().__init__(
            n_var=3,
            n_obj=3,
            n_ieq_constr=1,
            xl=np.array([3.0, 288.15, 8.335e-9]),
            xu=np.array([9.0, 318.15, 5.001e-8]),
        )
        self.kLDF_opt = kLDF_opt
        self.qmax_opt_kg_kg = qmax_opt_kg_kg
        self.service_time_min = service_time_min
        self.eval_count = 0

    def _evaluate(self, X, out, *args, **kwargs):
        pop_size = X.shape[0]
        F = np.zeros((pop_size, 3))
        G = np.zeros((pop_size, 1))

        for i in range(pop_size):
            pH_set, T_set, Q_set = X[i]

            p = base_params.copy()
            p['kLDF_ref'] = self.kLDF_opt
            p['qmax_ref'] = self.qmax_opt_kg_kg
            p['pH'] = pH_set
            p['T'] = T_set
            p['Q'] = Q_set
            p['Nz'] = 20  # coarser for speed
            p['rtol'] = 1e-4
            p['atol'] = 1e-6
            derived = compute_derived(p)
            p['DL'] = derived['DL']

            t_service_s = self.service_time_min * 60
            t_end = t_service_s * 1.5

            try:
                r = run_simulation(p, t_end=t_end, verbose=False)
                t_min = r['time_min']
                C_out = r['C_outlet']
                t_s = r['time_s']

                # Removal efficiency
                mask = t_s <= t_service_s
                if np.sum(mask) > 1:
                    eta = 1.0 - np.trapz(C_out[mask], t_s[mask]) / t_service_s
                else:
                    eta = 0.0

                # Cost proxy
                alpha, beta, gamma = 10.0, 0.5, 1e-6
                J_cost = alpha * abs(pH_set - 7.0) + beta * max(T_set - 298.15, 0) + gamma / Q_set

                # Volume treated before breakthrough
                tb = _find_time(t_min, C_out, 0.05)
                V_treated = Q_set * tb * 60 if not np.isnan(tb) else 0.0

                # Effluent constraint at service time
                idx = np.searchsorted(t_min, self.service_time_min)
                if idx < len(C_out):
                    C_service = C_out[idx]
                else:
                    C_service = C_out[-1]

                F[i, 0] = -eta              # minimize -eta (maximize removal)
                F[i, 1] = J_cost            # minimize cost
                F[i, 2] = -V_treated        # minimize -V (maximize throughput)
                G[i, 0] = C_service - 0.05  # constraint: C/C0 <= 0.05

            except Exception:
                F[i] = [0.0, 1e6, 0.0]
                G[i] = 1.0  # infeasible

            self.eval_count += 1

        out["F"] = F
        out["G"] = G


def run_optimization(kLDF_opt, qmax_opt_kg_kg, pop_size=60, n_gen=60, verbose=True):
    """Run NSGA-II optimization."""
    if verbose:
        print("=" * 60)
        print("NSGA-II MULTI-OBJECTIVE OPTIMIZATION")
        print("=" * 60)
        print(f"  Pop size: {pop_size}, Generations: {n_gen}")
        print(f"  Total evaluations: ~{pop_size * n_gen}")

    problem = FixedBedProblem(kLDF_opt, qmax_opt_kg_kg)

    algorithm = NSGA2(pop_size=pop_size)
    termination = get_termination("n_gen", n_gen)

    res = pymoo_minimize(
        problem, algorithm, termination,
        seed=42, verbose=verbose,
    )

    if verbose:
        print(f"\nOptimization complete. Evaluations: {problem.eval_count}")
        if res.F is not None:
            print(f"Pareto solutions: {len(res.F)}")

    return res, problem


def process_pareto(res):
    """Extract Pareto front data into a DataFrame."""
    if res.F is None or len(res.F) == 0:
        return pd.DataFrame()

    X = res.X
    F = res.F

    df = pd.DataFrame({
        'pH': X[:, 0],
        'T_K': X[:, 1],
        'T_C': X[:, 1] - 273.15,
        'Q_m3s': X[:, 2],
        'Q_mLmin': X[:, 2] * 6e7,
        'removal_eta': -F[:, 0],
        'cost_proxy': F[:, 1],
        'V_treated_m3': -F[:, 2],
    })
    df = df.sort_values('removal_eta', ascending=False).reset_index(drop=True)
    return df


def save_optimization(res, output_dir):
    """Save Pareto front to CSV."""
    os.makedirs(output_dir, exist_ok=True)
    df = process_pareto(res)
    fpath = os.path.join(output_dir, 'pareto_front.csv')
    df.to_csv(fpath, index=False)
    print(f"Saved: {fpath}")
    return df
