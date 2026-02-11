"""
Fixed-Bed Adsorption Column Model (MOL + LSODA)
Solves coupled PDE system for Pb2+ adsorption onto MFSAC.
"""

import numpy as np
from scipy.integrate import solve_ivp
from .params import langmuir_qstar, kLDF_at_T, compute_derived, curve_conditions


def build_rhs_vectorized(p, C_feed_func=None, pH_func=None, T_func=None):
    """Build vectorized RHS with optional time-varying inputs for dynamic scenarios."""
    derived = compute_derived(p)
    Nz = p['Nz']
    dz = derived['dz']
    u = derived['u']
    u_s = derived['u_s']
    eps_b = p['eps_b']
    DL = derived['DL']
    rho_p = p['rho_p']

    DL_eff = DL / eps_b
    u_DL = u_s / DL   # for Danckwerts BC: u_s/D_L
    inv_dz2 = 1.0 / dz**2
    inv_2dz = 1.0 / (2.0 * dz)
    sink = (1.0 - eps_b) * rho_p / eps_b

    C_feed_const = p['C0']
    k_LDF_const = kLDF_at_T(p)
    z = np.linspace(0, p['L'], Nz)

    def rhs(t, y):
        C = np.maximum(y[:Nz], 0.0)
        q = y[Nz:]

        # Time-varying inputs
        if C_feed_func is not None:
            C_feed = C_feed_func(t)
        else:
            C_feed = C_feed_const

        if pH_func is not None or T_func is not None:
            p_local = p.copy()
            if pH_func is not None:
                p_local['pH'] = pH_func(t)
            if T_func is not None:
                p_local['T'] = T_func(t)
            qstar = langmuir_qstar(C, p_local)
            k_LDF = kLDF_at_T(p_local)
        else:
            qstar = langmuir_qstar(C, p)
            k_LDF = k_LDF_const

        dqdt = k_LDF * (qstar - q)

        # Ghost nodes
        C_ext = np.empty(Nz + 2)
        C_ext[1:-1] = C
        C_ext[0] = C[1] - 2.0 * dz * u_DL * (C[0] - C_feed)
        C_ext[-1] = C[-1]

        d2Cdz2 = (C_ext[2:] - 2.0 * C_ext[1:-1] + C_ext[:-2]) * inv_dz2

        dCdz = np.empty(Nz)
        dCdz[0] = u_DL * (C[0] - C_feed)
        dCdz[1:-1] = (C_ext[3:-1] - C_ext[1:-3]) * inv_2dz
        dCdz[-1] = 0.0

        # Note: The PDE is eps_b*dC/dt = D_L*d2C/dz2 - u_s*dC/dz - (1-eps_b)*rho_p*dq/dt
        # So dC/dt = (D_L/eps_b)*d2C/dz2 - (u_s/eps_b)*dC/dz - sink*dq/dt
        # u_s/eps_b = u (interstitial velocity)
        # But dCdz[0] uses u_s/D_L for Danckwerts, and for the advection term we need u*dCdz
        # dCdz[0] = (u_s/D_L)*(C[0]-C_feed) which is the spatial gradient at inlet
        dCdt = DL_eff * d2Cdz2 - u * dCdz - sink * dqdt

        return np.concatenate([dCdt, dqdt])

    return rhs, Nz, z


def run_simulation(p, t_end=None, t_eval=None, method='LSODA', verbose=False,
                   C_feed_func=None, pH_func=None, T_func=None):
    """Run a complete breakthrough simulation.

    Returns dict with time_s, time_min, C_outlet, C_field, q_field, z, params, sol.
    """
    derived = compute_derived(p)

    if verbose:
        print(f"  Column: D={p['D']*100:.1f} cm, L={p['L']*100:.1f} cm")
        print(f"  Feed: C0={p['C0']*1000:.0f} mg/L, Q={p['Q']*6e7:.1f} mL/min")
        print(f"  pH={p['pH']}, T={p['T']-273.15:.0f} C")
        print(f"  Pe={derived['Pe']:.1f}, Re={derived['Re']:.4f}")
        print(f"  k_LDF={kLDF_at_T(p):.6f} 1/s, D_L={derived['DL']:.2e} m2/s")
        print(f"  Grid: {p['Nz']} nodes, dz={derived['dz']*1000:.3f} mm")

    if t_end is None:
        t_end = derived['EBCT'] * 10

    rhs, Nz, z = build_rhs_vectorized(p, C_feed_func, pH_func, T_func)

    y0 = np.zeros(2 * Nz)

    if t_eval is None:
        t_eval = np.linspace(0, t_end, 500)

    if verbose:
        print(f"  Solving ({method})... t_end={t_end/60:.1f} min")

    sol = solve_ivp(
        rhs, [0, t_end], y0,
        method=method,
        t_eval=t_eval,
        rtol=p['rtol'],
        atol=p['atol'],
        dense_output=True,
    )

    if not sol.success:
        raise RuntimeError(f"Solver failed: {sol.message}")

    if verbose:
        print(f"  Done. {sol.nfev} evals, {len(sol.t)} time points.")

    C_field = sol.y[:Nz, :]
    q_field = sol.y[Nz:, :]
    C_outlet = np.maximum(C_field[-1, :], 0.0) / p['C0']

    return {
        'time_s': sol.t,
        'time_min': sol.t / 60.0,
        'C_outlet': C_outlet,
        'C_field': C_field,
        'q_field': q_field,
        'z': z,
        'params': p.copy(),
        'sol': sol,
    }


def make_params_for_curve(base_params, curve_label):
    """Create modified params for a specific curve condition."""
    cond = curve_conditions[curve_label]
    p = base_params.copy()
    p['C0'] = cond['C0']
    p['L'] = cond['L']
    p['Q'] = cond['Q']
    # Recompute DL for the new conditions
    derived = compute_derived(p)
    p['DL'] = derived['DL']
    return p
