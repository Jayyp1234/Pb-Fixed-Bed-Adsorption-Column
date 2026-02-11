"""
Fixed-Bed Adsorption Column Model
===================================
Method of Lines (MOL) discretization of the advection-dispersion-reaction PDE
with Langmuir equilibrium and Linear Driving Force (LDF) kinetics.

PDE System:
-----------
Liquid phase:
    ε_b ∂C/∂t = D_L ∂²C/∂z² - u ∂C/∂z - (1-ε_b) ρ_p k_LDF (q* - q)

Solid phase:
    ∂q/∂t = k_LDF (q*(C) - q)

Boundary Conditions (Danckwerts):
    Inlet  (z=0):  u·C_feed = u·C(0,t) - D_L · ∂C/∂z|_{z=0}
    Outlet (z=L):  ∂C/∂z|_{z=L} = 0

Spatial discretization: Central differences (2nd order)
Temporal integration: scipy.integrate.solve_ivp (LSODA or BDF)

Author: Generated for Johnpaul Okeke's thesis
Source: Chowdhury et al. (2012), BioResources 7(3), 2895-2915
"""

import numpy as np
from scipy.integrate import solve_ivp
from params import langmuir_qstar, kLDF_at_T, compute_derived


def build_rhs(p):
    """
    Build the right-hand-side function for the ODE system.

    Parameters
    ----------
    p : dict
        Parameter dictionary (must contain all base + operating params)

    Returns
    -------
    rhs : callable
        Function rhs(t, y) -> dydt for use with solve_ivp
    Nz : int
        Number of spatial nodes
    z : ndarray
        Spatial grid [m]
    """
    derived = compute_derived(p)
    Nz = p['Nz']
    dz = derived['dz']
    u = derived['u']
    eps_b = p['eps_b']
    DL = p['DL']
    rho_p = p['rho_p']
    C_feed = p['C0']

    # Precompute constants
    DL_dz2 = DL / dz**2
    u_2dz = u / (2.0 * dz)
    u_DL = u / DL
    sink_coeff = (1.0 - eps_b) * rho_p / eps_b  # coupling coefficient

    # Get k_LDF at operating temperature
    k_LDF = kLDF_at_T(p)

    # Spatial grid
    z = np.linspace(0, p['L'], Nz)

    def rhs(t, y):
        """
        ODE right-hand side. State vector y = [C_0..C_{N-1}, q_0..q_{N-1}].
        """
        C = y[:Nz]
        q = y[Nz:]

        # Equilibrium loading
        qstar = langmuir_qstar(C, p)

        # Mass transfer rate
        dqdt = k_LDF * (qstar - q)

        # Spatial derivatives with Danckwerts BCs
        dCdt = np.zeros(Nz)

        # --- Ghost node for inlet (z=0) Danckwerts BC ---
        # From: u*C_feed = u*C[0] - D_L * dC/dz|_0
        # dC/dz|_0 = (u/D_L)*(C[0] - C_feed)
        # Ghost: C_{-1} = C[1] - 2*dz*(u/D_L)*(C[0] - C_feed)
        C_ghost_inlet = C[1] - 2.0 * dz * u_DL * (C[0] - C_feed)

        # --- Ghost node for outlet (z=L) Neumann BC ---
        # dC/dz|_{N-1} = 0  =>  C_N = C_{N-1}
        C_ghost_outlet = C[Nz - 1]

        # --- Node 0 (inlet) ---
        d2Cdz2_0 = DL_dz2 * (C[1] - 2.0 * C[0] + C_ghost_inlet)
        dCdz_0 = u_DL * (C[0] - C_feed)  # from Danckwerts directly
        dCdt[0] = (d2Cdz2_0 - u * dCdz_0 - sink_coeff * dqdt[0]) / 1.0
        # Note: the ε_b factor is already absorbed: dCdt = (1/ε_b)*[...]
        # Actually let me redo this more carefully.

        # The PDE is: ε_b * dC/dt = D_L * d²C/dz² - u_s * dC/dz - (1-ε_b)*ρ_p * dq/dt
        # where u_s = superficial velocity, but we use interstitial u = u_s/ε_b
        # So: ε_b * dC/dt = D_L * d²C/dz² - ε_b*u * dC/dz - (1-ε_b)*ρ_p * dq/dt
        # => dC/dt = (D_L/ε_b) * d²C/dz² - u * dC/dz - [(1-ε_b)*ρ_p/ε_b] * dq/dt

        # Let me recompute properly:
        DL_eff = DL / eps_b

        # Node 0 (inlet)
        d2C_0 = (C[1] - 2.0 * C[0] + C_ghost_inlet) / dz**2
        dC_0 = (C[0] - C_feed) * u_DL  # = (u/DL)*(C[0]-C_feed) = dC/dz at z=0
        dCdt[0] = DL_eff * d2C_0 - u * dC_0 - sink_coeff * dqdt[0]

        # Interior nodes 1..N-2
        for i in range(1, Nz - 1):
            d2C_i = (C[i + 1] - 2.0 * C[i] + C[i - 1]) / dz**2
            dC_i = (C[i + 1] - C[i - 1]) / (2.0 * dz)
            dCdt[i] = DL_eff * d2C_i - u * dC_i - sink_coeff * dqdt[i]

        # Node N-1 (outlet, Neumann dC/dz = 0)
        d2C_N = (C_ghost_outlet - 2.0 * C[Nz - 1] + C[Nz - 2]) / dz**2
        # dC/dz = 0 at outlet
        dCdt[Nz - 1] = DL_eff * d2C_N - sink_coeff * dqdt[Nz - 1]

        dydt = np.concatenate([dCdt, dqdt])
        return dydt

    return rhs, Nz, z


def build_rhs_vectorized(p):
    """
    Vectorized (faster) version of the RHS function.
    Uses numpy array operations instead of Python loops.

    Parameters
    ----------
    p : dict
        Parameter dictionary

    Returns
    -------
    rhs : callable
        Function rhs(t, y) -> dydt
    Nz : int
        Number of spatial nodes
    z : ndarray
        Spatial grid [m]
    """
    derived = compute_derived(p)
    Nz = p['Nz']
    dz = derived['dz']
    u = derived['u']
    eps_b = p['eps_b']
    DL = p['DL']
    rho_p = p['rho_p']
    C_feed = p['C0']

    # Precompute
    DL_eff = DL / eps_b
    u_DL = u / DL
    inv_dz2 = 1.0 / dz**2
    inv_2dz = 1.0 / (2.0 * dz)
    sink = (1.0 - eps_b) * rho_p / eps_b
    k_LDF = kLDF_at_T(p)
    z = np.linspace(0, p['L'], Nz)

    def rhs(t, y):
        C = y[:Nz]
        q = y[Nz:]

        # Equilibrium & kinetics
        qstar = langmuir_qstar(C, p)
        dqdt = k_LDF * (qstar - q)

        # Build extended array with ghost nodes
        C_ext = np.empty(Nz + 2)
        C_ext[1:-1] = C
        # Inlet ghost (Danckwerts)
        C_ext[0] = C[1] - 2.0 * dz * u_DL * (C[0] - C_feed)
        # Outlet ghost (Neumann)
        C_ext[-1] = C[-1]

        # Second derivative: d²C/dz² (all nodes)
        d2Cdz2 = (C_ext[2:] - 2.0 * C_ext[1:-1] + C_ext[:-2]) * inv_dz2

        # First derivative: dC/dz (all nodes)
        dCdz = np.empty(Nz)
        # Inlet: use Danckwerts expression directly
        dCdz[0] = u_DL * (C[0] - C_feed)
        # Interior: central differences
        dCdz[1:-1] = (C_ext[3:-1] - C_ext[1:-3]) * inv_2dz
        # Outlet: Neumann => dC/dz = 0
        dCdz[-1] = 0.0

        # Liquid phase ODE
        dCdt = DL_eff * d2Cdz2 - u * dCdz - sink * dqdt

        return np.concatenate([dCdt, dqdt])

    return rhs, Nz, z


def run_simulation(p, t_end=None, t_eval=None, method='LSODA', verbose=True):
    """
    Run a complete breakthrough simulation.

    Parameters
    ----------
    p : dict
        Parameter dictionary
    t_end : float, optional
        End time [s]. If None, estimated from EBCT × 10
    t_eval : ndarray, optional
        Specific time points to evaluate [s]
    method : str
        ODE solver method ('LSODA', 'BDF', 'Radau')
    verbose : bool
        Print simulation info

    Returns
    -------
    result : dict
        'time_s': time array [s]
        'time_min': time array [min]
        'C_outlet': outlet concentration / C0 [-]
        'C_field': full concentration field (Nz × Nt) [kg/m³]
        'q_field': full loading field (Nz × Nt) [kg/kg]
        'z': spatial grid [m]
        'params': parameter dict used
        'sol': raw solve_ivp solution object
    """
    derived = compute_derived(p)

    if verbose:
        print(f"  Column: D={p['D']*100:.1f} cm, L={p['L']*100:.1f} cm")
        print(f"  Feed: C₀={p['C0']*1000:.0f} mg/L, Q={p['Q']*6e7:.1f} mL/min")
        print(f"  pH={p['pH']}, T={p['T']-273.15:.0f}°C")
        print(f"  Pe={derived['Pe']:.1f}, Re={derived['Re']:.4f}")
        print(f"  k_LDF={kLDF_at_T(p):.6f} s⁻¹, D_L={p['DL']:.2e} m²/s")
        print(f"  Grid: {p['Nz']} nodes, dz={derived['dz']*1000:.3f} mm")

    # Estimate end time if not given
    if t_end is None:
        t_end = derived['EBCT'] * 10  # 10× empty bed contact time

    # Build RHS (vectorized for speed)
    rhs, Nz, z = build_rhs_vectorized(p)

    # Initial conditions: clean bed
    C0_init = np.zeros(Nz)
    q0_init = np.zeros(Nz)
    y0 = np.concatenate([C0_init, q0_init])

    # Default evaluation times
    if t_eval is None:
        t_eval = np.linspace(0, t_end, 500)

    # Solve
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
        print(f"  Done. {sol.nfev} function evaluations, {len(sol.t)} time points.")

    # Extract results
    C_field = sol.y[:Nz, :]     # (Nz, Nt)
    q_field = sol.y[Nz:, :]     # (Nz, Nt)
    C_outlet = C_field[-1, :] / p['C0']  # normalized outlet concentration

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
    """
    Create a modified parameter dict for a specific breakthrough curve condition.

    Parameters
    ----------
    base_params : dict
        Base parameter dictionary
    curve_label : str
        One of 'A', 'B', 'C', 'D', 'E'

    Returns
    -------
    p : dict
        Modified parameter dictionary
    """
    from params import curve_conditions
    cond = curve_conditions[curve_label]
    p = base_params.copy()
    p['C0'] = cond['C0']
    p['L'] = cond['L']
    p['Q'] = cond['Q']
    return p


# =============================================================================
# CONVENIENCE: Quick test
# =============================================================================
if __name__ == '__main__':
    from params import params
    import time

    print("=" * 60)
    print("FIXED-BED COLUMN MODEL - TEST RUN")
    print("Curve A: C₀=100 mg/L, L=4.5 cm, Q=1 mL/min")
    print("=" * 60)

    t0 = time.time()
    result = run_simulation(params, t_end=700 * 60, method='LSODA')
    elapsed = time.time() - t0

    print(f"\nWall time: {elapsed:.2f} s")
    print(f"Breakthrough time (C/C₀=0.05): "
          f"{result['time_min'][np.argmax(result['C_outlet'] >= 0.05)]:.1f} min")
    print(f"50% breakthrough: "
          f"{result['time_min'][np.argmax(result['C_outlet'] >= 0.50)]:.1f} min")
    print(f"95% exhaustion: "
          f"{result['time_min'][np.argmax(result['C_outlet'] >= 0.95)]:.1f} min")

    # Quick plot if matplotlib available
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.plot(result['time_min'], result['C_outlet'], 'b-', lw=2, label='Model')
        ax.set_xlabel('Time (min)')
        ax.set_ylabel('C/C₀')
        ax.set_title('Test Run: Breakthrough Curve (k_LDF = initial guess)')
        ax.set_xlim(0, 700)
        ax.set_ylim(-0.02, 1.05)
        ax.legend()
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig('/home/claude/fixedbed/test_run.png', dpi=150)
        print("Plot saved: test_run.png")
    except Exception as e:
        print(f"Plotting skipped: {e}")
