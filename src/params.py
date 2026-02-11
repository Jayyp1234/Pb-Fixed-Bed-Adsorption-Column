"""
Parameter Dictionary for Fixed-Bed Column Model
=================================================
Source: Chowdhury et al. (2012), BioResources 7(3), 2895-2915
System: Pb²⁺ on MFSAC (Mangostana garcinia fruit shell GAC)
All values in SI units.
"""

import numpy as np

# =============================================================================
# BASELINE PARAMETERS (Calibration condition: C0=100, L=4.5cm, Q=1mL/min)
# =============================================================================
params = {
    # --- Column geometry ---
    'D': 0.045,              # column inner diameter [m]
    'L': 0.045,              # bed height [m]
    'eps_b': 0.844,          # bed void fraction [-] (from m/V_bed vs rho_p)
    'dp': 0.00245,           # particle diameter [m] (geometric mean of 2-3 mm sieve)
    'rho_p': 435.0,          # particle density [kg/m³] (water displacement, Table 1)
    'rho_b': 67.9,           # column bulk density [kg/m³] (m/V_bed = 4.86g/71.57cm³)

    # --- Operating conditions ---
    'Q': 1.667e-8,           # volumetric flow rate [m³/s] (1 mL/min)
    'C0': 0.1,               # influent concentration [kg/m³] (100 mg/L = 0.1 kg/m³)
    'pH': 5.5,               # operating pH [-]
    'T': 303.15,             # temperature [K] (30°C)

    # --- Langmuir isotherm at reference conditions (pH=5.5, T=303.15 K) ---
    'qmax_ref': 0.025,       # max monolayer capacity [kg/kg] (25.0 mg/g)
    'b_ref': 107.5,          # affinity constant [m³/kg] (0.1075 L/mg)
    'pH_ref': 5.5,           # reference pH [-]
    'T_ref': 303.15,         # reference temperature [K]

    # --- pH dependence (exponential form) ---
    # q_max(pH) = qmax_ref * exp(kappa_qmax * (pH - pH_ref))
    # b(pH) = b_ref * exp(kappa_b * (pH - pH_ref))
    'kappa_qmax': 0.35,      # pH sensitivity for q_max [1/pH unit] (literature est.)
    'kappa_b': 0.25,         # pH sensitivity for b [1/pH unit] (literature est.)

    # --- Temperature dependence ---
    # Van't Hoff: ln(b(T)) = ln(b_ref) - dH_ads/R * (1/T - 1/T_ref)
    # Arrhenius: k_LDF(T) = kLDF_ref * exp(-Ea_kLDF/R * (1/T - 1/T_ref))
    'dH_ads': 6710.0,        # enthalpy of adsorption [J/mol] (+ve = endothermic)
    'Ea_kLDF': 20000.0,      # activation energy for k_LDF [J/mol] (Suzuki 1990 est.)

    # --- Kinetics ---
    'kLDF_ref': 1.0e-3,      # LDF mass transfer coeff at T_ref [1/s] (TO BE CALIBRATED)

    # --- Axial dispersion ---
    'DL': 3.8e-8,            # axial dispersion coefficient [m²/s] (Wakao-Funazkri, eps=0.844)

    # --- Fluid properties (water at 30°C) ---
    'rho_f': 996.0,          # fluid density [kg/m³]
    'mu': 7.98e-4,           # dynamic viscosity [Pa·s]
    'Dm': 9.5e-10,           # molecular diffusivity of Pb²⁺ [m²/s]

    # --- Numerical settings ---
    'Nz': 80,                # number of spatial nodes
    'rtol': 1e-8,            # relative tolerance for ODE solver
    'atol': 1e-10,           # absolute tolerance for ODE solver
}

# Gas constant
R = 8.314  # [J/(mol·K)]

# =============================================================================
# DERIVED PARAMETERS (auto-computed)
# =============================================================================
def compute_derived(p):
    """Compute all derived transport parameters from base params."""
    A = np.pi * p['D']**2 / 4          # cross-sectional area [m²]
    V_bed = A * p['L']                   # bed volume [m³]
    u_s = p['Q'] / A                     # superficial velocity [m/s]
    u = u_s / p['eps_b']                 # interstitial velocity [m/s]
    EBCT = V_bed / p['Q']               # empty bed contact time [s]
    dz = p['L'] / (p['Nz'] - 1)        # spatial step size [m]

    # Dimensionless numbers
    Re = p['rho_f'] * u_s * p['dp'] / p['mu']
    Sc = p['mu'] / (p['rho_f'] * p['Dm'])
    Pe = u * p['L'] / p['DL']

    return {
        'A': A, 'V_bed': V_bed, 'u_s': u_s, 'u': u,
        'EBCT': EBCT, 'dz': dz, 'Re': Re, 'Sc': Sc, 'Pe': Pe,
    }


# =============================================================================
# LANGMUIR ISOTHERM WITH pH AND T DEPENDENCE
# =============================================================================
def langmuir_qstar(C, p):
    """
    Compute equilibrium solid-phase loading q*(C) using Langmuir isotherm
    with pH and T corrections.

    Parameters
    ----------
    C : float or ndarray
        Liquid-phase concentration [kg/m³]
    p : dict
        Parameter dictionary

    Returns
    -------
    qstar : float or ndarray
        Equilibrium loading [kg/kg]
    """
    # pH correction
    dpH = p['pH'] - p['pH_ref']
    qmax = p['qmax_ref'] * np.exp(p['kappa_qmax'] * dpH)
    b = p['b_ref'] * np.exp(p['kappa_b'] * dpH)

    # Temperature correction (van't Hoff for b; linear interp for qmax)
    dT_inv = 1.0 / p['T'] - 1.0 / p['T_ref']
    b = b * np.exp(-p['dH_ads'] / R * dT_inv)

    # q_max temperature correction from 3-point data
    # Slope from linear fit of q_max vs T: (27.78-25.00)/(343.15-303.15) = 0.0695 mg/g/K
    qmax = qmax + 6.95e-5 * (p['T'] - p['T_ref'])  # [kg/kg] per K

    # Langmuir isotherm
    C_safe = np.maximum(C, 0.0)
    qstar = qmax * b * C_safe / (1.0 + b * C_safe)
    return qstar


def kLDF_at_T(p):
    """Compute k_LDF at operating temperature using Arrhenius."""
    dT_inv = 1.0 / p['T'] - 1.0 / p['T_ref']
    return p['kLDF_ref'] * np.exp(-p['Ea_kLDF'] / R * dT_inv)


# =============================================================================
# LANGMUIR DATA AT 3 TEMPERATURES (for van't Hoff verification)
# =============================================================================
langmuir_data = {
    303.15: {'qmax_mg_g': 25.00, 'b_L_mg': 0.1075, 'R2': 0.995},
    323.15: {'qmax_mg_g': 27.03, 'b_L_mg': 0.1331, 'R2': 0.937},
    343.15: {'qmax_mg_g': 27.78, 'b_L_mg': 0.1463, 'R2': 0.883},
}

# =============================================================================
# BREAKTHROUGH CURVE CONDITIONS (for running all 5 curves)
# =============================================================================
curve_conditions = {
    'A': {'C0': 0.1,   'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=100, L=4.5, Q=1 (CAL)'},
    'B': {'C0': 0.07,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=70, L=4.5, Q=1'},
    'C': {'C0': 0.05,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=50, L=4.5, Q=1'},
    'D': {'C0': 0.1,   'L': 0.030, 'Q': 1.667e-8, 'label': 'C₀=100, L=3.0, Q=1'},
    'E': {'C0': 0.1,   'L': 0.045, 'Q': 5.0e-8,   'label': 'C₀=100, L=4.5, Q=3'},
}

# =============================================================================
# THERMODYNAMIC DATA (reported by paper, for thesis table)
# =============================================================================
thermodynamics = {
    'dH': 6708.5,      # J/mol (+ve endothermic)
    'dS': 3.7165,       # J/(K·mol)
    'dG_303': -5618.0,  # J/mol (spontaneous)
    'dG_323': -5416.0,
    'dG_343': -5481.0,
}
