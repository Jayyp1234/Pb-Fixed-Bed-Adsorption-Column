"""
Parameter Dictionary for Fixed-Bed Column Model
=================================================
Source: Chowdhury et al. (2012), BioResources 7(3), 2895-2915
System: Pb2+ on MFSAC (Mangostana garcinia fruit shell GAC)
All values in SI units.

CRITICAL: Uses corrected density/porosity values (column-derived).
"""

import numpy as np

R_GAS = 8.314  # [J/(mol*K)]

# =============================================================================
# BASELINE PARAMETERS (Calibration condition: C0=100, L=4.5cm, Q=1mL/min)
# =============================================================================
params = {
    # Column geometry
    'D': 0.045,              # column inner diameter [m]
    'L': 0.045,              # bed height [m] (baseline)
    'eps_b': 0.38,           # bed void fraction [-] CORRECTED
    'dp': 0.00245,           # particle diameter [m]
    'rho_p': 1100.0,         # particle density [kg/m3] CORRECTED
    'rho_b': 679.0,          # bulk density [kg/m3] CORRECTED

    # Operating conditions
    'Q': 1.667e-8,           # volumetric flow rate [m3/s] (1 mL/min)
    'C0': 0.1,               # influent concentration [kg/m3] (100 mg/L)
    'pH': 5.5,
    'T': 303.15,             # [K] (30 C)

    # Langmuir isotherm at reference conditions
    'qmax_ref': 0.025,       # [kg/kg] (25 mg/g)
    'b_ref': 107.5,          # [m3/kg] (0.1075 L/mg * 1000)
    'pH_ref': 5.5,
    'T_ref': 303.15,

    # pH dependence (exponential form)
    'kappa_qmax': 0.35,      # [1/pH unit]
    'kappa_b': 0.25,         # [1/pH unit]

    # Temperature dependence
    'dH_ads': 6710.0,        # [J/mol] endothermic
    'Ea_kLDF': 20000.0,      # [J/mol] Suzuki 1990

    # Kinetics (TO BE CALIBRATED)
    'kLDF_ref': 1.0e-3,      # [1/s] initial guess

    # Axial dispersion (will be recomputed by compute_derived)
    'DL': 7.09e-8,           # [m2/s] CORRECTED

    # Fluid properties (water at 30 C)
    'rho_f': 996.0,          # [kg/m3]
    'mu': 7.98e-4,           # [Pa*s]
    'Dm': 9.5e-10,           # [m2/s] molecular diffusivity of Pb2+

    # Numerical settings
    'Nz': 80,
    'rtol': 1e-8,
    'atol': 1e-10,
}


def compute_derived(p):
    """Compute all derived transport parameters from base params.
    Also recomputes D_L via Wakao-Funazkri correlation."""
    A = np.pi * p['D']**2 / 4.0
    V_bed = A * p['L']
    u_s = p['Q'] / A
    u = u_s / p['eps_b']
    EBCT = V_bed / p['Q']
    dz = p['L'] / (p['Nz'] - 1)

    Re = p['rho_f'] * u_s * p['dp'] / p['mu']
    Sc = p['mu'] / (p['rho_f'] * p['Dm'])

    # Wakao-Funazkri axial dispersion
    DL = (p['Dm'] / p['eps_b']) * (20.0 + 0.5 * Re * Sc)
    Pe = u * p['L'] / DL

    return {
        'A': A, 'V_bed': V_bed, 'u_s': u_s, 'u': u,
        'EBCT': EBCT, 'dz': dz, 'Re': Re, 'Sc': Sc, 'Pe': Pe, 'DL': DL,
    }


def langmuir_qstar(C, p):
    """q*(C) with pH correction (exponential) and T correction (van't Hoff + linear qmax)."""
    dpH = p['pH'] - p['pH_ref']
    qmax = p['qmax_ref'] * np.exp(p['kappa_qmax'] * dpH)
    b = p['b_ref'] * np.exp(p['kappa_b'] * dpH)

    # Temperature correction for b (van't Hoff)
    dT_inv = 1.0 / p['T'] - 1.0 / p['T_ref']
    b = b * np.exp(-p['dH_ads'] / R_GAS * dT_inv)

    # Temperature correction for qmax (linear from 3-point data)
    # slope: (27.78-25.00)/(343.15-303.15) = 0.0695 mg/g/K = 6.95e-5 kg/kg/K
    qmax = qmax + 6.95e-5 * (p['T'] - p['T_ref'])

    C_safe = np.maximum(C, 0.0)
    return qmax * b * C_safe / (1.0 + b * C_safe)


def kLDF_at_T(p):
    """Compute k_LDF at operating temperature using Arrhenius."""
    dT_inv = 1.0 / p['T'] - 1.0 / p['T_ref']
    return p['kLDF_ref'] * np.exp(-p['Ea_kLDF'] / R_GAS * dT_inv)


# =============================================================================
# LANGMUIR DATA AT 3 TEMPERATURES
# =============================================================================
langmuir_data = {
    303.15: {'qmax_mg_g': 25.00, 'b_L_mg': 0.1075, 'R2': 0.995},
    323.15: {'qmax_mg_g': 27.03, 'b_L_mg': 0.1331, 'R2': 0.937},
    343.15: {'qmax_mg_g': 27.78, 'b_L_mg': 0.1463, 'R2': 0.883},
}

# =============================================================================
# BREAKTHROUGH CURVE CONDITIONS
# =============================================================================
curve_conditions = {
    'A': {'C0': 0.1,   'L': 0.045, 'Q': 1.667e-8, 'label': 'C0=100, L=4.5, Q=1 (CAL)'},
    'B': {'C0': 0.07,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C0=70, L=4.5, Q=1'},
    'C': {'C0': 0.05,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C0=50, L=4.5, Q=1'},
    'D': {'C0': 0.1,   'L': 0.030, 'Q': 1.667e-8, 'label': 'C0=100, L=3.0, Q=1'},
    'E': {'C0': 0.1,   'L': 0.045, 'Q': 5.0e-8,   'label': 'C0=100, L=4.5, Q=3'},
}

# =============================================================================
# THERMODYNAMIC DATA
# =============================================================================
thermodynamics = {
    'dH': 6708.5,
    'dS': 3.7165,
    'dG_303': -5618.0,
    'dG_323': -5416.0,
    'dG_343': -5481.0,
}
