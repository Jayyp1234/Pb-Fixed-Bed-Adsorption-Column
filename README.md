
# AUTONOMOUS IMPLEMENTATION GUIDE

## Pb²⁺ Fixed-Bed Adsorption Column: Complete Computational Pipeline

**Author:** Johnpaul Okeke (University of Lagos, Petroleum & Gas Engineering)
**Date:** February 2026
**Objective:** Build, test, and complete a full simulation + optimization workflow for a 1D fixed-bed adsorption column model, end-to-end, without further human intervention.

---

## TABLE OF CONTENTS

1. [Project Overview](#1-project-overview)
2. [Directory Structure](#2-directory-structure)
3. [Data Inventory (Already Available)](#3-data-inventory)
4. [Locked Modeling Decisions](#4-locked-modeling-decisions)
5. [CRITICAL: Parameter Corrections](#5-critical-parameter-corrections)
6. [Module 1: params.py — Parameter Dictionary](#6-module-1-paramspy)
7. [Module 2: model.py — PDE Solver (MOL + LSODA)](#7-module-2-modelpy)
8. [Module 3: calibrate.py — k_LDF Calibration](#8-module-3-calibratepy)
9. [Module 4: validate.py — Blind Prediction of Curves B–E](#9-module-4-validatepy)
10. [Module 5: sensitivity.py — 53-Experiment Campaign](#10-module-5-sensitivitypy)
11. [Module 6: optimize.py — NSGA-II Pareto Optimization](#11-module-6-optimizepy)
12. [Module 7: plots.py — Publication-Quality Figures](#12-module-7-plotspy)
13. [Module 8: main.py — Master Runner](#13-module-8-mainpy)
14. [Testing &amp; Validation Criteria](#14-testing--validation-criteria)
15. [Execution Order (Step-by-Step)](#15-execution-order)
16. [Troubleshooting Guide](#16-troubleshooting-guide)
17. [Final Deliverables Checklist](#17-final-deliverables-checklist)

---

## 1. PROJECT OVERVIEW

### What This Project Does

Simulates the fixed-bed column adsorption of Pb²⁺ (lead) onto MFSAC (Mangostana garcinia fruit shell granular activated carbon) by solving a coupled PDE system using the Method of Lines. The model is calibrated against experimental breakthrough curves from Chowdhury et al. (2012), validated on independent conditions, then used for sensitivity analysis and multi-objective optimization.

### Source Paper

**Chowdhury, Z.Z., Zain, S.M., Khan, R.A., Rafique, R.F., and Khalid, K. (2012).** "Batch and Fixed Bed Adsorption Studies of Lead(II) Cations from Aqueous Solutions onto Granular Activated Carbon Derived from Mangostana garcinia Shell." *BioResources*, 7(3), 2895–2915.

### System Summary

| Item                    | Value                                       |
| ----------------------- | ------------------------------------------- |
| Metal                   | Pb²⁺ (lead)                               |
| Adsorbent               | MFSAC (Mangostana garcinia fruit shell GAC) |
| Column diameter         | 4.5 cm                                      |
| Bed heights             | 3.0 cm, 4.5 cm                              |
| Flow rates              | 1 mL/min, 3 mL/min                          |
| Influent concentrations | 50, 70, 100 mg/L                            |
| pH                      | 5.5 (all experiments)                       |
| Temperature             | 30°C (303.15 K)                            |
| Particle size           | 2–3 mm sieve → 2.45 mm geometric mean     |
| BET surface area        | 312.03 m²/g                                |

---

## 2. DIRECTORY STRUCTURE

Create this exact structure:

```
fixedbed/
├── data/
│   ├── curve_A.csv          # Calibration curve (C₀=100, L=4.5, Q=1)
│   ├── curve_B.csv          # Validation #1 (C₀=70, L=4.5, Q=1)
│   ├── curve_C.csv          # Validation #2 (C₀=50, L=4.5, Q=1)
│   ├── curve_D.csv          # Validation #3 (C₀=100, L=3.0, Q=1)
│   ├── curve_E.csv          # Validation #4 (C₀=100, L=4.5, Q=3)
│   └── all_curves_combined.csv
├── src/
│   ├── __init__.py
│   ├── params.py            # All parameters + isotherm functions
│   ├── model.py             # PDE solver (MOL + LSODA)
│   ├── calibrate.py         # k_LDF + q_max_eff calibration
│   ├── validate.py          # Blind prediction of Curves B–E
│   ├── sensitivity.py       # 53-experiment sweep runner
│   ├── optimize.py          # NSGA-II multi-objective optimization
│   └── plots.py             # All publication-quality figures
├── results/
│   ├── calibration/         # Calibration outputs
│   ├── validation/          # Validation outputs
│   ├── sensitivity/         # Sweep results + figures
│   ├── optimization/        # Pareto front + operating envelopes
│   └── summary/             # Final summary figures
├── main.py                  # Master runner
├── requirements.txt
└── README.md
```

### Dependencies (requirements.txt)

```
numpy>=1.24
scipy>=1.11
matplotlib>=3.7
pandas>=2.0
pymoo>=0.6       # NSGA-II optimization
```

### Data File Format

Each CSV has 7 header lines (comments starting with #) followed by two columns:

```csv
# Curve A: C0=100 mg/L, L=4.5 cm, Q=1 mL/min (CALIBRATION)
# Source: Chowdhury et al. (2012), BioResources 7(3), 2895-2915
# Reconstruction: Yoon-Nelson model, kYN=0.029 1/min, tau=280.82 min
# R-squared of original fit: 0.976
# C0=100 mg/L, bed_height=4.5 cm, flow_rate=1 mL/min, pH=5.5, T=30C
# Cross-check: max |YN - Thomas| = 0.3008
time_min,C_over_C0
0.0000,0.0003
20.0000,0.0005
...
```

**Loading pattern:** `np.loadtxt(fpath, delimiter=',', skiprows=7)`

---

## 3. DATA INVENTORY

### Breakthrough Curves (Reconstructed from Yoon-Nelson Model)

| Curve | C₀ (mg/L) | L (cm) | Q (mL/min) | Points | YN R² | Role                                             |
| ----- | ---------- | ------ | ---------- | ------ | ------ | ------------------------------------------------ |
| A     | 100        | 4.5    | 1          | 64     | 0.976  | **CALIBRATION** — fit k_LDF and q_max_eff |
| B     | 70         | 4.5    | 1          | 87     | 0.980  | Validation #1 — tests isotherm coupling         |
| C     | 50         | 4.5    | 1          | 98     | 0.986  | Validation #2 — tests isotherm coupling         |
| D     | 100        | 3.0    | 1          | 56     | 0.922  | Validation #3 — tests spatial resolution        |
| E     | 100        | 4.5    | 3          | 59     | 0.815  | Validation #4 — tests velocity/dispersion       |

**Important:** These are reconstructions from published Yoon-Nelson parameters, NOT digitized experimental scatter. Curve E has the lowest R² and should be treated with more caution.

### Langmuir Isotherm Data at Three Temperatures

| T (°C) | T (K)  | q_max (mg/g) | b (L/mg) | R²   |
| ------- | ------ | ------------ | -------- | ----- |
| 30      | 303.15 | 25.00        | 0.1075   | 0.995 |
| 50      | 323.15 | 27.03        | 0.1331   | 0.937 |
| 70      | 343.15 | 27.78        | 0.1463   | 0.883 |

**ΔH_ads = +6.71 kJ/mol (endothermic)** — adsorption increases with temperature.

### Thermodynamic Data (reported by paper)

| Property     | Value              |
| ------------ | ------------------ |
| ΔH          | +6708.5 J/mol      |
| ΔS          | +3.7165 J/(K·mol) |
| ΔG at 303 K | −5618 J/mol       |

---

## 4. LOCKED MODELING DECISIONS

These 9 decisions are FINAL. Do not revisit or change them.

| # | Decision            | Choice                          | Rationale                                                           |
| - | ------------------- | ------------------------------- | ------------------------------------------------------------------- |
| 1 | Isotherm            | **Langmuir**              | q* = q_max·b·C/(1+b·C); R²=0.995; 2 parameters; widely reported |
| 2 | Boundary conditions | **Danckwerts**            | Pe ≈ 14.8 (< 100); Robin inlet BC with ghost node                  |
| 3 | Axial dispersion    | **Wakao–Funazkri**       | D_L = (D_m/ε_b)·(20 + 0.5·Re·Sc)                                |
| 4 | ODE solver          | **LSODA** (via solve_ivp) | Auto stiff/non-stiff switching; benchmark BDF later                 |
| 5 | Optimization        | **NSGA-II** (pymoo)       | Multi-objective Pareto front; weighted-sum as check                 |
| 6 | pH form             | **Exponential**           | q_max(pH) = q_ref·exp(κ·(pH−pH_ref))                            |
| 7 | T equilibrium       | **Van't Hoff**            | ln(b(T)) = ln(b_ref) − ΔH/R·(1/T − 1/T_ref)                     |
| 8 | T kinetics          | **Arrhenius**             | k_LDF(T) = k_ref·exp(−Ea/R·(1/T − 1/T_ref))                     |
| 9 | System              | **Pb²⁺ on MFSAC**       | Chowdhury et al. (2012)                                             |

---

## 5. CRITICAL: PARAMETER CORRECTIONS

⚠️ **The existing params.py has incorrect density/porosity values.** The data sufficiency audit identified a tension between the paper's reported bulk density (435 kg/m³, loose pour) and the column-derived value (679 kg/m³, packed bed). The model MUST use column-derived values.

### Corrected Values (USE THESE, NOT the uploaded params.py values)

| Parameter               | WRONG (in old params.py) | CORRECT                | Source                                   |
| ----------------------- | ------------------------ | ---------------------- | ---------------------------------------- |
| ε_b (bed porosity)     | 0.844                    | **0.38**         | From ρ_b/ρ_p: 1 − 679/1100 ≈ 0.38    |
| ρ_p (particle density) | 435 kg/m³               | **1100 kg/m³**  | Back-calculated from column mass balance |
| ρ_b (bulk density)     | 67.9 kg/m³              | **679 kg/m³**   | m/V_bed = 4.86g / 71.57cm³ (L=4.5cm)    |
| D_L                     | 3.8e-8 m²/s             | **7.0e-8 m²/s** | Recomputed with ε_b=0.38                |

**How the correction affects derived parameters:**

With ε_b = 0.38 (correct):

- u_s = Q/A = 1.667e-8 / 1.590e-3 = 1.048e-5 m/s
- u = u_s/ε_b = 1.048e-5 / 0.38 = **2.758e-5 m/s**
- Re = ρ_f·u_s·d_p/μ = 996·1.048e-5·0.00245 / 7.98e-4 = **0.0321**
- Sc = μ/(ρ_f·D_m) = 7.98e-4 / (996·9.5e-10) = **843.5**
- D_L = (D_m/ε_b)·(20 + 0.5·Re·Sc) = (9.5e-10/0.38)·(20 + 0.5·0.0321·843.5) = **7.09e-8 m²/s**
- Pe = u·L/D_L = 2.758e-5·0.045 / 7.09e-8 = **17.5** (confirms Danckwerts needed)

---

## 6. MODULE 1: params.py

### Requirements

The parameter module must contain:

1. **`params` dict** — All 21+ base parameters in SI units with corrected density/porosity values
2. **`compute_derived(p)` function** — Returns A, V_bed, u_s, u, EBCT, dz, Re, Sc, Pe, D_L
3. **`langmuir_qstar(C, p)` function** — Computes q*(C) with pH and T corrections
4. **`kLDF_at_T(p)` function** — Arrhenius correction for k_LDF
5. **`curve_conditions` dict** — Operating conditions for curves A–E
6. **`langmuir_data` dict** — Isotherm data at 3 temperatures
7. **`thermodynamics` dict** — ΔH, ΔS, ΔG values

### Detailed Parameter Values (SI Units)

```python
params = {
    # Column geometry
    'D': 0.045,              # column inner diameter [m]
    'L': 0.045,              # bed height [m] (baseline)
    'eps_b': 0.38,           # bed void fraction [-] ← CORRECTED
    'dp': 0.00245,           # particle diameter [m]
    'rho_p': 1100.0,         # particle density [kg/m³] ← CORRECTED
    'rho_b': 679.0,          # bulk density [kg/m³] ← CORRECTED

    # Operating conditions
    'Q': 1.667e-8,           # volumetric flow rate [m³/s] (1 mL/min)
    'C0': 0.1,               # influent concentration [kg/m³] (100 mg/L)
    'pH': 5.5,
    'T': 303.15,             # [K] (30°C)

    # Langmuir isotherm at reference conditions
    'qmax_ref': 0.025,       # [kg/kg] (25 mg/g)
    'b_ref': 107.5,          # [m³/kg] (0.1075 L/mg → ×1000)
    'pH_ref': 5.5,
    'T_ref': 303.15,

    # pH dependence (exponential form)
    'kappa_qmax': 0.35,      # [1/pH unit] literature estimate
    'kappa_b': 0.25,         # [1/pH unit] literature estimate

    # Temperature dependence
    'dH_ads': 6710.0,        # [J/mol] endothermic (+ve)
    'Ea_kLDF': 20000.0,      # [J/mol] Suzuki 1990 estimate

    # Kinetics (TO BE CALIBRATED)
    'kLDF_ref': 1.0e-3,      # [1/s] initial guess

    # Axial dispersion (Wakao-Funazkri, will be recomputed)
    'DL': 7.09e-8,           # [m²/s] ← CORRECTED

    # Fluid properties (water at 30°C)
    'rho_f': 996.0,          # [kg/m³]
    'mu': 7.98e-4,           # [Pa·s]
    'Dm': 9.5e-10,           # [m²/s] molecular diffusivity of Pb²⁺

    # Numerical settings
    'Nz': 80,                # spatial nodes
    'rtol': 1e-8,
    'atol': 1e-10,
}
```

### Langmuir Isotherm with pH and T Corrections

```python
def langmuir_qstar(C, p):
    """q*(C) with pH correction (exponential) and T correction (van't Hoff + linear qmax)."""
    R = 8.314
  
    # pH correction
    dpH = p['pH'] - p['pH_ref']
    qmax = p['qmax_ref'] * np.exp(p['kappa_qmax'] * dpH)
    b = p['b_ref'] * np.exp(p['kappa_b'] * dpH)
  
    # Temperature correction for b (van't Hoff)
    dT_inv = 1.0/p['T'] - 1.0/p['T_ref']
    b = b * np.exp(-p['dH_ads'] / R * dT_inv)
  
    # Temperature correction for qmax (linear from 3-point data)
    # slope: (27.78-25.00)/(343.15-303.15) = 0.0695 mg/g/K = 6.95e-5 kg/kg/K
    qmax = qmax + 6.95e-5 * (p['T'] - p['T_ref'])
  
    # Langmuir isotherm
    C_safe = np.maximum(C, 0.0)
    return qmax * b * C_safe / (1.0 + b * C_safe)
```

### Curve Conditions

```python
curve_conditions = {
    'A': {'C0': 0.1,   'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=100, L=4.5, Q=1 (CAL)'},
    'B': {'C0': 0.07,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=70, L=4.5, Q=1'},
    'C': {'C0': 0.05,  'L': 0.045, 'Q': 1.667e-8, 'label': 'C₀=50, L=4.5, Q=1'},
    'D': {'C0': 0.1,   'L': 0.030, 'Q': 1.667e-8, 'label': 'C₀=100, L=3.0, Q=1'},
    'E': {'C0': 0.1,   'L': 0.045, 'Q': 5.0e-8,   'label': 'C₀=100, L=4.5, Q=3'},
}
```

---

## 7. MODULE 2: model.py — PDE Solver

### Governing Equations

**Liquid phase:**

```
ε_b · ∂C/∂t = D_L · ∂²C/∂z² − u_s · ∂C/∂z − (1−ε_b) · ρ_p · ∂q/∂t
```

Dividing through by ε_b:

```
∂C/∂t = (D_L/ε_b) · ∂²C/∂z² − u · ∂C/∂z − [(1−ε_b)·ρ_p/ε_b] · ∂q/∂t
```

where u = u_s/ε_b is interstitial velocity.

**Solid phase (LDF):**

```
∂q/∂t = k_LDF · (q*(C) − q)
```

### Boundary Conditions (Danckwerts)

**Inlet (z=0):** `u·C_feed = u·C(0,t) − D_L · ∂C/∂z|_{z=0}`

- Rearrange: `∂C/∂z|_{z=0} = (u/D_L)·(C(0) − C_feed)`
- Ghost node: `C_{-1} = C[1] − 2·dz·(u/D_L)·(C[0] − C_feed)`

**Outlet (z=L):** `∂C/∂z|_{z=L} = 0`

- Ghost node: `C_{N} = C[N-1]`

### Implementation (Vectorized)

The RHS function must:

1. Extract C (nodes 0..Nz-1) and q (nodes Nz..2Nz-1) from state vector y
2. Compute q* = langmuir_qstar(C, p) at each node
3. Compute dq/dt = k_LDF · (q* − q) at each node
4. Build extended array C_ext with ghost nodes at both ends
5. Compute d²C/dz² = (C_{i+1} − 2C_i + C_{i-1}) / dz² for all nodes
6. Compute dC/dz: Danckwerts expression at inlet, central differences interior, zero at outlet
7. Compute dC/dt = (D_L/ε_b)·d²C/dz² − u·dC/dz − sink·dq/dt
8. Return concatenated [dCdt, dqdt]

### Key Sink Coefficient

```python
sink = (1 - eps_b) * rho_p / eps_b
```

With corrected values: `(1−0.38) × 1100 / 0.38 = 1794.7 kg/m³`

### run_simulation() Function

**Inputs:** parameter dict p, t_end (optional), t_eval (optional), method ('LSODA')

**Default t_end estimation:** 10 × EBCT

**Initial conditions:** C(z,0) = 0, q(z,0) = 0 (clean bed)

**Outputs:** dict with time_s, time_min, C_outlet (normalized), C_field, q_field, z, params, sol

### make_params_for_curve() Function

Takes base params + curve label ('A'...'E'), returns modified params dict with C0, L, Q changed.

---

## 8. MODULE 3: calibrate.py

### Calibration Strategy: Two-Parameter Fit on Curve A

**Parameters to calibrate:**

1. `k_LDF` — LDF mass transfer coefficient [s⁻¹]
2. `q_max_eff` — Column-effective maximum capacity [kg/kg]

**Why two parameters:** The batch Langmuir q_max (25 mg/g) represents equilibrium capacity. In a dynamic column, the effective capacity is typically lower (40–80% of batch) due to incomplete utilization of the mass transfer zone. Calibrating q_max_eff separately is standard practice.

**Optimizer:** `differential_evolution` from scipy.optimize (global search, robust to local minima)

**Bounds (in log10 space):**

- k_LDF: [1e-5, 1e-2] s⁻¹ → log10 bounds: [-5, -2]
- q_max_eff: [3, 30] mg/g → log10 bounds: [log10(3), log10(30)]

**Objective:** RMSE between model C/C₀ and Curve A data

**Procedure:**

1. Load Curve A data (time_min, C_over_C0)
2. For each candidate (k_LDF, q_max_eff):
   a. Set p['kLDF_ref'] = k_LDF
   b. Set p['qmax_ref'] = q_max_eff / 1000 (mg/g → kg/kg)
   c. Run simulation with Curve A conditions
   d. Interpolate model output onto data time points
   e. Compute RMSE
3. differential_evolution minimizes RMSE
4. Report: k_LDF_opt, q_max_opt, RMSE, R²

**Convergence criteria:**

- maxiter: 50 generations
- tol: 1e-6
- polish: True (refine with local optimizer)

**Expected results (order of magnitude):**

- k_LDF: ~1e-4 to 1e-3 s⁻¹
- q_max_eff: ~5–15 mg/g (< 25 mg/g batch value)
- RMSE: < 0.05
- R²: > 0.95

### Outputs to Save

1. `calibration_results.json` — optimal parameters, metrics
2. `calibration_fit.png` — model vs data plot + residuals
3. Updated params dict with calibrated values

---

## 9. MODULE 4: validate.py

### Validation Protocol

**CRITICAL RULE:** After calibration, FREEZE k_LDF and q_max_eff. Do NOT re-fit for validation curves.

**Procedure for each curve (B, C, D, E):**

1. Load curve data
2. Create params with calibrated k_LDF and q_max_eff, but change C0/L/Q per curve_conditions
3. Run simulation (forward prediction, no fitting)
4. Compute: RMSE, R², breakthrough time error, exhaustion time error

### Success Criteria

| Metric    | Calibration Target | Validation Target |
| --------- | ------------------ | ----------------- |
| R²       | ≥ 0.97            | ≥ 0.90           |
| RMSE/C₀  | ≤ 0.03            | ≤ 0.05           |
| Δt_b/t_b | ≤ 5%              | ≤ 15%            |

**Breakthrough time (t_b):** time when C/C₀ first reaches 0.05
**Exhaustion time (t_e):** time when C/C₀ first reaches 0.95

### Special Notes for Curve D (L=3.0 cm)

Curve D changes bed height. When L changes:

- Nz remains the same, but dz changes
- ρ_b may differ: m_D = 3.56 g → ρ_b,D = 3.56e-3 / (A×0.030) = 746 kg/m³ → ε_b,D = 1 - 746/1100 = 0.32
- **Decision:** Use same ε_b=0.38 for simplicity (document this assumption), OR compute ε_b per curve
- Safer approach: recalculate ε_b for D only if validation metrics fail with uniform ε_b

### Special Notes for Curve E (Q=3 mL/min)

Curve E triples the flow rate. This changes:

- u_s, u, Re, D_L (all recomputed in compute_derived)
- EBCT decreases by 3×
- Expected behavior: much earlier breakthrough, steeper front
- R² target relaxed to ≥ 0.85 for Curve E due to original YN R²=0.815

### Outputs to Save

1. `validation_summary.json` — all metrics for B, C, D, E
2. `validation_curves.png` — 4-panel plot (one per curve, model vs data)
3. `validation_residuals.png` — residual analysis

---

## 10. MODULE 5: sensitivity.py — 53-Experiment Campaign

### Experiment Schedule

#### Group 1: Baseline (1 run)

| # | Experiment | Conditions                            |
| - | ---------- | ------------------------------------- |
| 1 | Baseline   | Calibrated params, nominal conditions |

#### Group 2: pH Sweep (7 runs)

| #    | pH                    | All others nominal                      |
| ---- | --------------------- | --------------------------------------- |
| 2–8 | 3, 4, 5, 5.5, 6, 7, 8 | T=303.15K, Q=1.667e-8, C₀=0.1, L=0.045 |

#### Group 3: Temperature Sweep (7 runs)

| #     | T (K)                                                  | All others nominal                   |
| ----- | ------------------------------------------------------ | ------------------------------------ |
| 9–15 | 288.15, 293.15, 298.15, 303.15, 308.15, 313.15, 318.15 | pH=5.5, Q=1.667e-8, C₀=0.1, L=0.045 |

#### Group 4: Flow Rate / Contact Time Sweep (5 runs)

| #  | Q multiplier | Q (m³/s) | EBCT change   |
| -- | ------------ | --------- | ------------- |
| 16 | 0.5×        | 8.335e-9  | 2× longer    |
| 17 | 1×          | 1.667e-8  | nominal       |
| 18 | 1.5×        | 2.501e-8  | 1.5× shorter |
| 19 | 2×          | 3.334e-8  | 2× shorter   |
| 20 | 3×          | 5.001e-8  | 3× shorter   |

#### Group 5a: pH–T Interaction (12 runs)

pH = {4, 6, 8} × T = {288.15, 298.15, 308.15, 318.15}

#### Group 5b: pH–Flow Interaction (9 runs)

pH = {4, 6, 8} × Q_mult = {0.5, 1, 2}

#### Group 5c: T–Flow Interaction (8 runs)

T = {288.15, 298.15, 308.15, 318.15} × Q_mult = {0.5, 1, 2}

#### Group 6: Dynamic Scenarios (4 runs)

**6a — Startup Transient:** Standard simulation, measure time to 1% C₀ at outlet, capture q(z,t) snapshots at 5, 10, 20, 30 min.

**6b — Concentration Shock:** At t_shock = 0.5 × t_b(baseline), double C₀ from 100 to 200 mg/L. Implement via time-varying C_feed(t) in the Danckwerts BC.

**6c — pH Step-Change:** At t_shock, drop pH from 5.5 to 3.0. This reduces q_max and b, which can cause desorption (release of adsorbed Pb²⁺). Look for outlet concentration spike > C₀.

**6d — Seasonal Temperature:** T(t) = 303.15 + 10·sin(2π·t/t_year) where t_year = 365.25×24×3600 s. Run for 1 year at nominal Q and C₀.

### Implementation for Dynamic Scenarios

Dynamic scenarios 6b–6d require modifications to the RHS function to support time-varying inputs. The cleanest approach:

```python
def build_rhs_dynamic(p, C_feed_func=None, pH_func=None, T_func=None):
    """RHS with optional time-varying feed, pH, and temperature."""
    # If C_feed_func is None, use constant p['C0']
    # If pH_func is not None, recompute isotherm at each timestep
    # If T_func is not None, recompute k_LDF and isotherm at each timestep
```

### Outputs for Each Run

For each experiment, save:

- Breakthrough time t_b (C/C₀ = 0.05)
- 50% breakthrough time t_50 (C/C₀ = 0.50)
- Exhaustion time t_e (C/C₀ = 0.95)
- Removal efficiency η at a fixed service time (e.g., 200 min)
- Volume treated before breakthrough V_b = Q × t_b

### Post-Processing: Key Figures

1. **Breakthrough families:** Overlay all pH sweep curves; overlay all T sweep curves; overlay all Q sweep curves
2. **Sensitivity tornado/spider plot:** Relative change in t_b for ±20% change in each parameter
3. **Interaction contour plots:** Removal efficiency as function of (pH, T), (pH, Q), (T, Q)
4. **Operating envelope:** Shaded region in pH–T space where η ≥ 95%
5. **Dynamic response plots:** Outlet concentration vs time for each dynamic scenario

---

## 11. MODULE 6: optimize.py — NSGA-II

### Problem Formulation

**Decision variables (3):**

| Variable | Range                | Units                 |
| -------- | -------------------- | --------------------- |
| pH_set   | [3, 9]               | –                    |
| T_set    | [288.15, 318.15]     | K                     |
| Q        | [8.335e-9, 5.001e-8] | m³/s (0.5–3 mL/min) |

**Objectives (3, all framed as MINIMIZE for pymoo):**

1. **f₁ = −η** (maximize removal → minimize negative removal)

   - η = 1 − (∫C_out dt) / (C₀ × t_service)
   - t_service = fixed at 200 min (or compute per-run)
2. **f₂ = J_cost** (minimize operating cost proxy)

   - J_cost = α·|pH − 7| + β·max(T − 298.15, 0) + γ/Q
   - α = 10.0 (chemical dosing cost per pH unit from neutral)
   - β = 0.5 (heating cost per K above ambient)
   - γ = 1e-6 (throughput penalty)
3. **f₃ = −V_treated** (maximize volume treated → minimize negative)

   - V_treated = Q × t_b [m³]

**Constraints:**

- C_out(t_service)/C₀ ≤ 0.05 (effluent limit)

### pymoo Setup

```python
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import Problem
from pymoo.optimize import minimize as pymoo_minimize
from pymoo.termination import get_termination

class FixedBedProblem(Problem):
    def __init__(self):
        super().__init__(
            n_var=3,           # pH, T, Q
            n_obj=3,           # removal, cost, throughput
            n_ieq_constr=1,    # effluent limit
            xl=[3.0, 288.15, 8.335e-9],
            xu=[9.0, 318.15, 5.001e-8],
        )

    def _evaluate(self, X, out, *args, **kwargs):
        # X is (pop_size, 3) array
        # For each row, run simulation, compute objectives
        ...
        out["F"] = F  # (pop_size, 3)
        out["G"] = G  # (pop_size, 1) constraint violations
```

### NSGA-II Parameters

```python
algorithm = NSGA2(pop_size=100)
termination = get_termination("n_gen", 100)
```

**Total evaluations:** 100 × 100 = 10,000 simulations

**Performance optimization:** Use Nz=40 (coarser grid) for NSGA-II to reduce per-evaluation time from ~10s to ~2s. Verify that Nz=40 gives similar breakthrough curves to Nz=80 before proceeding.

### Outputs

1. `pareto_front.csv` — Pareto-optimal solutions with decision variables and objectives
2. `pareto_2d_removal_cost.png` — 2D Pareto: removal vs cost
3. `pareto_2d_removal_throughput.png` — 2D Pareto: removal vs throughput
4. `pareto_3d.png` — 3D scatter of all three objectives
5. `operating_envelope.png` — Feasible pH–T region where effluent is met
6. Identify and label: knee region, cost-minimum, performance-maximum

---

## 12. MODULE 7: plots.py

### Style Requirements

All figures should be publication-quality:

- Font: Arial or sans-serif, 12pt labels, 10pt tick labels
- Line width: 2pt for model, markers for data
- DPI: 300 for saved PNGs
- Color scheme: use colorblind-friendly palette (e.g., tableau10)
- Grid: subtle (alpha=0.3)
- Figure size: (10, 6) for single panels, (14, 5.5) for dual panels, (14, 10) for quad panels

### Required Figures

| #  | Figure                                      | Type    | From Module |
| -- | ------------------------------------------- | ------- | ----------- |
| 1  | Calibration fit (model vs data + residuals) | 2-panel | calibrate   |
| 2  | Validation curves (B, C, D, E)              | 4-panel | validate    |
| 3  | pH sensitivity breakthrough family          | single  | sensitivity |
| 4  | T sensitivity breakthrough family           | single  | sensitivity |
| 5  | Q sensitivity breakthrough family           | single  | sensitivity |
| 6  | Sensitivity tornado/spider plot             | single  | sensitivity |
| 7  | pH–T interaction contour                   | single  | sensitivity |
| 8  | pH–Q interaction contour                   | single  | sensitivity |
| 9  | T–Q interaction contour                    | single  | sensitivity |
| 10 | Operating envelope (pH–T)                  | single  | sensitivity |
| 11 | Dynamic: concentration shock response       | single  | sensitivity |
| 12 | Dynamic: pH step-change response            | single  | sensitivity |
| 13 | Dynamic: seasonal T response                | single  | sensitivity |
| 14 | Pareto front (2D: removal vs cost)          | single  | optimize    |
| 15 | Pareto front (2D: removal vs throughput)    | single  | optimize    |
| 16 | Pareto front (3D)                           | single  | optimize    |
| 17 | Grid convergence study                      | single  | model       |
| 18 | Summary dashboard (2×3 or 3×3 panel)      | multi   | all         |

---

## 13. MODULE 8: main.py — Master Runner

```python
"""
Master execution script.
Run: python main.py [phase]

Phases:
  setup     - Create directories, copy data, install dependencies
  test      - Quick test with initial guess parameters
  calibrate - Run 2-parameter calibration on Curve A
  validate  - Blind prediction of Curves B-E
  sweep     - Run 53-experiment sensitivity campaign
  optimize  - Run NSGA-II multi-objective optimization
  plots     - Generate all publication figures
  all       - Run everything in order
"""
```

Each phase should:

1. Print a clear header
2. Time the execution
3. Save results to the appropriate results/ subdirectory
4. Print a summary of key metrics
5. Exit gracefully with clear error messages if something fails

---

## 14. TESTING & VALIDATION CRITERIA

### Smoke Test (Before Calibration)

Run model.py with initial guess k_LDF=1e-3 on Curve A conditions. Verify:

- [ ] Solver completes without error
- [ ] C_outlet starts at 0 and approaches 1.0
- [ ] Breakthrough is a smooth S-curve
- [ ] No negative concentrations
- [ ] Wall time < 30 seconds for 80 nodes

### Grid Convergence Test

Run Curve A with Nz = 20, 40, 60, 80, 100, 120. Plot t_b vs Nz. Verify:

- [ ] t_b converges (< 2% change from Nz=80 to Nz=120)
- [ ] Nz=80 is sufficient (within 1% of Nz=120)

### Mass Balance Check

At any time t, verify:

```
mass_in = Q × C₀ × t
mass_out = Q × ∫₀ᵗ C_outlet dt
mass_adsorbed = ∫₀ᴸ (1−ε_b) × ρ_p × q(z,t) × A dz
mass_in_liquid = ∫₀ᴸ ε_b × C(z,t) × A dz
```

Check: `mass_in ≈ mass_out + mass_adsorbed + mass_in_liquid` (error < 1%)

### Calibration Quality Checks

- [ ] k_LDF is in physically reasonable range: 1e-5 to 1e-1 s⁻¹
- [ ] q_max_eff is < q_max_batch (25 mg/g) — should be 5–20 mg/g
- [ ] Column efficiency (q_max_eff / q_max_batch) is 20–80%
- [ ] Residuals show no systematic pattern (not all positive early, all negative late)
- [ ] R² ≥ 0.95

---

## 15. EXECUTION ORDER

Execute these phases strictly in order. Do not skip.

### Phase 1: Setup

```bash
pip install numpy scipy matplotlib pandas pymoo --break-system-packages
mkdir -p fixedbed/{data,src,results/{calibration,validation,sensitivity,optimization,summary}}
# Copy CSV files to fixedbed/data/
# Create all Python modules in fixedbed/src/
```

### Phase 2: Smoke Test

```bash
cd fixedbed && python -c "from src.model import run_simulation; from src.params import params; r = run_simulation(params); print('OK, t_b ~', r['time_min'][r['C_outlet']>=0.05][0] if any(r['C_outlet']>=0.05) else 'no breakthrough')"
```

### Phase 3: Grid Convergence

Run with Nz = 20, 40, 60, 80, 100, 120. Save plot.

### Phase 4: Calibrate

```bash
python main.py calibrate
```

Expected wall time: 5–30 minutes (depends on differential_evolution convergence)

### Phase 5: Validate

```bash
python main.py validate
```

Expected wall time: < 5 minutes

**STOP if validation fails** (R² < 0.85 for any curve except E). Diagnose before proceeding.

### Phase 6: Sensitivity Sweeps

```bash
python main.py sweep
```

Expected wall time: 30–60 minutes (53 simulations × ~30s each)

### Phase 7: Optimization

```bash
python main.py optimize
```

Expected wall time: 2–6 hours (10,000 simulations at coarser grid)

### Phase 8: Final Plots

```bash
python main.py plots
```

---

## 16. TROUBLESHOOTING GUIDE

### Problem: Solver fails with "Excess work done on this call"

**Cause:** System too stiff for current tolerances
**Fix:** Reduce rtol to 1e-6, atol to 1e-8. If still fails, try method='BDF' or reduce Nz.

### Problem: Negative concentrations

**Cause:** Ghost node implementation error or tolerances too loose
**Fix:** Add `C = np.maximum(C, 0)` after extracting from state vector (clip, don't fix root cause). Check Danckwerts ghost node formula.

### Problem: Calibration stuck at RMSE > 0.1

**Cause:** Wrong parameter bounds or incorrect unit conversions
**Fix:** Verify b_ref units (m³/kg, not L/mg). Check sink coefficient calculation. Try wider bounds for k_LDF. Print parameter values inside objective function to spot unit errors.

### Problem: Breakthrough never occurs (C/C₀ stays near 0)

**Cause:** q_max too large or k_LDF too small (infinite capacity or no kinetics)
**Fix:** Check q_max_ref is in kg/kg (0.025, not 25). Check k_LDF is reasonable (~1e-4). Verify simulation runs long enough (increase t_end).

### Problem: Breakthrough happens immediately (C/C₀ jumps to 1 at t≈0)

**Cause:** q_max_eff too small, or ε_b too large (0.844 is wrong!)
**Fix:** Use corrected ε_b=0.38. Check rho_p=1100 not 435.

### Problem: NSGA-II runs but produces empty or clustered Pareto front

**Cause:** Constraint too strict or objective normalization wrong
**Fix:** Relax effluent constraint to C/C₀ ≤ 0.10. Check that all three objectives vary meaningfully over the variable ranges.

---

## 17. FINAL DELIVERABLES CHECKLIST

When the pipeline is complete, these files must exist:

### Data & Parameters

- [ ] `data/curve_{A,B,C,D,E}.csv`
- [ ] `src/params.py` with corrected values

### Calibration

- [ ] `results/calibration/calibration_results.json`
- [ ] `results/calibration/calibration_fit.png`
- [ ] Console output: k_LDF_opt, q_max_opt, RMSE, R²

### Validation

- [ ] `results/validation/validation_summary.json`
- [ ] `results/validation/validation_curves.png`
- [ ] Console output: R², RMSE, Δt_b for each curve

### Sensitivity

- [ ] `results/sensitivity/sweep_results.csv` (53 rows × metrics)
- [ ] `results/sensitivity/breakthrough_pH.png`
- [ ] `results/sensitivity/breakthrough_T.png`
- [ ] `results/sensitivity/breakthrough_Q.png`
- [ ] `results/sensitivity/tornado_plot.png`
- [ ] `results/sensitivity/contour_pH_T.png`
- [ ] `results/sensitivity/contour_pH_Q.png`
- [ ] `results/sensitivity/contour_T_Q.png`
- [ ] `results/sensitivity/operating_envelope.png`
- [ ] `results/sensitivity/dynamic_shock.png`
- [ ] `results/sensitivity/dynamic_pH_step.png`
- [ ] `results/sensitivity/dynamic_seasonal_T.png`

### Optimization

- [ ] `results/optimization/pareto_front.csv`
- [ ] `results/optimization/pareto_2d_removal_cost.png`
- [ ] `results/optimization/pareto_2d_removal_throughput.png`
- [ ] `results/optimization/pareto_3d.png`
- [ ] `results/optimization/operating_envelope_nsga.png`

### Summary

- [ ] `results/summary/dashboard.png`
- [ ] `results/summary/key_metrics.json`

---

## KNOWN LIMITATIONS (Document in Thesis)

1. **pH dependence uses literature-estimated κ values** (0.35 for q_max, 0.25 for b). These were not fitted from this system's data because all experiments were at pH 5.5. Include sensitivity analysis on κ.
2. **Breakthrough curves are Yoon-Nelson reconstructions**, not digitized experimental scatter. R² of original YN fit (0.815–0.986) quantifies the quality of the reconstruction.
3. **Curve E (Q=3 mL/min, R²=0.815)** should be treated with more caution in validation. Consider reporting validation metrics with and without Curve E.
4. **ε_b is estimated** from column mass balance (0.38), not measured directly. Include ε_b in sensitivity analysis (±20%).
5. **Ea_kLDF = 20 kJ/mol** is a literature estimate from Suzuki (1990), not fitted to this system. Flag this in the T-sensitivity discussion.
