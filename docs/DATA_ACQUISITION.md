**DATA ACQUISITION GUIDE**

Pb²⁺ on Granular Activated Carbon — Fixed-Bed Column Modeling

*Search Protocol, Screening Checklist, Data Extraction Workflow*

Locked System: Langmuir | Danckwerts | Wakao–Funazkri | LSODA | NSGA-II

# **1. LOCKED DECISIONS RECORD**

All modelling decisions are finalized. This table is your reference. Cite it in your thesis methodology section.

| **Decision**     | **Choice**                                           | **Key Reason**                                                                        | **Fallback If Problems Arise**             |
| ---------------------- | ---------------------------------------------------------- | ------------------------------------------------------------------------------------------- | ------------------------------------------------ |
| Metal–Adsorbent       | Pb²⁺ on GAC                                              | Most data-rich system in literature                                                         | Cu²⁺ on GAC (second best data availability)    |
| Isotherm               | Langmuir: q* = q_max·b·C / (1+b·C)                      | 2 parameters; physically interpretable q_max; 90%+ of papers report Langmuir fits for Pb/AC | Sips (if R² < 0.90 on batch data)               |
| Boundary Conditions    | Danckwerts (inlet Robin + outlet Neumann)                  | Correct for any Pe; negligible code cost; panel expects it                                  | Dirichlet (only if Pe > 100 confirmed)           |
| Axial Dispersion       | Wakao & Funazkri (1978)                                    | Most cited; valid for Re 0.008–400; covers lab-scale range                                 | Chung & Wen (if Re < 0.1)                        |
| ODE Solver             | LSODA (dev) → BDF (production)                            | Auto-stiffness detection for safe development; BDF faster for large grids                   | Radau (benchmark if BDF struggles)               |
| Optimization           | NSGA-II (primary) + weighted-sum (check)                   | Full Pareto front; handles non-convex fronts; pymoo implementation                          | Weighted-sum only if compute budget < 1000 evals |
| pH Dependence          | Exponential: q_max(pH) = q_ref·exp(κ·(pH–pH_ref))      | 2-parameter curvature; robust for 3–4 pH levels                                            | Sigmoidal (if 5+ pH levels with clear S-curve)   |
| T Dependence (equil.)  | Van’t Hoff: ln(b(T)) = ln(b_ref) – ΔH/R·(1/T–1/T_ref) | Thermodynamic standard; ΔH has physical meaning                                            | Polynomial (only if non-monotonic T behavior)    |
| T Dependence (kinetic) | Arrhenius: k_LDF(T) = k_ref·exp(–E_a/R·(1/T–1/T_ref))  | Standard for diffusion-controlled kinetics                                                  | None needed                                      |

# **2. EXACTLY WHAT DATA YOU NEED**

You are populating three categories of numbers. Everything in your model depends on these. If a number is missing, your model cannot run. Here is the complete inventory:

## **2.1 Category A: Column Geometry & Operating Conditions (from Paper 1)**

These define the physical setup. You read them directly from the paper’s “Materials and Methods” or “Experimental” section.

| **Parameter**           | **Symbol** | **Where to Find It**                                                        | **If Missing, What to Do**                                                               |
| ----------------------------- | ---------------- | --------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------- |
| Column inner diameter         | D (cm)           | Experimental section, usually Table 1 or first paragraph                          | Cannot proceed without this. Reject paper.                                                     |
| Bed height / column length    | L (cm)           | Same location; sometimes called “bed depth”                                     | If bed volume V_bed and D are given: L = 4V_bed/(πD²)                                        |
| Volumetric flow rate          | Q (mL/min)       | Experimental section or table of conditions                                       | If linear velocity u is given: Q = u·ε_b·πD²/4                                            |
| Influent Pb²⁺ concentration | C_0 (mg/L)       | Experimental section; must be a single stated value, not a range                  | If only a range (e.g., 50–200 mg/L), each breakthrough curve should have its own C_0 labeled  |
| Solution pH                   | pH               | Experimental section; look for “initial pH” or “buffered pH”                  | If not stated: assume pH 5–6 (common for Pb²⁺ studies). Note assumption explicitly.         |
| Temperature                   | T (°C or K)     | Experimental section                                                              | If not stated: assume 25 ± 2 °C (room temperature). Note assumption.                         |
| Particle size                 | d_p (mm)         | Adsorbent characterization section; often given as mesh range (e.g., 20–40 mesh) | Convert mesh to mm: d_p = geometric mean. 20–40 mesh ≈ 0.42–0.84 mm → d_p ≈ 0.59 mm       |
| Adsorbent mass                | m (g)            | Experimental section or table                                                     | If bed density ρ_b and bed volume are given: m = ρ_b·V_bed                                  |
| Bed porosity                  | ε_b             | Rarely reported directly                                                          | Estimate: ε_b = 1 – ρ_b/ρ_p. For GAC: ε_b ≈ 0.38–0.42 is standard. Use 0.40 as default. |
| Bulk density                  | ρ_b (kg/m³)    | Sometimes in adsorbent characterization table                                     | If mass m and V_bed known: ρ_b = m/V_bed. Typical GAC: 400–550 kg/m³                        |
| Particle density              | ρ_p (kg/m³)    | Rarely reported                                                                   | Typical GAC: 700–900 kg/m³. Use 800 if not given. Note assumption.                           |

## **2.2 Category B: Isotherm Parameters (from Paper 1 or a Companion Batch Study)**

These define how Pb²⁺ distributes between liquid and solid at equilibrium. You need them at a **known pH and T** so you can later build the pH/T dependence functions.

| **Parameter**                        | **Symbol** | **Where to Find It**                               | **Typical Range for Pb²⁺/GAC**         |
| ------------------------------------------ | ---------------- | -------------------------------------------------------- | ---------------------------------------------- |
| Maximum monolayer capacity                 | q_max (mg/g)     | Isotherm results table; look for “Langmuir parameters” | 20–120 mg/g (varies with GAC type and pH)     |
| Langmuir affinity constant                 | b (L/mg)         | Same table, next column after q_max                      | 0.01–0.5 L/mg                                 |
| R² of Langmuir fit                        | R²              | Same table or text                                       | Must be > 0.95; if < 0.90 consider Sips        |
| pH at which isotherm was measured          | pH_iso           | Batch experiment section                                 | CRITICAL: must be explicitly stated            |
| Temperature at which isotherm was measured | T_iso            | Same section                                             | Usually 25 °C (298 K); sometimes 20 or 30 °C |

**Ideal scenario:** Paper 1 reports Langmuir parameters at 2–3 different pH values (e.g., pH 3, 5, 7) and/or 2–3 temperatures (e.g., 25, 35, 45 °C). This lets you fit the exponential pH form and van’t Hoff T form directly.

**Common scenario:** Paper 1 reports isotherm only at one pH and T. In this case, you need a **supplementary batch paper** (Paper 3) that studied Pb²⁺ on a similar GAC across multiple pH/T values.

## **2.3 Category C: Breakthrough Curve Data (from Paper 1, digitized)**

This is the actual experimental curve you will calibrate against. You extract it by digitizing the figure.

| **Data Item**               | **Format Needed**                | **How to Extract**                                                                        |
| --------------------------------- | -------------------------------------- | ----------------------------------------------------------------------------------------------- |
| C/C_0 vs time (or vs bed volumes) | CSV: two columns [time_min, C_over_C0] | Digitize from figure using WebPlotDigitizer                                                     |
| Breakthrough time t_b             | Single number (minutes)                | Read from curve: time when C/C_0 = 0.05 (or as defined by paper)                                |
| Exhaustion time t_e               | Single number (minutes)                | Read from curve: time when C/C_0 = 0.95                                                         |
| Number of data points             | Count                                  | Aim for 20–50 digitized points across the full curve. More points near the breakthrough front. |

# **3. SEARCH PROTOCOL (Step-by-Step)**

    Goal: One paper with a complete column breakthrough curve + Langmuir batch isotherm for Pb²⁺ on GAC, with all geometry and conditions reported.

**Open Google Scholar. Run these queries in order. Stop as soon as you find a Tier-1 paper.**

**Query 1 (most specific, highest hit rate):**

“fixed-bed” “breakthrough curve” “lead” OR “Pb” “activated carbon” “Langmuir” column

*This targets papers that did both batch isotherm fitting (Langmuir) and column experiments.*

**Query 2 (broader, catches more journals):**

“column adsorption” “Pb(II)” OR “lead(II)” “granular activated carbon” breakthrough

*Some papers write Pb(II) instead of Pb²⁺. This catches those.*

**Query 3 (pH/T focus for supplementary data):**

“Pb” OR “lead” “activated carbon” “isotherm” “pH” “temperature” “Langmuir” batch

*Use this to find a companion batch study if Paper 1 only has isotherm at one pH/T.*

**Query 4 (recent, high-quality journals):**

“fixed bed” “lead removal” “activated carbon” “breakthrough” 2015..2025

*Restricts to recent papers. These tend to report more complete datasets.*

**Query 5 (specific commercial AC brands):**

“Filtrasorb” OR “Norit” OR “Darco” “lead” “column” “breakthrough”

*Commercial GACs have well-characterized properties. Papers using them tend to report full parameters.*

## **3.2 Phase 2: Screen Papers (The 5-Minute Checklist)**

For each paper found, spend **no more than 5 minutes** screening it. Go through this checklist in order. If any MANDATORY item fails, move to the next paper immediately.

| **Check #** | **What to Look For**                 | **Where to Look**                  | **Pass / Fail Criteria**                                                                                                                 | **Time** |
| ----------------- | ------------------------------------------ | ---------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------- | -------------- |
| 1                 | Is there a breakthrough curve figure?      | Scan all figures for C/C_0 vs time plot  | PASS: Clear figure with data points or smooth curve. FAIL: No breakthrough figure → REJECT.                                                   | 30 sec         |
| 2                 | Is the figure digitizable?                 | Zoom in on the breakthrough figure       | PASS: Axes labeled, data points visible, resolution adequate. FAIL: Blurry, overlapping curves with no legend → REJECT.                       | 30 sec         |
| 3                 | Column dimensions reported?                | Experimental section, Table 1            | PASS: Both D and L (or bed volume) given. FAIL: Neither D nor L → REJECT.                                                                     | 30 sec         |
| 4                 | Flow rate reported?                        | Experimental section                     | PASS: Q or u explicitly stated. FAIL: “optimized flow rate” with no number → REJECT.                                                        | 15 sec         |
| 5                 | Influent concentration C_0?                | Experimental section                     | PASS: Single number for Pb²⁺. FAIL: Only a range with no per-curve labels → REJECT.                                                         | 15 sec         |
| 6                 | pH stated?                                 | Experimental section                     | PASS: Specific value. CONDITIONAL: Not stated → mark as Tier 2, continue.                                                                     | 15 sec         |
| 7                 | Temperature stated?                        | Experimental section                     | PASS: Specific value. CONDITIONAL: Not stated → assume 25°C, mark Tier 2.                                                                    | 15 sec         |
| 8                 | Particle size?                             | Adsorbent characterization               | PASS: d_p or mesh range given. CONDITIONAL: Not stated → Tier 2.                                                                              | 15 sec         |
| 9                 | Langmuir isotherm parameters?              | Results section, isotherm table          | PASS: q_max and b reported with R². BONUS: At multiple pH or T. CONDITIONAL: No isotherm → still usable if you find a companion batch paper. | 1 min          |
| 10                | Same adsorbent available in another study? | Google the AC brand name + Pb + Langmuir | BONUS: Finding another paper with the same GAC gives you validation data.                                                                      | 1 min          |

**Scoring:** If checks 1–5 all pass = paper is usable. If checks 6–9 also pass = Tier 1. If 1–2 items in checks 6–9 are conditional = Tier 2.

## **3.3 Phase 3: Find Validation Paper (Paper 2)**

Once you have Paper 1, search for Paper 2 using these strategies:

1. **Same-group strategy:** Check references in Paper 1 and papers that cite Paper 1 (Google Scholar “Cited by”). The same group often publishes follow-up studies with different conditions.
2. **Same-AC strategy:** Search for the same commercial GAC brand: “[Brand name]” “lead” OR “Pb” “column” “breakthrough”
3. **Different-condition strategy:** If Paper 1 used Q = 5 mL/min and C_0 = 50 mg/L, look for a paper with Q = 10 mL/min or C_0 = 100 mg/L on similar GAC. This gives meaningful validation.

**Acceptable validation scenarios (in order of strength):**

• **Best:** Same GAC, same metal, different Q or L or C_0 (tests your model’s predictive ability across operating conditions).

• **Good:** Same GAC, same metal, different pH or T (tests your pH/T correlations).

• **Acceptable:** Similar GAC (same brand family), same metal, any different condition.

• **Marginal:** Different GAC type, same metal. You will need to re-fit isotherm but can validate the column model structure.

# **4. DATA EXTRACTION WORKFLOW**

Once you have Paper 1, follow these steps exactly. Estimated total time: 2–3 hours.

## **Step 4.1: Record All Parameters in the Master Table**

Open a spreadsheet (or a Python dict). Fill in every row of this table from Paper 1:

| **Parameter**     | **Value from Paper 1** | **Units** | **Source (Table/Page/Estimated)** | **Confidence** |
| ----------------------- | ---------------------------- | --------------- | --------------------------------------- | -------------------- |
| D (column diameter)     | [fill in]                    | cm              | [e.g., Table 1, p.3]                    | High / Estimated     |
| L (bed height)          | [fill in]                    | cm              |                                         |                      |
| Q (flow rate)           | [fill in]                    | mL/min          |                                         |                      |
| C_0 (influent Pb conc.) | [fill in]                    | mg/L            |                                         |                      |
| pH                      | [fill in]                    | —              |                                         |                      |
| T                       | [fill in]                    | °C             |                                         |                      |
| d_p (particle diameter) | [fill in]                    | mm              |                                         |                      |
| m (adsorbent mass)      | [fill in]                    | g               |                                         |                      |
| ε_b (bed porosity)     | [fill in]                    | —              |                                         |                      |
| ρ_b (bulk density)     | [fill in]                    | kg/m³          |                                         |                      |
| ρ_p (particle density) | [fill in]                    | kg/m³          |                                         |                      |
| q_max (Langmuir)        | [fill in]                    | mg/g            |                                         |                      |
| b (Langmuir)            | [fill in]                    | L/mg            |                                         |                      |
| R² (Langmuir fit)      | [fill in]                    | —              |                                         |                      |
| pH_iso (isotherm pH)    | [fill in]                    | —              |                                         |                      |
| T_iso (isotherm T)      | [fill in]                    | °C             |                                         |                      |
| BET surface area        | [fill in]                    | m²/g           |                                         |                      |
| GAC brand/type          | [fill in]                    | —              |                                         |                      |

**The “Confidence” column is critical for your thesis.** Mark each value as:

• **High** — directly reported in the paper with no ambiguity.

• **Estimated** — you computed it from other reported values (document the calculation).

• **Assumed** — you used a literature default because the paper did not report it (cite the default source).

## **Step 4.2: Digitize the Breakthrough Curve**

**Tool: WebPlotDigitizer (free, browser-based)**

URL: https://automeris.io/WebPlotDigitizer/

1. **Upload the figure.** Screenshot or save the breakthrough curve figure from the PDF. Crop to just the plot area if possible.
2. **Calibrate the axes.** Click “2D (X-Y) Plot”. Place 4 calibration points: two on the X-axis (e.g., t = 0 and t = t_max) and two on the Y-axis (e.g., C/C_0 = 0 and C/C_0 = 1). Enter the exact values. This tells the tool the coordinate mapping.
3. **Extract data points.** Click on each data point on the curve. If the curve is a smooth line (no visible markers), click at regular intervals — aim for 30–50 points total, with **higher density near the breakthrough region** (where C/C_0 rises from 0.05 to 0.95) because this is where your model must be most accurate.
4. **Export as CSV.** Download the extracted dataset. Columns should be: time (min), C/C_0. Save as  **paper1_breakthrough.csv** .
5. **Quality check.** Plot the CSV in Python/Excel. Overlay on the original figure (screenshot). Verify that: (a) the extracted points follow the original curve, (b) no points are obviously misclicked, (c) the extracted t_b matches what you’d read by eye.

## **Step 4.3: Compute Derived Parameters**

Some parameters are not directly reported but can be computed from what the paper gives you:

| **Derived Parameter**   | **Formula**                                                | **Inputs Needed**                                   | **Notes**                                                          |
| ----------------------------- | ---------------------------------------------------------------- | --------------------------------------------------------- | ------------------------------------------------------------------------ |
| Interstitial velocity u       | u = Q / (A · ε_b), where A = πD²/4                           | Q, D, ε_b                                                | Convert units: Q in m³/s, D in m → u in m/s                            |
| Bed volume V_bed              | V_bed = A · L                                                   | D, L                                                      | In m³ or cm³                                                           |
| Empty bed contact time (EBCT) | EBCT = V_bed / Q = L · A / Q                                    | L, D, Q                                                   | In minutes; key design parameter                                         |
| Reynolds number Re            | Re = ρ_f · u · d_p / μ                                       | ρ_f ≈ 1000 kg/m³, μ ≈ 0.001 Pa·s for water at 25°C | Check: should be 0.01–10 for typical lab columns                        |
| Schmidt number Sc             | Sc = μ / (ρ_f · D_m), D_m ≈ 9.5 × 10⁻¹⁰ m²/s for Pb²⁺ | μ, ρ_f                                                  | Typically ~1050 for Pb²⁺ in water                                      |
| Axial dispersion D_L          | D_L = (D_m/ε_b) · (20 + 0.5·Re·Sc)                           | Re, Sc, D_m, ε_b                                         | Wakao & Funazkri (1978). Units: m²/s                                    |
| Péclet number Pe             | Pe = u · L / D_L                                                | u, L, D_L                                                 | If Pe > 100: dispersion is minor. If Pe < 100: Danckwerts BCs essential. |
| Bed mass (if not given)       | m = ρ_b · V_bed                                                | ρ_b (or estimate), V_bed                                 | Cross-check with reported mass if available                              |

## **Step 4.4: Build the Python Parameter Dictionary**

Once all values are filled in, organize them into a Python dictionary that your model code will import directly:

**File: params.py**

params = {

    # Column geometry

    'D': 0.025,          # column diameter [m]

    'L': 0.15,           # bed height [m]

    'eps_b': 0.40,       # bed void fraction [-]

    'dp': 0.0006,        # particle diameter [m]

    'rho_p': 800.0,      # particle density [kg/m³]

    # Operating conditions

    'Q': 5.0e-6/60,      # flow rate [m³/s] (converted from 5 mL/min)

    'C0': 50.0,          # influent concentration [mg/L]

    'pH': 5.0,           # operating pH [-]

    'T': 298.15,         # temperature [K]

    # Langmuir isotherm (at reference pH and T)

    'qmax_ref': 45.0,    # maximum capacity [mg/g]

    'b_ref': 0.08,       # affinity constant [L/mg]

    'pH_ref': 5.0,       # pH at which isotherm was measured

    'T_ref': 298.15,     # T at which isotherm was measured [K]

    # pH dependence (exponential form)

    'kappa_qmax': 0.3,   # pH sensitivity for q_max [1/pH unit] — TO BE FITTED

    'kappa_b': 0.2,      # pH sensitivity for b [1/pH unit] — TO BE FITTED

    # T dependence (van’t Hoff + Arrhenius)

    'dH_ads': -25000.0,  # enthalpy of adsorption [J/mol] (negative = exothermic) — TO BE FITTED

    'Ea_kLDF': 20000.0,  # activation energy for k_LDF [J/mol] — TO BE FITTED

    # Kinetics (to be calibrated)

    'kLDF_ref': 0.005,   # LDF coefficient at T_ref [1/s] — TO BE CALIBRATED

    # Fluid properties (water at ~25°C)

    'rho_f': 1000.0,     # fluid density [kg/m³]

    'mu': 0.001,         # dynamic viscosity [Pa·s]

    'Dm': 9.5e-10,       # molecular diffusivity of Pb²⁺ in water [m²/s]

}

**All placeholder values above (45.0, 0.08, etc.) must be replaced with YOUR paper’s actual values.** The values marked “TO BE FITTED” or “TO BE CALIBRATED” will be determined during model calibration.

# **5. SUPPLEMENTARY DATA FOR pH AND TEMPERATURE CORRELATIONS**

Your exponential pH form and van’t Hoff T form each need data at multiple conditions to fit. Here is exactly what you need and how to get it:

## **5.1 For Exponential pH Dependence: q_max(pH) = q_ref · exp(κ · (pH – pH_ref))**

You need q_max at **at least 3 different pH values** (ideally 4–5) for Pb²⁺ on GAC (same or very similar GAC type).

**Data collection strategy:**

1. **Best case:** Paper 1 itself reports Langmuir fits at multiple pH values (some papers systematically vary pH in batch experiments and report separate q_max/b for each).
2. **Common case:** Paper 1 has isotherm at only one pH. You then search for a **companion batch paper** (Paper 3) that studied pH effects on Pb²⁺ adsorption on GAC. Use Query 3 from Section 3.1.
3. **Minimum viable:** Collect q_max values from 3–4 different papers that all used GAC for Pb²⁺ but at different pH values. This introduces sorbent variability, so normalize q_max by BET surface area if possible.

**The fitting procedure (after you have the data):**

You will have a table like this:

| **pH** | **q_max (mg/g)** | **b (L/mg)** | **Source** |
| ------------ | ---------------------- | ------------------ | ---------------- |
| 3.0          | [value]                | [value]            | [Paper ref]      |
| 4.0          | [value]                | [value]            | [Paper ref]      |
| 5.0          | [value]                | [value]            | [Paper ref]      |
| 6.0          | [value]                | [value]            | [Paper ref]      |
| 7.0          | [value]                | [value]            | [Paper ref]      |

Then fit: ln(q_max) = ln(q_ref) + κ · (pH – pH_ref). This is a simple linear regression of ln(q_max) vs pH. The slope = κ, the intercept at pH_ref = ln(q_ref). Report κ with 95% confidence interval and R².

**Do the same for b(pH):** b may also change with pH (typically increasing with pH for heavy metals as competition with H⁺ decreases). Fit the same exponential form or simply report how b varies.

## **5.2 For Van’t Hoff Temperature Dependence**

You need **b at least 2–3 different temperatures** (ideally 3–4) for Pb²⁺ on GAC.

**Data collection strategy:**

1. **Best case:** Paper 1 reports Langmuir fits at 25, 35, 45 °C (many batch studies do this for thermodynamic analysis).
2. **Common case:** Find a paper that explicitly calculates ΔH, ΔS, ΔG for Pb²⁺ on GAC. These papers always report b (or the equivalent K_L in L/mol) at multiple T values. Search: “Pb” “activated carbon” “thermodynamic” “enthalpy” “Langmuir”
3. **Direct shortcut:** Some papers report ΔH_ads directly (e.g., “ΔH = −23.5 kJ/mol”). You can use this value directly in the van’t Hoff equation without re-fitting, as long as the system is Pb²⁺ on GAC.

**The fitting procedure:**

Plot ln(b) vs 1/T. This should be approximately linear. The slope = –ΔH_ads/R. Compute ΔH_ads = –slope × 8.314 J/(mol·K). For Pb²⁺ on GAC, expect ΔH_ads in the range −10 to −40 kJ/mol (exothermic adsorption → capacity decreases with increasing T).

**For k_LDF(T) Arrhenius dependence:** If Paper 1 or any source reports k_LDF (or an equivalent lumped mass transfer coefficient) at 2+ temperatures, fit ln(k_LDF) vs 1/T. Otherwise, use a literature estimate of E_a ≈ 15–30 kJ/mol for heavy metals on carbon (Suzuki, 1990) and note this as an assumed value.

# **6. TIMELINE AND STOPPING RULES**

This is a  **2-week project** . Here is how to allocate your time:

| **Day(s)** | **Task**                                                                     | **Deliverable**                                                                       | **Stop Condition**                                                                                        |
| ---------------- | ---------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------- |
| Day 1–2         | Run search queries; screen papers; select Paper 1 and Paper 2                      | Filled screening checklist; two selected papers downloaded                                  | STOP searching when you have 1 Tier-1 + 1 Tier-1/Tier-2. If after 3 hours you only have Tier-2, proceed anyway. |
| Day 2–3         | Extract all parameters from Paper 1 into master table; digitize breakthrough curve | Completed params.py; paper1_breakthrough.csv; computed derived parameters (Re, Sc, D_L, Pe) | STOP when ALL cells in the master table are filled (even if some are “assumed”)                               |
| Day 3–4         | Find pH/T supplementary data (Paper 3 if needed); build pH/T parameter tables      | q_max vs pH table; b vs T table; fitted κ and ΔH_ads                                      | STOP when you have ≥3 pH values and ≥2 T values with Langmuir parameters                                      |
| Day 4–6         | Code baseline model in Python; calibrate k_LDF against Paper 1 breakthrough        | Working model code; calibrated k_LDF; calibration RMSE and R²                              | STOP calibrating when R² ≥ 0.97 and RMSE/C_0 ≤ 0.03                                                          |
| Day 6–7         | Validate against Paper 2 breakthrough curve                                        | Validation overlay plot; R², RMSE, Δt_b metrics                                           | STOP: if R² ≥ 0.90, model is validated. If R² < 0.90, diagnose (check isotherm, check D_L, check BCs).       |
| Day 7–10        | Run sensitivity sweeps and dynamic scenarios (Section G from Research Plan)        | Breakthrough families; sensitivity plots; dynamic response curves                           | STOP when all 53 runs in the experiment plan are completed                                                      |
| Day 10–13       | Run NSGA-II optimization; generate Pareto fronts and engineering tools             | Pareto plots; operating envelopes; nomograms                                                | STOP when Pareto front is converged (hypervolume metric stabilizes)                                             |
| Day 13–14       | Write results; prepare presentation figures                                        | Draft results section; all figures formatted                                                |                                                                                                                 |

# **7. WHAT TO BRING BACK TO ME NEXT**

After you complete the data search (Days 1–3), come back with the following. I will then generate the tailored Python code for your specific system.

## **7.1 Minimum Information I Need From You**

1. **Paper 1 citation** (authors, year, journal, title) and a brief description of the experimental setup.
2. **The filled master parameter table** from Step 4.1 (all 18 rows, even if some are estimated/assumed).
3. **The digitized breakthrough CSV** (or tell me you’re still working on it and I’ll wait).
4. **Langmuir parameters** (q_max, b) and the pH/T at which they were measured.
5. **Paper 2 citation** and how its conditions differ from Paper 1.
6. **Any pH/T supplementary data** you found (even if incomplete — I can work with 2–3 data points).

## **7.2 What I Will Produce For You Next**

Once I have the above, I will deliver:

• **Complete Python model code** (MOL discretization, LSODA solver, Danckwerts BCs, Langmuir + LDF) tailored to your exact column dimensions and parameters.

• **Calibration script** that automatically fits k_LDF against your digitized breakthrough curve using scipy.optimize.

• **Validation script** that overlays your model prediction on Paper 2’s breakthrough curve and computes all metrics (RMSE, R², Δt_b).

• **pH/T correlation fitting code** that takes your supplementary data and returns κ, ΔH_ads, and E_a with confidence intervals.

• **Sensitivity sweep runner** that executes all 53 experiments from the plan and saves results.

• **NSGA-II optimization setup** using pymoo, configured with your decision variables, objectives, and constraints.

• **Plotting suite** for all engineering deliverables (breakthrough families, Pareto fronts, operating envelopes, resilience maps).
