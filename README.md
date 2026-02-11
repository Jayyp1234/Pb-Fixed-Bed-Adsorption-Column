BREAKTHROUGH CURVE DATA - METADATA
==================================

Source Paper:
  Chowdhury, Z.Z., Zain, S.M., Khan, R.A., Rafique, R.F.,
  and Khalid, K. (2012). BioResources 7(3), 2895-2915.

Reconstruction Method:
  Yoon-Nelson model: C/C0 = exp(kYN*(t-tau)) / (1 + exp(kYN*(t-tau)))
  Parameters from Table 9 of paper.
  Cross-validated against Thomas model (Table 8).

IMPORTANT NOTES FOR MODEL CALIBRATION:

- These curves are reconstructed from fitted analytical models,
  NOT digitized from original experimental scatter plots.
- The Yoon-Nelson R² ranges from 0.815 to 0.986.
- Curve E (Q=3 mL/min) has lowest R²=0.815; treat with caution.
- For your mechanistic model calibration, fitting to these
  smooth curves is equivalent to fitting to the trend of the
  experimental data (since YN already filtered noise).
- This is a standard approach when original data points are
  not available. Document in your thesis methodology.

Common Conditions (all curves):
  pH = 5.5
  Temperature = 30°C (303.15 K)
  Adsorbent = MFSAC (Mangostana garcinia fruit shell GAC)
  Column diameter = 4.5 cm
  Particle size = 2-3 mm (sieved)

File Inventory:
  curve_A.csv: C0=100 mg/L, L=4.5 cm, Q=1 mL/min (CALIBRATION)
  curve_B.csv: C0=70 mg/L, L=4.5 cm, Q=1 mL/min (VALIDATION #1)
  curve_C.csv: C0=50 mg/L, L=4.5 cm, Q=1 mL/min (VALIDATION #2)
  curve_D.csv: C0=100 mg/L, L=3.0 cm, Q=1 mL/min (VALIDATION #3 - different bed height)
  curve_E.csv: C0=100 mg/L, L=4.5 cm, Q=3 mL/min (VALIDATION #4 - different flow rate)
  all_curves_combined.csv: All 5 curves on common time grid
  README_curve_metadata.txt: This file
