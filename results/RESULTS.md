# Results - cable current-temperature model (Riba & Llauradó, Materials 2022, 15, 6814)

All numbers below are produced by `python -m cable_thermal reproduce` (file generated automatically).

Paper curves were digitized from the published figures. For the conductor-insulation and insulation-jacket traces the paper's measured and simulated curves have the same colour and the digitized trace is the median of both; the jacket-air trace is the measured one. Point-to-point scatter of the digitized traces: about 0.1 K rms, but up to 0.25 K rms (0.5 K peak) in the first 1000 s of Fig. 9, where the two curves are apart.

## 1. Test sequences of the paper (Figs. 9 and 11)

Model = paper Eqs. (2)-(27) with the cable data of Tables 1-4, 9 nodes per material, Δt = 10 s, site elevation H = 280 m (Terrassa laboratory, Eq. 26), still air as assumed by the paper.

### 70 mm² (Table 1/2, Fig. 9)

| Measuring point | paper end [°C] | model end, Eq. 25 corrected [°C] | model end, Eq. 25 as printed [°C] | mean error [K] | RMS error [K] | mean rel. error [%] |
|---|---|---|---|---|---|---|
| Conductor-insulation | 39.31 | 44.77 | 45.10 | +3.26 | 3.40 | +10.6 |
| Insulation-jacket | 37.52 | 43.47 | 43.80 | +3.80 | 3.96 | +12.8 |
| Jacket-air | 35.21 | 40.12 | 40.44 | +3.05 | 3.16 | +10.8 |

### 150 mm² (Table 3/4, Fig. 11)

| Measuring point | paper end [°C] | model end, Eq. 25 corrected [°C] | model end, Eq. 25 as printed [°C] | mean error [K] | RMS error [K] | mean rel. error [%] |
|---|---|---|---|---|---|---|
| Conductor-insulation | 39.54 | 38.69 | 38.74 | -0.42 | 0.45 | -1.4 |
| Insulation-jacket | 37.85 | 37.25 | 37.31 | -0.36 | 0.39 | -1.2 |
| Jacket-air | 37.00 | 34.50 | 34.58 | -0.95 | 1.13 | -3.2 |

Discrete energy balance error of the TDMA solution (max over all steps, W/m): cable70/paper: 7.0e-10, cable70/ieee738: 6.2e-10, cable150/paper: 4.4e-10, cable150/ieee738: 4.9e-10

Heat balance at t = 8600 s (70 mm², model): I²r = 13.14 W/m, P_c = 7.40 W/m, P_r = 5.22 W/m, surface 40.12 °C. Paper Fig. 10b: I²r ≈ 10.8, P_c ≈ 6.3, P_r ≈ 4.4 W/m.

## 2. Diagnostic inverse analysis

Least-squares multipliers on the total heat capacity and on the convection coefficient that bring the model closest to the digitized paper curves (diagnosis only - not used elsewhere):

| Cable | heat-capacity factor | h factor | RMS after fit [K] |
|---|---|---|---|
| cable70 | 2.34 | 1.35 | 0.41 |
| cable150 | 0.85 | 1 (not fitted) | 0.41 |

**These multipliers are not unique and must not be read as measured properties.** Other combinations fit the 70 mm² curves equally well, and each of them is too cold in the first 1000 s:

| I²r | multiplied losses | heat capacity | losses | RMS [K] | mean error of the conductor, t < 1000 s [K] |
|---|---|---|---|---|---|
| ×1.00 | convection only | ×2.34 | ×1.35 | 0.41 | -0.61 |
| ×1.00 | convection + radiation | ×2.30 | ×1.20 | 0.40 | -0.58 |
| ×0.90 | convection + radiation | ×2.06 | ×1.07 | 0.40 | -0.59 |

The paper's own energy balance (Fig. 10b: stored energy = ∫(I²r − P_c − P_r) dt, divided by the Fig. 9 temperature rise) gives a smaller and not constant apparent heat capacity, relative to the model's 375 J/(m K):

| end of step | 120 A | 145 A | 170 A | 185 A | 212 A |
|---|---|---|---|---|---|
| apparent heat capacity / model | 1.68 | 1.40 | 1.28 | 1.17 | 1.12 |
| I²r of Fig. 10b / I²r from Table 1 | 0.90 | 0.90 | 0.90 | 0.90 | 0.84 |

## 3. Numerical verification

* cable70: paper scheme vs independent 121-node Radau reference, max |ΔT| = 0.0068 K (conductor-insulation), 0.0076 K (insulation-jacket), 0.0204 K (jacket-air). Convergence at the conductor-insulation point: N=3 (Δt=40 s): 0.0631 K, N=5 (Δt=20 s): 0.0474 K, N=9 (Δt=10 s): 0.0068 K, N=18 (Δt=5 s): 0.0036 K, N=36 (Δt=2.5 s): 0.0019 K.
* cable150: paper scheme vs independent 121-node Radau reference, max |ΔT| = 0.0098 K (conductor-insulation), 0.0093 K (insulation-jacket), 0.0222 K (jacket-air). Convergence at the conductor-insulation point: N=3 (Δt=40 s): 0.0941 K, N=5 (Δt=20 s): 0.0337 K, N=9 (Δt=10 s): 0.0098 K, N=18 (Δt=5 s): 0.0049 K, N=36 (Δt=2.5 s): 0.0024 K.

With Δt = 10 s the error is governed by the time step: the implicit Euler scheme is first-order accurate in time and second-order accurate in space (checked in `tests/test_regressions.py`).

## 4. Steady-state current-temperature relationship (ampacity at 90 °C)

| Cable | T_air [°C] | model [A] | IEC 60287, k from paper curves [A] | IEC 60287, IEC ρ_T [A] |
|---|---|---|---|---|
| cable70 | 19 | 338 | 354 | 372 |
| cable150 | 23.5 | 548 | 561 | 596 |

The paper's property curves end at 75 °C and are held constant above. Estimate of how much this matters, by extrapolating the last 20 K of every curve linearly instead (an estimate, not measured data):

| Result | held constant (used) | extrapolated |
|---|---|---|
| 70 mm², ampacity at 90 °C [A] | 338.2 | 337.3 |
| 150 mm², ampacity at 90 °C [A] | 548.5 | 547.5 |
| 22 AWG PVC wire (Alpha 3051), ampacity at 105 °C [A] | 11.6 | 11.4 |
| 70 mm², peak after 9.27 kA for 1 s from 90 °C [°C] | 233.8 | 228.4 |

## 5. Short circuit (70 mm²)

Load 338 A (steady 90.0 °C), then 9.27 kA for 1 s (the current that IEC 60949 predicts gives 250 °C adiabatically with the same copper data, K = 203.4 A·s^0.5/mm², β = 212.6 K; standard IEC copper K = 225.7).

* model peak conductor temperature: 233.8 °C (centre), 232.8 °C (conductor-insulation boundary)
* IEC 60949 adiabatic: 250.0 °C (upper bound: no heat leaves the conductor)
* IEC 60949 non-adiabatic, ε = √(1 + X√(t/S) + Y t/S), IEC constants for Cu/XLPE (X = 0.41, Y = 0.12, imperfect contact F = 0.7) → ε = 1.025: 240.6 °C
* IEC 60949 non-adiabatic with the model's own assumptions (paper's XLPE data, perfect contact F = 1) → ε = 1.045: 233.9 °C. The model agrees with the IEC formula when both use the same data; the rest of the difference comes from the contact factor and the XLPE data.
* with the paper's Δt = 10 s the 1 s pulse is not resolved (peak 90.0 °C) - short circuits need Δt ≪ t_sc.

## 6. Sensitivity of the 70 mm² end-of-test temperature

Base (Table 1 data, Eq. 25 corrected): 44.77 °C at t = 8600 s; paper: 39.31 °C.

| Variant | ΔT [K] | RMS vs paper [K] |
|---|---|---|
| Eq. (25) as printed (ρ^0.25) | +0.33 | 3.72 |
| α = 0.00393 1/K (Cu @ 20 °C) | -0.19 | 3.45 |
| ρ_e = 1.7241e-8 Ω·m (IEC 60028) | -1.70 | 2.61 |
| J over π R_A² (joule_area=geometric) | -0.31 | 3.36 |
| ε = 0.95 | -0.86 | 3.02 |
| ε = 0.75 | +0.94 | 4.07 |
| Elevation H = 0 m (sea level) | -0.18 | 3.43 |
| Indoor air speed 0.1 m/s | -1.68 | 2.05 |
| XLPE & PVC density +20 % | -0.15 | 3.39 |
| XLPE & PVC density −20 % | +0.15 | 3.66 |
| Conductor mass = 8960·S_eff | -0.09 | 3.44 |
| Constant properties @20 °C | -0.02 | 3.55 |
| Radiation linearized (implicit) | -0.01 | 3.51 |
| Fig. 10b I²r level (joule ×0.90) | -2.50 | 2.19 |

## 7. Dynamic case and Eq. (1)

Peak conductor-insulation temperature over 48 h: 48.7 °C (variable ambient) vs 42.9 °C (constant 19 °C).

Bare conductor with lumped Eq. (1): 48.87 °C at 8600 s.

## 8. Laboratory environment: elevation and indoor air movement

The paper does not state the elevation (Eq. 26) and assumes still air. The paper cables are preset to the Terrassa laboratory (H = 280 m). Optional indoor air movement uses IEEE 738-2012 forced convection (largest of natural, q_c1, q_c2). Conductor-insulation temperature at the end of each test:

| Case | 70 mm² end [°C] | 70 mm² RMS [K] | 150 mm² end [°C] | 150 mm² RMS [K] |
|---|---|---|---|---|
| Paper | 39.31 | - | 39.54 | - |
| H = 0 m, still air | 44.59 | 3.43 | 38.66 | 0.74 |
| H = 280 m, still air | 44.77 | 3.52 | 38.69 | 0.73 |
| H = 280 m, V = 0.05 m/s | 44.77 | 3.47 | 38.62 | 0.79 |
| H = 280 m, V = 0.1 m/s | 43.09 | 2.05 | 38.05 | 1.06 |
| H = 280 m, V = 0.15 m/s | 40.80 | 0.94 | 37.59 | 1.27 |
| H = 280 m, V = 0.2 m/s | 39.21 | 0.79 | 37.23 | 1.43 |
| H = 280 m, V = 0.25 m/s | 38.03 | 1.23 | 36.95 | 1.56 |
| H = 280 m, V = 0.3 m/s | 37.09 | 1.70 | 36.70 | 1.67 |
| H = 280 m, V = 0.4 m/s | 35.68 | 2.46 | 36.32 | 1.85 |
| H = 280 m, V = 0.5 m/s | 34.65 | 3.04 | 36.01 | 1.99 |

Best-fitting air speed: 70 mm² 0.18 m/s (RMS 0.73 K), 150 mm² 0.00 m/s (RMS 0.73 K). The elevation changes the results by only ~0.2 K.

With the published inputs a draught improves the 70 mm² test and worsens the 150 mm² test. That comparison is misleading, because Table 3 gives a conductor mass that is physically impossible (1.74 kg/m; 150 mm² of copper weigh 1.34 kg/m) and Fig. 10b shows about 10 % less I²r than Table 1. RMS difference to the paper [K] (end error of the conductor [K]), heat capacity not adjusted:

| Inputs | V = 0 m/s | V = 0.05 m/s | V = 0.1 m/s | V = 0.125 m/s | V = 0.15 m/s | V = 0.2 m/s |
|---|---|---|---|---|---|---|
| 70 mm², Table 1 | 3.52 (+5.5) | 3.47 (+5.5) | 2.05 (+3.8) | 1.39 (+2.5) | 0.94 (+1.5) | 0.79 (-0.1) |
| 70 mm², I²r of Fig. 10b (×0.90) | 2.19 (+3.0) | 2.11 (+3.0) | 0.85 (+1.2) | 0.66 (+0.1) | 0.91 (-0.8) | 1.59 (-2.2) |
| 150 mm², Table 3 (1.74 kg/m) | 0.73 (-0.9) | 0.79 (-0.9) | 1.06 (-1.5) | 1.17 (-1.7) | 1.27 (-2.0) | 1.43 (-2.3) |
| 150 mm², real copper mass (1.34 kg/m) | 0.43 (+0.7) | 0.44 (+0.7) | 0.63 (+0.0) | 0.74 (-0.3) | 0.84 (-0.5) | 1.02 (-1.0) |
| 150 mm², real copper mass, I²r ×0.90 | 0.73 (-0.9) | 0.79 (-1.0) | 1.09 (-1.6) | 1.21 (-1.9) | 1.31 (-2.1) | 1.48 (-2.5) |

With these inputs **one air speed of about 0.1 m/s is compatible with both tests** (RMS 0.85 K and 0.63 K). This is plausible, not proven: the paper reports neither the air speed nor a measured resistance, and the 150 mm² test alone still fits best in still air (0.43 K). The I²r reduction is applied to the 70 mm² cable only, because only that cable has a Fig. 10b; the last row shows that the same reduction does not help the 150 mm² test (1.09 K).
