# Formula check of Riba & Llauradó, *Materials* 2022, 15, 6814

"A Model to Calculate the Current–Temperature Relationship of Insulated and Jacketed Cables",
doi:10.3390/ma15196814 (CC BY 4.0).

Every equation of the paper (Eqs. 1–27) was transcribed from the article's MathML (Europe PMC
full text) and from the PDF, implemented without simplification in `cable_thermal/model.py`,
and checked by:

* **derivation / dimensional analysis** (each term in W/m or W/(m·K));
* **the cited source** (IEEE Std 738-2012 for Eqs. 25–26, CIGRE TB 207 / IEEE 738 for Eq. 1);
* **numerical tests** (`tests/test_model.py`, `tests/test_regressions.py`): TDMA vs dense solver, exact mesh
  geometry, discrete energy conservation, steady state vs analytic cylinder solution, adiabatic
  short circuit vs IEC 60949, independent 121-node Radau reference solver, IEC 60287 consistency.

Legend: ✅ correct · ⚠️ correct but ambiguous/incomplete · ❌ error.

## 1. Governing equations

| Eq. | Content (as published) | Verdict | Notes |
|---|---|---|---|
| 1 | `I²_RMS r(T) = P_c + P_r − P_s + m c_p(T) dT/dt` [W/m] | ✅ | Heat balance of a **bare** conductor (CIGRE/IEEE 738). Moving the solar gain to the right gives −P_s – sign correct. Only used as background; implemented as `simulate_bare_conductor_eq1` for comparison (Fig. 17). |
| 2 | `r(T) = r_T0 [1 + α (T − T0)]` | ✅ / ⚠️ data | Formula correct. **But Table 1 gives α = 0.0043 K⁻¹ with T0 = 20 °C.** For annealed copper α₂₀ = 1/(234.5+20) = 0.00393 K⁻¹; 0.0043 ≈ 1/234.5 is the coefficient referred to **0 °C**. Effect on the 70 mm² test: +0.19 K (Fig. 16). The model uses the published 0.0043 (switchable). |
| 3–4 | `a_i T_{i−1}^{j+1} + b_i T_i^{j+1} + c_i T_{i+1}^{j+1} − d_i = 0`, tri-diagonal matrix with `a_1 = c_tot = 0` | ✅ | The printed matrix shows `a_1` / `c_tot` in the corners (cyclic layout); with `a_1 = c_tot = 0` it is the ordinary tri-diagonal system. Solved with the Thomas algorithm (test: identical to dense LU to 1e-13). |

## 2. Conductor (material A)

| Eq. | Content | Verdict | Notes |
|---|---|---|---|
| 5–7 | First node (centre): `ρ_A S_1,A c_p,A (T₁^{j+1}−T₁^j)/Δt = I_i² r_i(T₁^j) − k_A (T₁^{j+1}−T₂^{j+1}) p₁/Δx_A`, `S_1,A = π(x₁+0.5Δx_A)²`, `p₁ = 2π(x₁+0.5Δx_A)` | ✅ | x₁ = 0 → half element of radius Δx/2 (finite-volume control volume). For uniform generation this centre stencil is exact (T₀ − T(Δx) = q_v Δx²/4k). |
| 8–10 | Generic node: `S_i,A = π[(x_i+0.5Δx)² − (x_i−0.5Δx)²]`, `p_{i∓1} = 2π(x_i ∓ 0.5Δx)` | ✅ | `p_{i−1}`/`p_{i+1}` are the perimeters of the inner/outer faces of the control volume, so `k p/Δx` is the face conductance per unit length [W/(m·K)]. Coefficients (10) follow exactly. |
| 11–13 | Boundary node conductor/insulation, two half elements (A and B) | ✅ | `S_i,A = π[x_i² − (x_i−0.5Δx_A)²]`, `S_i,B = π[(x_i+0.5Δx_B)² − x_i²]` – checked: the half-areas of all nodes sum exactly to π R_A², π(R_B²−R_A²), π(R_C²−R_B²). Typo only: `r_i(T^j_{,i})`. |
| – | `J_i = I_i/S_i`, `r_i = ρ_e/S_i,A`, `I_i = S_i,A J_i` | ⚠️ | Correct (`I_i² r_i = J² ρ_e S_i,A`, i.e. volumetric Joule heat). The paper does not say which **total** area defines J: with J = I/(πR_A²) the total loss is I²ρ_e/(πR_A²) = I²·ρ_e/70.88 mm², with the "effective cross-section" (Table 1) it is I²ρ_e/70 mm². Implemented: homogenised conductor region so that Σ I_i² r_i = I² ρ_e/S_eff (Table 1); option `joule_area='geometric'` (−0.31 K). |
| – | Conductor heat capacity `ρ_A S_i,A c_p,A` | ⚠️ | Density of the stranded conductor region not given. Table 1 gives the conductor mass m = 0.584 kg/m, used as ρ_A = m/(πR_A²) so that Σρ_A S_i,A = m (consistent with Eq. 1). |

## 3. Insulation (B) and jacket (C)

| Eq. | Content | Verdict | Notes |
|---|---|---|---|
| 14, 16 | Generic insulation node | ✅ | |
| 15 | `S_i,A = π[(x_i+0.5Δx_B)² − (x_i−0.5Δx_B)²]` | ❌ typo | Must be **S_i,B** (it is the insulation area; Eq. 14 and 16 use S_i,B). Implemented as S_i,B. |
| 17–19 | Boundary node insulation/jacket | ✅ | |
| 20–22 | Generic jacket node | ✅ | |
| 23–24, 27 | Last node: `… = k_C (T_{i−1}−T_i)/Δx_C p_{i−1} − h p_{i+1}(T_i^{j+1} − T_air) − εσ p_{i+1}[(T_i^j)⁴ − T_air⁴]`, `p_{i+1} = 2πR_C` | ✅ | Radiation lagged (explicit) in time, convection implicit, temperatures in K for radiation. First-order semi-implicit; with Δt = 10 s the difference to fully implicit radiation is 0.01 K (Fig. 16). |
| – | k at a face | ⚠️ | Not specified for temperature-dependent k. Implemented with k at the mean temperature of the two nodes, which keeps `a_{i+1} = c_i` → the scheme is exactly conservative (discrete energy balance closes to 1e-9 W/m). |

## 4. Surface heat transfer

| Eq. | Content (as published) | Verdict | Correct form |
|---|---|---|---|
| 25 | `h = (3.645/π) ρ_air^0.25 D^−0.25 (T − T_air)^0.25` | ❌ | IEEE 738-2012 Eq. (5a): `q_cn = 3.645 ρ_f^0.5 D^0.75 (T_s−T_a)^1.25` [W/m]. Dividing by `πD(T_s−T_a)`: **`h = (3.645/π) ρ_f^0.5 D^−0.25 (T_s−T_a)^0.25`**. The exponent of ρ is 0.5, not 0.25. With ρ ≈ 1.13–1.17 kg/m³ (H = 280 m) the printed formula gives h 3–4 % too low (70 mm² test: +0.33 K at the end). Both versions are available (`--convection paper|ieee738`); the corrected one is the default. |
| 26 | `ρ_air = (1.293 − 1.525·10⁻⁴H + 6.379·10⁻⁹H²) / (1 + 0.00367 (T_air+T)/2)` with "T_air (K) and T (K)" | ❌ units | The formula is IEEE 738-2012 Eq. (14a) and requires the **film temperature in °C** (0.00367 ≈ 1/272.5). Taken literally in kelvin it gives ρ ≈ 0.62 kg/m³ at 21 °C (instead of 1.20), i.e. h −28 %. Implemented in °C. The elevation H is not given in the paper; the paper cables are preset to the Terrassa lab, H = 280 m (ρ −3.2 %, h −1.6 %; vs sea level +0.18 K on the 70 mm² test). |
| – | ε = 0.85, σ | ✅ | σ = 5.670374419·10⁻⁸ W/(m²K⁴). |

## 5. Data (Tables 1–4) and internal consistency

| Item | Finding |
|---|---|
| Table 1, ρ = 1.85·10⁻⁸ Ω·m, S = 70 mm² | r₂₀ = 0.264 Ω/km – plausible (IEC 60228 class 2 limit 0.268 Ω/km). |
| Table 1, m = 0.584 kg/m | = 65.2 mm² of copper – plausible for a 70 mm² stranded conductor. |
| Table 3, m = 1.74 kg/m (150 mm²) | ❌ physically impossible for the conductor: 150 mm² of copper weigh 1.34 kg/m and even the full 15 mm circle of solid copper only 1.58 kg/m. Probably the mass of the complete cable. Used as published (flagged). |
| Table 3 materials / α | Not given. H07RN-F is a harmonised 450/750 V cable with **rubber (EPR) insulation and polychloroprene sheath**, not XLPE/PVC; the paper's XLPE/PVC curves and α = 0.0043 are used, as nothing else is given. |
| Densities of XLPE / PVC | Not given (needed in Eqs. 13–27). Assumed 920 and 1400 kg/m³; ±20 % changes the end temperature by ∓0.15 K. |
| Property curves (Figs. 2–3) | Only cover 20–75 °C. Digitized (tick-calibrated, < 0.3 % error) and held constant outside. Estimated effect (linear extrapolation instead): −0.3 % on the 90 °C ampacity, −1.4 % for a 105 °C PVC wire, −5 K on the short-circuit peak. The model warns when results leave the range by more than 5 K. |
| Fig. 10b Joule heating | ❌ inconsistent with Table 1: I²r(T) from Table 1 data is 3.79 W/m at 120 A/19 °C and 12.8 W/m at 212 A/≈37 °C; Fig. 10b shows ≈3.4 and ≈10.7 W/m (−10 % … −16 %). |
| Fig. 10b losses vs Fig. 9 temperatures | ❌ inconsistent with Eqs. 23–26: at the Fig. 9 surface temperatures, P_c + P_r from Eqs. 25–26 + radiation are 2.0 W/m (t = 1950 s) and 9.5 W/m (t = 8550 s); Fig. 10b shows 3.0 and 10.7 W/m. |
| Fig. 10a | 28 nodal elements = 9+9+9+1 nodes – consistent with "nine nodes for each material". |

## 6. Consequence: can Figs. 9–11 be reproduced?

* **Numerics are not the issue.** The paper's scheme (9 nodes per material, Δt = 10 s) differs
  from an independent 121-node Radau solution by at most 0.010 K at the conductor-insulation and
  insulation-jacket points and 0.022 K at the surface, for both tests. The scheme is second-order
  accurate in space and first-order in time; at these settings the time step dominates.
* **150 mm² cable (Fig. 11):** reproduced with the published data – mean error −0.4 K at the
  conductor-insulation and insulation-jacket points (RMS 0.45 / 0.39 K, mean relative error
  −1.4 %), jacket-air −1.0 K on average and −2.5 K at the end, so the surface temperature is not
  well reproduced. With the real copper mass (1.34 kg/m instead of the impossible 1.74 kg/m) the
  RMS error over all points falls from 0.73 to 0.43 K. (All numbers with H = 280 m, still air.)
* **70 mm² cable (Fig. 9):** **not reproduced** with the published data – the model is
  +3.3 K (mean) / +5.5 K (end) hotter, i.e. +27 % in temperature rise at the end. No formula
  correction explains this (all corrections together < 1 K, Fig. 16). What the data do show:
  * Fig. 10b has about 10 % less I²r than Table 1 gives (16 % less in the last step). Using this
    alone reduces the RMS error from 3.5 to 2.2 K.
  * With that I²r and an air speed of 0.1 m/s the RMS error is 0.85 K, and the same air speed is
    compatible with the 150 mm² test when its real copper mass is used (0.63 K); see §8.
  * Fig. 10b integrated over time implies an apparent heat capacity of 1.7× the model value at the
    end of the first step, falling to 1.1× at the end of the test. It is not constant, so it is not
    a property of the cable but another sign that Figs. 9 and 10b do not follow from Table 1.
  * A least-squares fit of multipliers reaches 0.40 K RMS with, for example, 2.3× the heat capacity
    and 1.35× h, or 2.1× and 1.07× on all losses with the lower I²r. **The fit is not unique**
    (`results/RESULTS.md` §2) and its factors must not be read as measured properties. (Earlier
    versions of this document wrongly presented the 2.3× as a requirement.)

  The likely explanation is that the published simulation used inputs different from Table 1. Which
  ones cannot be decided from the article alone: it needs the measured resistance and air speed.

## 7. Independent checks of the implementation

| Check | Result |
|---|---|
| Steady state, constant k, vs exact cylinder solution `ΔT = q/(2πk) ln(r₂/r₁)`, `q/(4πk_A)` | < 2 % of ΔT with 9 nodes, < 0.2 % with 40 nodes (2nd-order in space) |
| Discrete energy balance Σ C_i ΔT_i/Δt = ΣI²r − P_c − P_r | 5·10⁻¹⁰ W/m |
| Adiabatic short circuit vs IEC 60949 `I²t = K²S² ln((θf+β)/(θi+β))` | < 0.05 K (K = 226 recovered from σ_c = 3.45 MJ/(K·m³), β = 234.5 K) |
| Non-adiabatic short circuit (70 mm², 9.3 kA, 1 s, from 90 °C) | model 233.8 °C vs IEC 60949 non-adiabatic 233.9 °C with the model's own data and perfect contact (F = 1), 240.6 °C with the IEC constants (F = 0.7) |
| Steady-state ampacity at 90 °C | model 338 A vs IEC 60287 (same k) 354 A (70 mm²); 548 A vs 561 A (150 mm²) – IEC uses its empirical h = Z/De^g + E |
| Forced convection (optional extension) | K_angle(90°) = 1, K_angle(0°) = 0.388, q = max(q_c1, q_c2) reproduced; air speed 0 gives bit-identical results to the paper model; the reference solver agrees within 0.05 K at 0.2 m/s |
| Long transient → steady state | identical to 1e-3 K |
| Current steps that are not multiples of Δt | Joule energy of 4, 6 and 13 s pulses exact at Δt = 10 s (time steps are split at the breakpoints) |

### IEC constants used in these checks

The IEC standards are sold documents and their text was not available here. The constants were
checked in December 2026 against public sources that quote them:

| Quantity | Value used | Confirmed by |
|---|---|---|
| Free air, single cable: Z, E, g | 0.21, 3.94, 0.60 | [Cableizer](https://www.cableizer.com/documentation/inst_air/), quoting IEC 60287-2-1 Ed. 2 Table 2 |
| h = Z/De^g + E, T4 = 1/(π De h Δθs^¼), K_A | as implemented | [Cableizer h](https://www.cableizer.com/documentation/h_bs/), [T4](https://www.cableizer.com/documentation/T_4iii/), [K_A](https://www.cableizer.com/documentation/K_A/) |
| Thermal resistivity XLPE, EPR, PVC (≤ 3 kV) | 3.5, 3.5, 5.0 K·m/W | [Cableizer](https://www.cableizer.com/documentation/rho_i/), quoting IEC 60287-2-1 |
| Volumetric heat capacity XLPE, EPR, PVC | 2.4, 2.0, 1.7 MJ/(m³·K) | [Cableizer](https://www.cableizer.com/documentation/sigma_i/), quoting IEC 60853-2 |
| Copper: K, β, σ_c, ρ₂₀, α₂₀ | 226, 234.5 K, 3.45 MJ/(m³·K), 1.7241·10⁻⁸ Ω·m, 0.00393 K⁻¹ | [CED course E04-028](https://www.cedengineering.com/userfiles/Practical%20Power%20Cable%20Ampacity%20Analysis-R1.pdf), Cableizer |
| Non-adiabatic X, Y (Cu/XLPE) | 0.41, 0.12 | CED course E04-028 |
| **Non-adiabatic factor** | **ε = √(1 + X√(t/S) + Y t/S)** | CED course, [IECCalc](https://ieccalc.com/standards/iec-60949/) (clauses 5.1–5.2), [Cableizer](https://www.cableizer.com/documentation/epsilon_k/) |

> **Correction (December 2026).** The constants were right, but the non-adiabatic factor had been
> programmed **without the square root**. It gave 231.9 °C instead of 240.6 °C for the 1 s short
> circuit, and its close agreement with the model was a coincidence. The model itself does not use
> this formula, so no other result is affected.

The general form of the factor (C1 = 2464, C2 = 1.22, F = 0.7) reproduces the published X and Y of
five insulation types for copper and aluminium to two decimals, and IECCalc's worked example
(ε = 1.0134, 123.55 mm², 191.4 °C) is reproduced as well (`tests/test_iec.py`). C1 and C2 themselves
are confirmed only through that table.

## 8. Optional extension: indoor air movement (not in the paper)

The paper assumes still air (natural convection only, Eq. 25). For an indoor laboratory a slight
air movement from ventilation is plausible, so an optional forced-convection term from the same
standard the paper cites (IEEE Std 738-2012) is available:

```
q_c1 = K_angle [1.01 + 1.35 Re^0.52] k_f (Ts − Ta)        (3a)
q_c2 = K_angle 0.754 Re^0.6 k_f (Ts − Ta)                 (3b)
Re = D ρ_f V / μ_f ,  μ_f = 1.458·10⁻⁶ (T_film+273)^1.5 / (T_film+383.4)          (13a)
k_f = 2.424·10⁻² + 7.477·10⁻⁵ T_film − 4.407·10⁻⁹ T_film²                         (15a)
K_angle = 1.194 − cos φ + 0.194 cos 2φ + 0.368 sin 2φ                            (4a)
h = max(q_cn, q_c1, q_c2) / (π D (Ts − Ta))        (IEEE 738: use the largest)
```

With the published inputs a draught of about 0.18 m/s makes the 70 mm² test agree with the paper
(RMS 0.73 K instead of 3.5 K), while the 150 mm² test agrees best at 0 m/s. With the I²r of
Fig. 10b (70 mm²) and the real copper mass (150 mm²), about 0.1 m/s is compatible with both tests
(RMS 0.85 and 0.63 K). This is plausible but not proven (`results/RESULTS.md` §8, `fig19`).

## 9. Validity range of Eq. (25) for thin wires (wire database extension)

Eq. (25) is IEEE 738's natural-convection power law (Nu ∝ Ra^0.25), derived for overhead
conductors. Its validity was checked against the Churchill & Chu (1975) correlation for a
horizontal cylinder, Nu = {0.60 + 0.387 Ra^(1/6)/[1 + (0.559/Pr)^(9/16)]^(8/27)}², which is valid
for 10⁻⁵ ≤ Ra ≤ 10¹²:

| Outer diameter | Ra (ΔT = 10–100 K) | h, Eq. 25 / Churchill–Chu |
|---|---|---|
| 0.5 mm | 0.1–0.6 | 0.42–0.53 |
| 1 mm | 1–5 | 0.57–0.68 |
| 3 mm | 27–140 | 0.83–0.92 |
| 14.7 mm (paper, 70 mm² cable) | 3·10³–1.6·10⁴ | 1.09 |
| 24 mm (paper, 150 mm² cable) | 1.4·10⁴–7·10⁴ | 1.09–1.12 |

So Eq. 25 is adequate for the paper's cables, within about 10 % of Churchill–Chu, but not for
hook-up wires.

Measurements decide between the correlations for thin wires. For NASA's 25 single wires in still air
(20 to 26 AWG) the rms error is 3 K with Morgan (1975), 25 K with Churchill–Chu and 73 K with Eq. 25
([BUNDLES.md §8](BUNDLES.md)). The wire study therefore uses Morgan (`convection_model="morgan"`; until
December 2026 it used Churchill–Chu). For the paper's cables Morgan and Eq. 25 give the same ampacity
within 0.1 % (338.1 and 338.2 A; 548.3 and 548.5 A).
