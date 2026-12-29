# Bundled wires: model, formulas and validation

The paper treats one cable in free air. In a real harness the wires lie next to each other, heat each
other and share one outer surface. This extension calculates the temperature of every wire in a bundle,
steady and transient, and the permissible currents. It is not part of the paper.

Results: [results/bundles/RESULTS_BUNDLES.md](../results/bundles/RESULTS_BUNDLES.md).
Code: `cable_thermal/bundle.py`; MATLAB: `matlab/bundle/`.

## 1. Use

```bash
python -m cable_thermal bundle --wires 3051:19
```

```bash
python -m cable_thermal bundle --wires 3057:3,3051:16 --current 15,2 --plot bundle.png
```

```python
from cable_thermal import WireBundle
from cable_thermal.bundle import cables_from_parts
b = WireBundle(cables_from_parts([("3057", 3), ("3051", 16)], ambient=30.0))
s = b.steady_state([15.0] * 3 + [2.0] * 16, 30.0)      # s.T_conductor, s.T_surface, s.joule, s.p_conv, s.p_rad
a = b.ampacity(105.0, [15.0] * 3 + [2.0] * 16, 30.0)   # largest currents in this ratio
r = b.simulate([(1.0, 600.0), (0.5, 600.0)], 30.0, currents=s.currents)   # load steps
```

## 2. Geometry

* **Positions.** Equal wires: hexagonal packing around the most compact centre. Different sizes: the first
  group of equal wires is the core; each further wire takes the free place closest to the middle of the core
  that touches two others. Your own positions can be given instead.
* **Neighbours.** Two wires exchange heat across the edge they share in the power diagram (the Voronoi
  diagram of circles). This divides the air between the wires without gaps or overlaps.
* **Envelope.** The convex envelope, like a string pulled around the bundle, with perimeter P_env and
  D_eq = P_env/π. For 32 wires D_eq is 6.30 wire diameters; NASA measured 6.29.

## 3. Heat balance

Every wire has an isothermal conductor and a mesh (r, θ) of finite volumes in insulation and jacket:

    ρ c_p ∂T/∂t = (1/r) ∂/∂r (k r ∂T/∂r) + (1/r²) ∂/∂θ (k ∂T/∂θ)

    m c_p dT_c/dt = I² r_20 [1 + α (T_c − 20)] − Σ (heat into the insulation)

The angular direction is needed because heat leaves a bundled wire only at some places of its
surface. The mesh is refined at the contacts.

**Between two wires**, per unit area at the distance y from the line of centres, with local gap g(y):

    |y| < b :   solid contact strip
    |y| > b :   h = 1/(g/k_air + 1/h_0) + 4 σ ε_12 T_m³,    1/ε_12 = 1/ε_1 + 1/ε_2 − 1

    g(y) = d − √(r_1² − y²) − √(r_2² − y²)

h_0 = 10⁵ W/(m²K) keeps the value finite at zero gap. In vacuum the k_air term is dropped. There is no
convection inside the bundle: the Rayleigh number in the voids is far below its onset.

**To the surroundings**, per piece of the envelope, s = depth of still air in the groove:

    q_conv = (T_s − T_air) / (s/k_air + 1/h)
    q_rad  = ε_eff σ (T_s⁴ − T_air⁴),     ε_eff = 1 / [1 + (P_env/P_exp)(1/ε − 1)]

P_exp is the wire surface that faces the outside. ε_eff is the standard result for a grey cavity: grooves
make a bundle look blacker.

**Convection** h is that of a cylinder of diameter D_eq, after Morgan (1975):

| Ra | C | n |
|---|---|---|
| 10⁻¹⁰ to 10⁻² | 0.675 | 0.058 |
| 10⁻² to 10² | 1.02 | 0.148 |
| 10² to 10⁴ | 0.850 | 0.188 |
| 10⁴ to 10⁷ | 0.480 | 0.250 |
| 10⁷ to 10¹² | 0.125 | 0.333 |

Nu = C Raⁿ. The constants were checked against the
[`ht` library](https://ht.readthedocs.io/en/latest/ht.conv_free_immersed.html). Moving air uses the
IEEE 738 formulas, as for single cables.

**Solution.** Implicit Euler in time, sparse direct solver, radiation linearised by Newton's method and all
properties updated until the temperatures change by less than 10⁻⁸ K (steady) or 10⁻⁶ K (transient).
The permissible current is found directly: all currents share one unknown factor.

## 4. The one fitted number

The half-width of the contact strip, b = 0.002 × wire radius (reduced radius for different sizes), was fitted
to 5 NASA runs in vacuum with 20 AWG wire. In vacuum the contact decides how heat gets out of the
centre. **In air it has practically no influence** (RESULTS_BUNDLES.md §7), because the heat crosses the
thin air wedges beside the contact. All results in air are therefore predictions.

## 5. Checks

| Check | Result |
|---|---|
| Bundle of one wire = single-cable model | within 0.02 K; permissible current within 0.05 % |
| Energy balance | better than 10⁻⁶ W/m, steady and transient |
| Length of the envelope, 1 to 37 wires | exact |
| Independent field solution on a square grid (`reference2d.py`) | hottest conductor +1.4 to +2.4 % of the rise (safe side) |
| Mesh refined about two times | permissible current changes by less than 0.5 % |
| **NASA, 32 wires in air, 12 runs** | mean +0.8 K, rms 6.4 K at rises of 4 to 244 K. One run is 20.1 K too hot (26 AWG at −45 °C); the other 11 have rms 2.9 K and are between 6.7 K too cold and 3.6 K too hot |
| NASA, single wires in air, 25 runs | mean −0.8 K, rms 3.2 K |
| NASA, 32 wires in vacuum, 10 runs not used for the fit | mean +8.7 K, rms 11.9 K (too hot, safe side) |
| IEC 60287, two touching / trefoil | factors 0.87–0.88 / 0.77–0.78; IEC 0.89–0.90 / 0.78–0.82 |
| IEC 60364-5-52, bunched cables, 2 to 16 | factors agree within 0.03 |
| SAE AS50881F, 7 / 19 / 37 wires | model 1 / 11 / 20 % above the standard |
| MATLAB port = Python | within 10⁻⁷ K |

The tests are in `tests/test_bundle.py`.

## 6. Limits

* **No jacket, sleeve, tape, conduit, tray or enclosure.** They make the wires hotter.
* The wires are parallel and straight, the bundle is long, horizontal and hangs freely in still air. No heat
  flows along the wires into connectors.
* Every wire keeps its place. Real bundles are random and looser; 5 to 20 % spacing changes the permissible
  current by −1 to +4 %.
* All-loaded bundles are the worst case. If only some wires carry current, give the currents of each group.
* In vacuum the results are too hot, by up to 20 K for thin wires. NASA found the same for single wires and
  explained it with insulation that lets part of the heat radiation through.
* No proximity or skin effect: correct for DC and for thin wires at 50/60 Hz, not for large AC cables that touch.
* For installations that fall under a standard (IEC 60364, NEC, SAE AS50881), use the standard. The
  model explains and checks; it does not replace it.

## 7. Sources

* **Measurements:** NASA/TM-2018-220114, [NTRS 20180007922](https://ntrs.nasa.gov/citations/20180007922).
  The 75 runs and the wire data are in `cable_thermal/data/bundle_tests_nasa.json`.
* **SAE AS50881F values:** quoted by Rickman & Iannello 2017,
  [NTRS 20170006077](https://ntrs.nasa.gov/citations/20170006077). The standard itself was not available.
* **Not used:** the 7 bundle runs in [NTRS 20160011474](https://ntrs.nasa.gov/citations/20160011474), because
  the paper gives neither the wire diameter nor the resistance.
* **IEC 60364-5-52, Table B.52.17:** the factors were taken from a web copy of the table, not from the standard.
  Please check them against the standard before you rely on them.
* **NEC 310.15(C)(1):** [Elliott Electric](https://elliottelectric.com/StaticPages/ElectricalReferences/ElectricalTables/Derate_Conductors.aspx).
  It counts from 3 conductors, so it is multiplied by the model's factor for 3.
* **IEC 60287 constants:** [Cableizer](https://www.cableizer.com/documentation/inst_air/).
* **Distributor tables:** [Standard Wire](https://standard-wire.com/resource/current-carying-capacity-of-copper-conductors/),
  [Multicable](https://www.multicable.com/resources/reference-data/current-carrying-capacity-of-copper-conductors/).
* **Convection:** V. T. Morgan, *Advances in Heat Transfer* 11 (1975) 199–264.

## 8. Convection formula for single wires

NASA's 25 single-wire runs in still air (20 to 26 AWG) show how good the convection formulas are for thin wires:

| Formula | mean error | rms error |
|---|---|---|
| **Morgan (1975)** | −0.8 K | 3.2 K |
| Churchill & Chu (1975) | +18.9 K | 25.2 K |
| Eq. 25 of the paper (corrected) | +58.4 K | 73.0 K |

The constants of Morgan were published in 1975 and not fitted to these runs. Since December 2026 the wire-database
study uses Morgan as well, which raised its ampacities by 1.6 to 8.8 % (median 6.7 %). The reproduction of the
paper keeps Eq. 25. For the paper's 70 and 150 mm² cables Morgan and Eq. 25 give the same ampacity within 0.1 %.
