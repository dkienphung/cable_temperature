"""Write matlab/reference/python_bundle_results.csv, used by matlab/run_tests.m to compare the MATLAB port with Python.

    PYTHONPATH=. python tools/bundle_matlab_reference.py
"""
import csv
import warnings
from pathlib import Path

from cable_thermal.bundle import WireBundle, cables_from_parts
from cable_thermal.bundle_study import nasa_wire

warnings.simplefilter("ignore")
w22, w16 = cables_from_parts([("3051", 1), ("3057", 1)], 30.0)
ratio = [15.0] * 3 + [2.0] * 16
rows = []


def add(case, s):
    rows.append([case] + [f"{v:.8f}" for v in (s.currents[0], s.T_conductor.max(), s.T_conductor.min(), s.T_envelope, s.p_conv, s.p_rad)])


add("7 x 3051 at 5 A", WireBundle.of(w22, 7).steady_state(5.0, 30.0))
add("19 x 3051 ampacity 105 degC", WireBundle.of(w22, 19).ampacity(105.0, ambient=30.0))
add("3 x 3057 at 15 A + 16 x 3051 at 2 A", WireBundle([w16] * 3 + [w22] * 16).steady_state(ratio, 30.0))
add("same with 1 m/s air speed", WireBundle([w16] * 3 + [w22] * 16, air_speed=1.0).steady_state(ratio, 30.0))
add("NASA 32 x 20 AWG vacuum 4.886 A 21.8 degC", WireBundle.of(nasa_wire("20 XL-ETFE"), 32, vacuum=True).steady_state(4.886, 21.8))
r = WireBundle.of(w22, 7).simulate([(6.0, 60.0), (0.0, 30.0)], 30.0, dt=3.0, tol=1e-9)
for k, name in ((20, "7 x 3051 transient 60 s at 6 A"), (-1, "then 30 s without current")):
    T = r.T_conductor[k]
    rows.append([name] + [f"{v:.8f}" for v in (r.currents[k, 0], T.max(), T.min(), 0.0, r.p_conv[k], r.p_rad[k])])
out = Path(__file__).parents[1] / "matlab/reference/python_bundle_results.csv"
with open(out, "w", newline="", encoding="utf-8") as f:
    csv.writer(f, lineterminator="\n").writerows([["case", "I_first_wire_A", "T_hottest_C", "T_coolest_C", "T_envelope_C", "p_conv_W_m", "p_rad_W_m"]] + rows)
print(out)
