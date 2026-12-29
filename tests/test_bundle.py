"""Bundled wires: geometry, limits, conservation, independent field solution, NASA measurements, standards."""
import subprocess
import sys

import numpy as np
import pytest

from cable_thermal import CableThermalModel, WireBundle, get_cable
from cable_thermal.bundle import cables_from_parts, hexagonal_positions, pack_positions
from cable_thermal.bundle_study import SAE, nasa_tests, nasa_wire
from cable_thermal.heat_transfer import nusselt_morgan
from cable_thermal.reference2d import compare
from cable_thermal.wires import find_part

W22 = find_part("3051").to_cable(30.0)


def test_packing_and_envelope_are_exact():
    for n, polygon in ((1, 0), (2, 2), (3, 3), (7, 6), (19, 12), (37, 18)):
        b = WireBundle.of(W22, n)
        d = W22.outer_diameter
        assert b.perimeter == pytest.approx((np.pi + polygon) * d, rel=1e-9)
        assert sum(abs(q[2] - d) < 1e-9 for q in b.pairs) == {1: 0, 2: 1, 3: 3, 7: 12, 19: 42, 37: 90}[n]
    # NASA's 32-wire bundles: measured diameter / wire diameter
    w = nasa_tests()["wires"]["20 XL-ETFE"]
    b = WireBundle.of(nasa_wire("20 XL-ETFE"), 32)
    assert b.equivalent_diameter * 1e3 == pytest.approx(w["bundle_diameter_mm"], rel=0.01)


def test_mixed_sizes_touch_and_do_not_overlap():
    r = np.array([1.2] * 3 + [0.7] * 14 + [0.4] * 6)
    P = pack_positions(r)
    d = np.hypot(*(P[:, None] - P[None]).transpose(2, 0, 1)) - (r[:, None] + r[None])
    np.fill_diagonal(d, 1.0)
    assert d.min() > -1e-8
    assert np.all((np.abs(d) < 1e-8).sum(axis=1)[1:] >= 2)
    assert np.hypot(*P[:3].T).max() < 2 * 1.2                 # the first group stays in the middle
    c = np.sum(P * r[:, None] ** 2, axis=0)
    assert np.allclose(c, 0, atol=1e-9)
    with pytest.raises(ValueError, match="overlap"):
        WireBundle([W22] * 2, [[0, 0], [0.5 * W22.outer_diameter, 0]])


@pytest.mark.parametrize("cable,I", [(W22, 8.0), (get_cable("cable70"), 300.0)])
def test_one_wire_equals_the_single_cable_model(cable, I):
    single = CableThermalModel(cable, convection_model="morgan", nodes_per_material=(21, 21, 21))
    b = WireBundle.of(cable, 1)
    s = b.steady_state(I)
    T = single.steady_state(I)
    assert s.T_conductor[0] == pytest.approx(T[0], abs=0.05)
    assert s.T_surface[0] == pytest.approx(T[-1], abs=0.05)
    t_end = 60.0 if cable is W22 else 3600.0
    r, q = b.simulate([(I, t_end)], dt=t_end / 100), single.simulate(I, t_end=t_end, dt=t_end / 100)
    assert np.max(np.abs(r.T_conductor[:, 0] - q.T_center)) < 0.02 * (q.T_center[-1] - cable.ambient_temperature)


def test_energy_balance_and_symmetry():
    b = WireBundle.of(W22, 7)
    s = b.steady_state(5.0)
    assert s.joule == pytest.approx(s.p_conv + s.p_rad, rel=1e-8)
    i = s.hottest
    assert np.hypot(*b.P[i]) < 1e-9 and np.ptp(np.delete(s.T_conductor, i)) < 1e-4
    r = b.simulate([(5.0, 30.0), (0.0, 30.0)], dt=3.0, tol=1e-9)
    assert r.energy_balance_error() < 1e-6
    assert r.T_conductor.max() < s.T_conductor.max()


def test_transient_ends_in_the_steady_state():
    b = WireBundle.of(W22, 3)
    s = b.steady_state(6.0)
    r = b.simulate([(6.0, 4000.0)], dt=200.0)
    assert r.T_conductor[-1] == pytest.approx(s.T_conductor, abs=0.01)
    r = b.simulate([(6.0, 100.0)], dt=50.0, T_init=s.T)
    assert r.T_conductor[-1] == pytest.approx(s.T_conductor, abs=1e-3)


def test_ampacity_respects_every_limit():
    b = WireBundle(cables_from_parts([("3057", 3), ("3051", 8)], 30.0))
    ratio = np.array([5.0] * 3 + [1.0] * 8)
    s = b.ampacity(105.0, ratio, 30.0)
    assert s.T_conductor.max() == pytest.approx(105.0, abs=1e-6)
    assert s.currents / s.currents[-1] == pytest.approx(ratio)
    assert b.steady_state(s.currents, 30.0).T_conductor == pytest.approx(s.T_conductor, abs=1e-4)
    lim = np.array([105.0] * 3 + [70.0] * 8)                  # a lower limit of the small wires governs
    q = b.ampacity(lim, ratio, 30.0)
    assert np.max(q.T_conductor - lim) == pytest.approx(0.0, abs=1e-6) and q.currents[0] < s.currents[0]


def test_input_errors():
    b = WireBundle.of(W22, 3)
    with pytest.raises(ValueError, match="above the ambient"):
        b.ampacity(30.0, ambient=30.0)
    with pytest.raises(ValueError, match="3 currents expected"):
        b.steady_state([1.0, 2.0])
    with pytest.raises(ValueError, match="far too high"):
        b.steady_state(500.0)
    with pytest.raises(TypeError, match="unknown option"):
        WireBundle.of(W22, 3, contact=0.1)
    with pytest.raises(ValueError, match="convection_model"):
        WireBundle.of(W22, 3, convection_model="morgen")


@pytest.mark.parametrize("n,heat", [(3, "equal"), (7, "equal"), (7, "centre")])
def test_against_the_independent_field_solution(n, heat):
    grid, model = compare(n, heat, cells=(40, 60))
    assert model[0] == pytest.approx(grid[0], rel=0.03)
    if n > 3:
        assert model[1] == pytest.approx(grid[1], rel=0.08)


def test_mesh_independence():
    coarse = WireBundle.of(W22, 7).ampacity(105.0, ambient=30.0).currents[0]
    fine = WireBundle.of(W22, 7, radial_cells=(4, 8), radial_growth=1.6, angular_step=5.0, angular_growth=1.35,
                         gap_points=30).ampacity(105.0, ambient=30.0).currents[0]
    assert coarse == pytest.approx(fine, rel=0.005)


def _errors(kind, n, select):
    rows = [r for r in nasa_tests()[kind] if select(r)]
    return np.array([WireBundle.of(nasa_wire(r[1]), n, vacuum=r[2]).steady_state(r[4], r[3], tol=1e-5).T_conductor.max() - r[5]
                     for r in rows])


def test_nasa_single_wires_in_air():
    e = _errors("single_wire", 1, lambda r: not r[2])
    assert len(e) == 25 and np.sqrt(np.mean(e**2)) < 4.0 and abs(e.mean()) < 1.5


def test_nasa_bundles_of_32_wires():
    air = _errors("bundle_of_32", 32, lambda r: not r[2])
    assert len(air) == 12 and abs(air.mean()) < 2.0 and np.sqrt(np.mean(air**2)) < 7.5
    fitted = _errors("bundle_of_32", 32, lambda r: r[2] and r[1] == "20 XL-ETFE")
    assert len(fitted) == 5 and np.abs(fitted).max() < 2.0


def test_touching_cables_against_iec_60287():
    from cable_thermal.iec import iec60287_free_air
    c = get_cable("cable70").with_(elevation=0.0)
    k = float(c.insulation_material.k(75.0)), float(c.jacket_material.k(75.0))
    iec = [iec60287_free_air(c, 90.0, 30.0, *k, *z)["I"] for z in ((0.21, 3.94, 0.60), (0.29, 2.35, 0.50), (0.96, 1.25, 0.20))]
    I = [WireBundle.of(c, n).ampacity(90.0, ambient=30.0).currents[0] for n in (1, 2, 3)]
    assert I[1] / I[0] == pytest.approx(iec[1] / iec[0], abs=0.03)
    assert I[2] / I[0] == pytest.approx(iec[2] / iec[0], abs=0.03)
    assert np.all(np.abs(np.array(I) / iec - 1) < 0.06)


def test_aerospace_bundle_between_standard_and_nasa_model():
    w = nasa_wire("22 XL-ETFE", 0.93)
    for n in (7, 19):
        assert SAE[n][0] < WireBundle.of(w, n).ampacity(200.0, ambient=20.0).currents[0] < SAE[n][1]


def test_morgan_correlation_is_continuous():
    for Ra in (1e-2, 1e2, 1e4, 1e7):
        assert nusselt_morgan(Ra * 0.9999) == pytest.approx(float(nusselt_morgan(Ra * 1.0001)), rel=0.02)
    assert float(nusselt_morgan(7.0)) == pytest.approx(1.02 * 7.0**0.148)


def test_command_line():
    run = lambda *a: subprocess.run([sys.executable, "-m", "cable_thermal", "bundle", *a], capture_output=True, text=True, encoding="utf-8")
    r = run("--wires", "3057:1,3051:6", "--current", "10,2")
    assert r.returncode == 0 and "permissible currents" in r.stdout and "6 x 3051" in r.stdout
    for bad in (("--wires", "nothing:3"), ("--wires", "3051:0"), ("--wires", "3051:3", "--current", "1,2"), ("--wires", "3051:3", "--tmax", "20")):
        r = run(*bad)
        assert r.returncode != 0 and "error" in r.stderr and "Traceback" not in r.stderr, bad
