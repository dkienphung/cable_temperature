"""Regression tests for the defects found in the December 2026 audit."""
import json
import warnings

import numpy as np
import pytest

from cable_thermal import CABLE_70, CABLE_150, CableThermalModel, ModelOptions
from cable_thermal.__main__ import main
from cable_thermal.properties import constant_material
from cable_thermal.reference import ReferenceSolver, analytic_steady_state_constant_props


# ------------------------------------------------ current steps that are not multiples of dt
@pytest.mark.filterwarnings("ignore:current step")
@pytest.mark.parametrize("pulse", [4.0, 6.0, 13.0])
def test_pulse_energy_is_exact_when_not_aligned_with_dt(pulse):
    """The Joule energy delivered must not depend on how the pulse falls on the time grid
    (it used to be 0 for a 4 s pulse and 10/6 of the real value for a 6 s pulse at dt = 10 s)."""
    cable = CABLE_70.with_(alpha=0.0)                       # constant resistance -> exact energy
    r = CableThermalModel(cable).simulate(((2000.0, pulse), (0.0, 100.0 - pulse)), dt=10.0)
    energy = np.sum(r.joule[1:] * np.diff(r.t))
    assert np.isclose(energy, 2000.0**2 * cable.resistance_per_length(20.0) * pulse, rtol=1e-12)
    assert r.energy_balance_error() < 1e-8


@pytest.mark.filterwarnings("ignore:current step")
def test_misaligned_pulse_temperature_close_to_fine_solution():
    m = CableThermalModel(CABLE_70)
    steps = ((2000.0, 6.0), (0.0, 94.0))
    coarse, fine = m.simulate(steps, dt=10.0), m.simulate(steps, dt=0.05)
    end = lambda r: r.T_center[-1] - 19.0
    assert abs(end(coarse) / end(fine) - 1) < 0.05          # used to be about +60 %


def test_simulation_ends_exactly_at_t_end():
    m = CableThermalModel(CABLE_70)
    for t_end in (25.0, 26.0, 1234.0, 3.0):
        r = m.simulate(200.0, t_end=t_end)
        assert r.t[-1] == t_end
        assert r.energy_balance_error() < 1e-8


def test_step_ambient_changes_at_its_breakpoint_not_one_step_early():
    r = CableThermalModel(CABLE_70).simulate(0.0, ambient=((19.0, 100.0), (60.0, 100.0)), t_end=200.0)
    assert np.allclose(r.T[r.t <= 100.0], 19.0, atol=1e-9)
    assert r.T_jacket_air[r.t == 110.0][0] > 19.1


def test_unresolved_current_changes_are_reported():
    m = CableThermalModel(CABLE_70)
    with pytest.warns(UserWarning, match="shorter than the time step"):
        m.simulate(((2000.0, 4.0), (0.0, 96.0)), dt=10.0)
    with pytest.warns(UserWarning, match="changes within a time step"):
        m.simulate(lambda t: 2000.0 if t < 4 else 0.0, t_end=100.0, dt=10.0)
    with warnings.catch_warnings():                          # no false alarms on normal use
        warnings.simplefilter("error")
        m.simulate(CABLE_70.test_steps)
        CableThermalModel(CABLE_150).simulate(CABLE_150.test_steps)
        m.simulate(lambda t: 2000.0 if t < 1 else 100.0, t_end=5.0, dt=0.005)
        m.simulate(lambda t: 150 + 50 * np.sin(2 * np.pi * t / 86400), t_end=3600.0, dt=30.0)


# ------------------------------------------------ options
def test_unknown_or_invalid_options_are_rejected():
    with pytest.raises(TypeError, match="did you mean 'convection_model'"):
        CableThermalModel(CABLE_70, convection="paper")
    with pytest.raises(TypeError):
        CableThermalModel(CABLE_70, emisivity=0.1)
    for bad in (dict(convection_model="iee738"), dict(radiation="implicit"), dict(face_k="center"), dict(joule_area="eff")):
        with pytest.raises(ValueError):
            CableThermalModel(CABLE_70, **bad)


def test_models_do_not_share_or_modify_the_options_object():
    opt = ModelOptions()
    a = CableThermalModel(CABLE_70, opt)
    before = a.steady_state(200.0)[0]
    b = CableThermalModel(CABLE_70, opt, air_speed=1.0)
    assert opt.air_speed == 0.0 and a.opt.air_speed == 0.0 and b.opt.air_speed == 1.0
    assert a.steady_state(200.0)[0] == before


@pytest.mark.parametrize("cfg", [{"model": {"air_sped": 1.0}}, {"model": {}, "curent_steps": []}])
def test_misspelled_keys_in_a_scenario_file_are_rejected(tmp_path, cfg):
    p = tmp_path / "s.json"
    p.write_text(json.dumps({"cable": "cable70", "current_steps": [[100, 100]], **cfg}))
    with pytest.raises(SystemExit):
        main(["simulate", "--config", str(p)])


def test_example_scenario_runs(capsys):
    main(["simulate", "--config", "examples/overload.json"])
    assert "19800" in capsys.readouterr().out


# ------------------------------------------------ reference solver
def test_reference_solver_does_not_depend_on_the_output_grid():
    """The state handed to the next current step must be the state AT the breakpoint."""
    total = sum(s[1] for s in CABLE_150.test_steps)
    edges = np.cumsum([0.0] + [s[1] for s in CABLE_150.test_steps])
    coarse = np.linspace(0, total, 32)                       # does not contain the breakpoints
    s = ReferenceSolver(CABLE_150, n=(15, 15, 15))
    t1, T1 = s.simulate(CABLE_150.test_steps, t_eval=coarse)
    t2, T2 = s.simulate(CABLE_150.test_steps, t_eval=np.unique(np.concatenate([coarse, edges])))
    assert np.array_equal(t1, coarse)
    assert np.max(np.abs(T1 - T2[np.isin(t2, coarse)])) < 1e-5


# ------------------------------------------------ order of accuracy (stated in the documentation)
def _constant_cable():
    return CABLE_70.with_(alpha=0.0, conductor_material=constant_material("c", 8960, 390, 398),
                          insulation_material=constant_material("i", 920, 2000, 0.33),
                          jacket_material=constant_material("j", 1400, 1000, 0.14))


def test_second_order_in_space_first_order_in_time():
    c = _constant_cable()
    q = 200.0**2 * c.resistance_per_length(20.0)
    err = []
    for N in (5, 10, 20):
        T = CableThermalModel(c, nodes_per_material=(N,) * 3).steady_state(200.0)
        err.append(abs(T[N] - analytic_steady_state_constant_props(c, q, T[-1], 398, 0.33, 0.14)[1]))
    assert np.allclose(np.log2(np.array(err[:-1]) / err[1:]), 2.0, atol=0.1)
    end = lambda dt: CableThermalModel(c).simulate(200.0, t_end=1600.0, dt=dt).T_center[-1]
    ref = end(0.5)
    err = [abs(end(dt) - ref) for dt in (40.0, 20.0, 10.0)]
    assert np.allclose(np.log2(np.array(err[:-1]) / err[1:]), 1.0, atol=0.15)
