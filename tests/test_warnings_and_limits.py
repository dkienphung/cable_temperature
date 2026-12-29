"""Warnings for results outside the data range or above the rating, and plausibility of input data."""
import warnings

import pytest

from cable_thermal import CABLE_70, CABLE_150, CableThermalModel, TemperatureRangeWarning
from cable_thermal.__main__ import main
from cable_thermal.wires import RHO_CU_20, all_alpha_wires, find_part


def messages(fn):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fn()
    return [str(x.message) for x in w if issubclass(x.category, TemperatureRangeWarning)]


def test_no_warning_inside_the_data_range_and_rating():
    for c in (CABLE_70, CABLE_150):
        m = CableThermalModel(c)
        assert messages(lambda: m.simulate(c.test_steps)) == []
        assert messages(lambda: m.steady_state(200.0)) == []
        assert messages(lambda: m.ampacity(70.0)) == []


def test_property_range_warning_names_the_material_and_range():
    m = CableThermalModel(CABLE_70)
    msg, = messages(lambda: m.ampacity(90.0))               # at the rating, but beyond the 75 °C data
    assert "XLPE 20-75 °C" in msg and "PVC 20-75 °C" in msg and "rating" not in msg
    assert "XLPE" in messages(lambda: m.steady_state(100.0, ambient=-20.0))[0]


def test_steady_state_of_constant_property_wire_is_not_flagged():
    """PTFE is modelled with constant properties; copper c_p and k do not matter in steady state."""
    w = find_part("2840/7")
    m = CableThermalModel(w.to_cable(30.0), convection_model="churchill_chu")
    assert messages(lambda: m.ampacity(200.0, 30.0)) == []
    assert "copper" in messages(lambda: m.simulate(m.ampacity(150.0, 30.0), t_end=600.0, dt=1.0))[0]   # c_p matters here


def test_rating_warnings():
    m = CableThermalModel(CABLE_70)
    assert any("above the continuous rating of 90 °C" in s for s in messages(lambda: m.steady_state(1000.0)))
    assert any("above the continuous rating of 90 °C" in s for s in messages(lambda: m.ampacity(120.0)))
    sc = messages(lambda: m.simulate(((9270.0, 1.0), (0.0, 9.0)), dt=0.01, T_init=90.0))
    assert any("continuous rating of 90 °C for 10 s" in s and "short-circuit" not in s for s in sc)
    sc = messages(lambda: m.simulate(((9270.0, 1.5), (0.0, 1.0)), dt=0.01, T_init=90.0))
    assert any("short-circuit limit of 250 °C" in s for s in sc)


def test_peak_is_found_even_if_it_is_not_recorded():
    m = CableThermalModel(CABLE_70)
    r = None

    def run():
        nonlocal r
        r = m.simulate(((9270.0, 1.0), (0.0, 3000.0)), dt=1.0, T_init=60.0, record_every=3001)
    assert any("continuous rating" in s for s in messages(run))
    assert r.T_center.max() < 90.0


def test_database_wire_has_no_invented_short_circuit_limit():
    w = find_part("2636")                                    # 300 °C wire, i.e. above the 250 °C of XLPE
    assert w.to_cable().short_circuit_temperature is None


@pytest.mark.parametrize("T_max", [30.0, 25.0])
def test_ampacity_with_limit_at_or_below_ambient(T_max):
    with pytest.raises(ValueError, match="must be above the ambient temperature"):
        CableThermalModel(CABLE_70).ampacity(T_max, 30.0)
    with pytest.raises(SystemExit, match="must be above the ambient temperature"):
        main(["ampacity", "--tmax", str(T_max), "--ambient", "30"])
    with pytest.raises(SystemExit, match="must be above the ambient temperature"):
        main(["wire", "--part", "3051", "--tmax", str(T_max), "--ambient", "30"])


def test_command_line_shows_plain_warnings(capsys):
    main(["steady", "--current", "1000"])
    err = capsys.readouterr().err
    assert err.startswith("warning: ") and ".py" not in err and "continuous rating" in err


def test_no_wire_conducts_better_than_copper():
    for w in all_alpha_wires():
        assert w.r20 * w.metal_area > 0.97 * RHO_CU_20, w.part_number


@pytest.mark.parametrize("part, sheet, used", [("6830", 1.48, 1.738), ("6831", 0.99, 1.093)])
def test_implausible_datasheet_resistance_is_replaced_and_reported(part, sheet, used):
    w = find_part(part)
    assert w.raw["dcr_ohm_per_kft_20C"] == sheet              # the database keeps the datasheet value
    assert w.r20 * 304.8 == pytest.approx(used, abs=1e-3)
    assert "implausible" in w.r20_source and any(f"{sheet:g} ohm/kft" in n for n in w.notes)
