"""IEC 60287 / 60949 constants and formulas against published values (sources: docs/FORMULAS.md, section 7)."""
import numpy as np
import pytest

from cable_thermal import CABLE_70, CableThermalModel
from cable_thermal.iec import (IEC_FREE_AIR_SINGLE, iec60949_current, iec60949_factor, iec60949_final_temperature,
                               iec60949_K, iec60949_XY)

SIGMA_CU, SIGMA_AL = 3.45e6, 2.5e6
# insulation: sigma_i [J/(K m3)], rho_i [K m/W], then the published X, Y for copper and X, Y for aluminium
TABLE = {
    "PVC <= 3 kV": (1.7e6, 5.0, 0.29, 0.06, 0.40, 0.08),
    "PVC > 3 kV": (1.7e6, 6.0, 0.27, 0.05, 0.37, 0.07),
    "XLPE": (2.4e6, 3.5, 0.41, 0.12, 0.57, 0.16),
    "EPR <= 3 kV": (2.0e6, 3.5, 0.38, 0.10, 0.52, 0.14),
    "EPR > 3 kV": (2.0e6, 5.0, 0.32, 0.07, 0.44, 0.10),
}


@pytest.mark.parametrize("name", TABLE)
def test_general_formula_reproduces_the_published_X_Y_table(name):
    sigma_i, rho_i, *published = TABLE[name]
    got = [*iec60949_XY(SIGMA_CU, sigma_i, rho_i), *iec60949_XY(SIGMA_AL, sigma_i, rho_i)]
    assert np.allclose(got, published, atol=0.0051)


def test_non_adiabatic_factor_has_the_square_root():
    """Published example: copper / XLPE, 0.5 s, 121.91 mm2 -> factor 1.0134 (it was 1.027 without the root)."""
    assert iec60949_factor(0.5, 121.91) == pytest.approx(1.0134, abs=2e-4)
    assert iec60949_factor(0.0, 70.0) == 1.0


def test_adiabatic_example():
    """Same source: 25 kA, 0.5 s, 90 -> 250 °C needs 123.55 mm2; 150 mm2 reaches 191.4 °C and carries 30353 A."""
    assert iec60949_current(90.0, 250.0, 0.5, 123.55) == pytest.approx(25000, rel=1e-4)
    assert iec60949_current(90.0, 250.0, 0.5, 150.0) == pytest.approx(30353, abs=1)
    assert iec60949_final_temperature(25000.0, 0.5, 150.0, 90.0) == pytest.approx(191.4, abs=0.05)


@pytest.mark.parametrize("sigma, beta, rho20, K", [(3.45e6, 234.5, 1.7241e-8, 226), (2.5e6, 228.0, 2.8264e-8, 148),
                                                   (1.45e6, 230.0, 21.4e-8, 41), (3.8e6, 202.0, 13.8e-8, 78)])
def test_K_of_copper_aluminium_lead_steel(sigma, beta, rho20, K):
    assert iec60949_K(sigma, beta, rho20) == pytest.approx(K, abs=0.5)


def test_free_air_constants_of_a_single_cable():
    assert IEC_FREE_AIR_SINGLE == dict(Z=0.21, E=3.94, g=0.60)


def test_model_agrees_with_iec60949_for_the_same_assumptions():
    """1 s short circuit: same material data and perfect thermal contact (F = 1), as in the model."""
    c = CABLE_70
    sigma_c = c.conductor_mass * float(c.conductor_material.cp(75.0)) / c.effective_cross_section
    beta = 1 / c.alpha - c.T0
    K = iec60949_K(sigma_c, beta, c.resistivity_T0)
    I = iec60949_current(90.0, 250.0, 1.0, 70.0, K, beta)
    X, Y = iec60949_XY(sigma_c, float(c.insulation_material.rho_cp(90.0)), 1 / float(c.insulation_material.k(90.0)), F=1.0)
    expected = iec60949_final_temperature(I / iec60949_factor(1.0, 70.0, X, Y), 1.0, 70.0, 90.0, K, beta)
    r = CableThermalModel(c, nodes_per_material=(9, 30, 9)).simulate(((I, 1.0), (0.0, 0.1)), dt=0.002, T_init=90.0)
    assert r.T_center.max() == pytest.approx(expected, abs=1.0)
