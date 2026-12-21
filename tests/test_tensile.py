from pathlib import Path

import numpy as np
import pytest

from biophys.tensile import (
    SPECIMENS,
    gauge_length,
    linear_modulus,
    load_mts,
    secant_modulus,
    shear_modulus,
    uts_kpa,
    zero_and_smooth,
)

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
needs_data = pytest.mark.skipif(not (RAW / "tensile_mts_1_A.xlsx").exists(),
                                reason="run scripts/fetch_data.py first")


def test_gauge_length_hand_example():
    # 3.8 mm displacement at a nominal strain of 0.2 -> 19 mm
    assert gauge_length(3.8, 0.2) == pytest.approx(19.0)


def test_uts_hand_example():
    # 0.5 N over 4 mm x 2.5 mm = 10 mm^2 = 1e-5 m^2 -> 50 kPa
    assert uts_kpa(0.5, 4.0, 2.5) == pytest.approx(50.0)


def test_linear_modulus_on_synthetic_line():
    eps = np.linspace(0, 0.2, 400)
    sigma = 12.0 * eps + 0.3          # kPa, E = 12 kPa
    E, icpt, r2, _ = linear_modulus(eps, sigma)
    assert E == pytest.approx(12.0) and icpt == pytest.approx(0.3) and r2 == pytest.approx(1.0)


def test_secant_modulus_on_quadratic():
    # sigma = 100 eps^2: (100*0.01 - 100*0.0025)/0.05 = 15 kPa
    eps = np.linspace(0, 0.2, 2001)
    assert secant_modulus(eps, 100 * eps**2) == pytest.approx(15.0, rel=1e-3)


def test_shear_modulus_is_a_third():
    assert shear_modulus(30.0) == pytest.approx(10.0)


def test_zero_and_smooth_removes_offset():
    f = np.full(500, 0.2)
    assert np.allclose(zero_and_smooth(f), 0.0)


@needs_data
def test_uts_reproduces_reported_values():
    for name in SPECIMENS:
        r = load_mts(name)["report"]
        got = uts_kpa(r["Maximum Load"], r["Width"], r["Thickness"])
        assert got == pytest.approx(r["Tensile Strength"], rel=0.02)


@needs_data
def test_gauge_length_near_19_mm():
    for name in SPECIMENS:
        m = load_mts(name)
        i = np.argmax(m["force_N"])
        L0 = gauge_length(m["disp_mm"][i], m["report"]["Nominal Strain at Peak"])
        assert 18.0 < L0 < 20.0


def test_spline_slope_recovers_line_with_noise():
    from biophys.tensile import spline_fit, spline_modulus

    rng = np.random.default_rng(1)
    eps = np.linspace(0, 0.3, 5000)
    sigma = 100.0 * eps + rng.normal(0, 10.0, eps.size)   # kPa; true slope 100
    E = spline_modulus(spline_fit(eps, sigma))
    assert E == pytest.approx(100.0, rel=0.1)
