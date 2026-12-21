import math
from pathlib import Path

import numpy as np
import pytest

from biophys import humidity as h

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
needs_data = pytest.mark.skipif(not (RAW / "humidity_sensor_lm.nb.html").exists(),
                                reason="run scripts/fetch_data.py first")


def test_equilibrium_approach_hand_check():
    # 20 + (80 - 20) exp(-30/30) = 20 + 60/e = 42.0728
    assert h.equilibrium_approach(30.0, 80.0, 20.0, 30.0) == pytest.approx(42.0728, abs=1e-3)
    assert h.equilibrium_approach(0.0, 80.0, 20.0, 30.0) == pytest.approx(80.0)


def test_fit_recovers_known_curve():
    t = np.arange(0, 151, 10.0)
    fit = h.fit_equilibrium_approach(t, h.equilibrium_approach(t, 45.0, 60.0, 25.0))
    assert fit["tau_min"] == pytest.approx(25.0, rel=1e-4)
    assert fit["RH_eq"] == pytest.approx(60.0, rel=1e-6)
    assert fit["fraction_remaining_90"] == pytest.approx(math.exp(-90 / 25), rel=1e-4)


def test_two_point_calibration_hand_check():
    # refs 30, 70; readings 20, 62: s = 42/40 = 1.05; a = 20 - 31.5 = -11.5; y = 41.0 -> (41+11.5)/1.05 = 50
    a, s = h.two_point_calibration((30.0, 70.0), (20.0, 62.0))
    assert s == pytest.approx(1.05)
    assert a == pytest.approx(-11.5)
    assert h.corrected(41.0, (30.0, 70.0), (20.0, 62.0)) == pytest.approx(50.0)
    assert h.corrected(20.0, (30.0, 70.0), (20.0, 62.0)) == pytest.approx(30.0)
    assert h.corrected(62.0, (30.0, 70.0), (20.0, 62.0)) == pytest.approx(70.0)


def test_uncertainty_matches_numeric_derivative():
    xr, yo = (30.0, 70.0), (20.0, 62.0)
    u = (0.3, 0.4)
    y = 41.0
    got = h.calibration_uncertainty(y, xr, yo, u, u_y=0.2)
    eps = 1e-6
    d1 = (h.corrected(y, xr, (yo[0] + eps, yo[1])) - h.corrected(y, xr, yo)) / eps
    d2 = (h.corrected(y, xr, (yo[0], yo[1] + eps)) - h.corrected(y, xr, yo)) / eps
    d0 = (h.corrected(y + eps, xr, yo) - h.corrected(y, xr, yo)) / eps
    want = math.sqrt((d1 * u[0]) ** 2 + (d2 * u[1]) ** 2 + (d0 * 0.2) ** 2)
    assert got["u_corrected"] == pytest.approx(float(want), rel=1e-4)
    # gain: sqrt(0.3^2 + 0.4^2)/40 = 0.5/40
    assert got["u_gain"] == pytest.approx(0.0125)


def test_bias_and_rmse_hand_check():
    # errors 2 and 4 against 10: mean 3, rmse sqrt((4 + 16)/2)
    r = h.bias_and_rmse([12.0, 14.0], 10.0)
    assert r["mean_error"] == pytest.approx(3.0)
    assert r["rmse"] == pytest.approx(math.sqrt(10.0))


@needs_data
def test_notebook_data_recovered():
    d = h.load_readings()
    assert len(d["t"]) == 16 and d["t"][-1] == 150
    assert d["NaCl"].tolist()[:3] == [47, 46, 53]
    assert d["subset"]["t"].tolist() == [90, 100, 110, 120, 130, 140, 150]
    # the notebook's printed observed means for n = 7
    assert d["subset"]["NaCl"].mean() == pytest.approx(60.14286, abs=1e-5)
    assert d["subset"]["MgCl2"].mean() == pytest.approx(17.14286, abs=1e-5)
    # subset equals rows 10-16 of the full table
    assert d["NaCl"][9:].tolist() == d["subset"]["NaCl"].tolist()


def test_gain_uncertainty_positive_when_refs_descend():
    u = h.calibration_uncertainty(40.0, (70.0, 30.0), (62.0, 20.0), (0.3, 0.4))
    assert u["u_gain"] == pytest.approx(0.0125)
