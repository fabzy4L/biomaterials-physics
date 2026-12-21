import math

import pytest

from biophys import bioink as bk

R, L = 0.205e-3, 12.7e-3   # 22 G, 0.5 in


def test_newtonian_limit_is_hagen_poiseuille():
    mu, dP = 2.0, 1e5
    assert bk.flow_rate(dP, mu, 1.0, R, L) == pytest.approx(math.pi * R**4 * dP / (8 * mu * L), rel=1e-12)


def test_pressure_drop_inverts_flow_rate():
    q = bk.flow_rate(1.2e5, 15.0, 0.35, R, L)
    assert bk.pressure_drop(q, 15.0, 0.35, R, L) == pytest.approx(1.2e5, rel=1e-12)


def test_wall_shear_stress_hand_check():
    # 100 kPa * 0.205 mm / (2 * 12.7 mm) = 807.1 Pa
    assert bk.wall_shear_stress(1e5, R, L) == pytest.approx(807.09, rel=1e-4)


def test_newtonian_wall_shear_rate():
    q = 1e-9
    assert bk.wall_shear_rate(q, 1.0, R) == pytest.approx(4 * q / (math.pi * R**3), rel=1e-12)


def test_wall_stress_consistent_with_rheology():
    # tau_w from the force balance must equal K * (true wall shear rate)^n
    K, n, dP = 20.0, 0.4, 1.1e5
    q = bk.flow_rate(dP, K, n, R, L)
    assert K * bk.wall_shear_rate(q, n, R) ** n == pytest.approx(bk.wall_shear_stress(dP, R, L), rel=1e-12)


def test_barrel_ratio_matches_two_pressure_drops():
    K, n, q = 10.0, 0.5, 5e-9
    Rb, Lb = 10e-3, 0.08
    direct = bk.pressure_drop(q, K, n, Rb, Lb) / bk.pressure_drop(q, K, n, R, L)
    assert bk.barrel_to_needle_ratio(n, R, L, Rb, Lb) == pytest.approx(direct, rel=1e-12)


def test_filament_round_trip():
    q = bk.flow_from_filament(2.06e-3, 3e-3, 1.0e-3)
    assert bk.filament_width(q, 3e-3, 1.0e-3) == pytest.approx(2.06e-3, rel=1e-12)
