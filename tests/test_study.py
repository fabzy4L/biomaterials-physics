"""Checks for STUDY.md. Each test skips until its function is written."""
import pytest

from biophys import study

V1_WATER = 1.807e-5  # m^3/mol


def call(fn, *a, **kw):
    try:
        return fn(*a, **kw)
    except NotImplementedError:
        pytest.skip(f"{fn.__name__} not written yet")


def test_h1_neo_hookean():
    assert call(study.neo_hookean_stress, 4000.0, 1.5) == pytest.approx(4222.2, rel=1e-4)


def test_h1_neo_hookean_unstretched_is_zero():
    assert call(study.neo_hookean_stress, 4000.0, 1.0) == pytest.approx(0.0, abs=1e-9)


def test_h2_ideal_network_is_purely_entropic():
    assert call(study.energetic_fraction, 1 / 298.15, 298.15) == pytest.approx(0.0, abs=1e-12)


def test_h3_round_trip():
    phi = call(study.swelling_phi, 0.45, 2.0, V1_WATER)
    assert 0 < phi < 1
    assert call(study.flory_rehner_residual, phi, 0.45, 2.0, V1_WATER) == pytest.approx(0.0, abs=1e-9)


def test_h3_more_crosslinks_less_swelling():
    loose = call(study.swelling_phi, 0.45, 0.5, V1_WATER)
    tight = call(study.swelling_phi, 0.45, 50.0, V1_WATER)
    assert tight > loose


# B1-B3 (bioink)
R22, L22 = 0.205e-3, 12.7e-3


def test_b1_newtonian_centreline_is_twice_mean():
    from biophys import bioink as bk

    q = bk.flow_rate(1e5, 1.0, 1.0, R22, L22)
    u0 = call(study.powerlaw_velocity, 0.0, 1e5, 1.0, 1.0, R22, L22)
    assert u0 == pytest.approx(2 * bk.mean_velocity(q, R22), rel=1e-9)


def test_b1_profile_integrates_to_flow_rate():
    import numpy as np

    from biophys import bioink as bk

    r = np.linspace(0, R22, 4001)
    u = [call(study.powerlaw_velocity, x, 1.2e5, 15.0, 0.4, R22, L22) for x in r]
    q = np.trapezoid(2 * np.pi * r * np.array(u), r)
    assert q == pytest.approx(bk.flow_rate(1.2e5, 15.0, 0.4, R22, L22), rel=1e-4)


def test_b2_newtonian_half_wall_stress():
    from biophys import bioink as bk

    tw = bk.wall_shear_stress(1e5, R22, L22)
    frac = call(study.flow_fraction_above_stress, 0.5 * tw, 1e5, 1.0, 1.0, R22, L22)
    assert frac == pytest.approx(0.5625, rel=1e-6)


def test_b2_limits():
    from biophys import bioink as bk

    tw = bk.wall_shear_stress(1e5, R22, L22)
    assert call(study.flow_fraction_above_stress, 0.0, 1e5, 10.0, 0.4, R22, L22) == pytest.approx(1.0)
    assert call(study.flow_fraction_above_stress, tw, 1e5, 10.0, 0.4, R22, L22) == pytest.approx(0.0, abs=1e-12)


def test_b3_gel_front():
    assert call(study.gel_front_depth, 300.0, 1e-9, 420.0, 100.0) == pytest.approx(1.587e-3, rel=1e-3)


# C1-C2 (CNT)
def test_c1_isotropic_and_limits():
    assert call(study.order_parameter, 0.0) == pytest.approx(0.0, abs=1e-9)
    assert call(study.order_parameter, 1.0) == pytest.approx(0.14385, rel=1e-3)
    assert call(study.order_parameter, 50.0) == pytest.approx(0.96968, rel=1e-3)
    assert call(study.order_parameter, -50.0) == pytest.approx(-0.485, rel=1e-3)


def test_c2_excluded_volume():
    import math

    assert call(study.excluded_volume, 0.0, 1.0) == pytest.approx(4 * math.pi / 3, rel=1e-9)
    assert call(study.excluded_volume, 33.0, 1.0) == pytest.approx(1922.13, rel=1e-4)


# O1, W1
def test_o1_critical_thickness():
    assert call(study.critical_thickness, 2e-9, 0.2, 1e-2) == pytest.approx(2.828e-4, rel=1e-3)
    assert call(study.critical_thickness, 2e-9, 0.2, 1e-2, faces=2) == pytest.approx(5.657e-4, rel=1e-3)


def test_w1_ideal_saturated_nacl():
    # 6.15 mol/kg NaCl, two ions: x_water = 55.508 / (55.508 + 12.30)
    assert call(study.ideal_water_activity, 6.15, 2) == pytest.approx(0.8186, rel=1e-3)
