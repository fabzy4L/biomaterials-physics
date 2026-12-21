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
