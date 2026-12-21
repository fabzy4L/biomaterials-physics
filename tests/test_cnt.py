import math

import numpy as np
import pytest

from biophys import alignment as al
from biophys import percolation as pc


def seg(p1, q1, p2, q2):
    return float(pc.segment_distance([p1], [q1], [p2], [q2])[0])


def test_segment_distance_hand_cases():
    assert seg((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)) == pytest.approx(1.0)            # parallel
    assert seg((-1, 0, 0), (1, 0, 0), (0, -1, 2), (0, 1, 2)) == pytest.approx(2.0)          # skew, crossing in projection
    assert seg((0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0)) == pytest.approx(1.0)            # collinear gap
    assert seg((0, 0, 0), (1, 0, 0), (2, 1, 0), (2, 2, 0)) == pytest.approx(math.sqrt(2))   # end to end
    assert seg((0, 0, 0), (2, 0, 0), (1, 0, 0), (1, 3, 0)) == pytest.approx(0.0)            # touching T


def test_vex_and_phi_c_hand():
    # l = 10, D = 1: pi/2*100 + 2*pi*10 + 4/3 pi
    assert pc.vex_isotropic(10, 1) == pytest.approx(math.pi * (50 + 20 + 4 / 3))
    assert pc.phi_c_slender(35.0) == pytest.approx(0.7 / 35.0)
    assert pc.phi_c_slender(10.0, 1.0) == pytest.approx(0.05)


def test_percolation_extremes():
    rng = np.random.default_rng(3)
    l, box = 9.0, 40.0
    assert not any(pc.spans(3, l, 1.0, box, rng) for _ in range(5))      # almost no rods
    assert all(pc.spans(2500, l, 1.0, box, rng) for _ in range(3))        # N <V_ex> >> 1


def test_crossing():
    assert pc.crossing([1.0, 2.0], [0.2, 0.8]) == pytest.approx(1.5)


def test_alignment_hand_numbers():
    L, D = 1e-6, 1e-8
    V = math.pi / 4 * D**2 * L
    a = al.alignment_parameter(1e-5, L, D, 2.0)
    assert a == pytest.approx(1e-5 * V * 4.0 / (2 * al.MU0 * al.K_B * 298.15))
    B = al.field_for_a(1.0, 1e-5, L, D)
    assert al.alignment_parameter(1e-5, L, D, B) == pytest.approx(1.0)
    # a scales as B^2
    assert al.alignment_parameter(1e-5, L, D, 4.0) == pytest.approx(4 * a)


def test_rotational_diffusion_and_time():
    L, D, eta = 1e-6, 1e-8, 1.0
    Dr = 3 * al.K_B * 298.15 * math.log(100) / (math.pi * eta * L**3)
    assert al.rotational_diffusion(L, D, eta) == pytest.approx(Dr)
    assert al.alignment_time(L, D, eta, 1.0) == pytest.approx(1 / (6 * Dr))
    assert al.alignment_time(L, D, eta, 10.0) == pytest.approx(1 / (60 * Dr))


def test_levitation_water():
    # mu0 rho g / |chi| = 1.2566e-6 * 1000 * 9.80665 / 9.035e-6 = 1364 T^2/m
    assert al.levitation_gradient() == pytest.approx(1364, rel=0.002)
