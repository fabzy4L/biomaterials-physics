import numpy as np
import pytest

from biophys.oxygen import critical_thickness, min_concentration, solve_profile, surface_flux

D, C0, Q = 2e-9, 0.2, 2e-16


def test_no_cells_gives_uniform_profile():
    _x, C = solve_profile(1e-3, D, C0, Q, 5e-3, 0.0)
    assert np.allclose(C, C0)


def test_first_order_limit_matches_cosh():
    # Km >> C: rate = (rho q / Km) C, so D C'' = k C and C = C0 cosh(m (L - x)) / cosh(m L),
    # m = sqrt(k/D). Hand check: rho q / Km = 4e-3 /s -> k = 4e-3 -> m = sqrt(4e-3/2e-9) = 1414.2 /m.
    Km = 1.0
    rho = 4e-3 * Km / Q  # so that k = 4e-3 /s exactly
    L = 2e-3
    m = np.sqrt(4e-3 / D)
    x, C = solve_profile(L, D, C0 * 1e-4, Q, Km, rho, n=800)  # C << Km keeps the rate first order
    exact = C0 * 1e-4 * np.cosh(m * (L - x)) / np.cosh(m * L)
    assert np.allclose(C, exact, rtol=2e-3, atol=0)
    assert m * L == pytest.approx(2.828, abs=1e-3)


def test_flux_equals_total_uptake():
    rho = 1e12
    x, C = solve_profile(1e-3, D, C0, Q, 5e-3, rho, n=800)
    uptake = np.trapezoid(rho * Q * C / (5e-3 + C), x)
    assert surface_flux(x, C, D) == pytest.approx(uptake, rel=5e-3)


def test_two_faces_equals_one_face_half_thickness():
    rho, Km = 5e11, 5e-3
    one = min_concentration(1e-3, D, C0, Q, Km, rho)
    two = min_concentration(2e-3, D, C0, Q, Km, rho, two_faces=True)
    assert one == pytest.approx(two, rel=1e-3)


def test_critical_thickness_falls_with_density_and_meets_threshold():
    thr = 0.01 * C0
    Lc = [critical_thickness(thr, D, C0, Q, 5e-3, rho) for rho in (1e11, 1e12, 1e13)]
    assert Lc[0] > Lc[1] > Lc[2]
    assert min_concentration(Lc[1], D, C0, Q, 5e-3, 1e12) == pytest.approx(thr, rel=5e-3)
    assert critical_thickness(thr, D, C0, Q, 5e-3, 0.0) == float("inf")


def test_anoxic_core_stays_nonnegative():
    _x, C = solve_profile(5e-3, D, C0, Q, 5e-3, 1e14)
    assert C.min() >= 0 and C.min() < 1e-6 * C0


def test_critical_density_inverts_critical_thickness():
    from biophys.oxygen import critical_density
    thr = 0.01 * C0
    L = critical_thickness(thr, D, C0, Q, 5e-3, 1e12)
    assert critical_density(thr, L, D, C0, Q, 5e-3) == pytest.approx(1e12, rel=1e-2)
