"""Steady 1D reaction-diffusion of oxygen in a cell-laden hydrogel slab, solved numerically.

Model: D C'' = rho(x) q_max C / (K_m + C)   (Michaelis-Menten uptake), x in [0, L].
  x = 0 is the open face at C = C0.
  x = L is either closed (no flux, 'one face open') or also held at C0 ('two faces open').

Units: C, C0, K_m [mol/m^3] (1 mol/m^3 = 1 mM); D [m^2/s]; rho [cells/m^3];
q_max [mol/cell/s]; lengths [m].

The solver is a finite-difference Newton iteration on a uniform grid, with the concentration
clipped at zero inside the rate term so an anoxic core is represented (C -> 0, rate -> 0).
No closed-form critical thickness is used anywhere; the critical thickness is found by
bisection on the numerical solution.

Michaelis-Menten uptake is the usual form for cellular oxygen consumption; the numerical
scheme is second-order central differences (any numerical-methods text).
Validity: steady state, one dimension (slab much wider than thick), uniform D, no convection,
no oxygen production, constant cell density unless a profile is passed. Parameter values are
NOT built into the solver; see PARAMS for the assumed ranges used by the analysis script.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

# Parameter ranges (low, central, high) used by scripts/oxygen_analysis.py. Entries marked
# SOURCED are checked against the cited paper's text; entries marked ASSUMED are typical orders of
# magnitude that I could not verify and must not be read as literature values.
_PMOL_PER_H = 1e-12 / 3600.0   # 1 pmol/h in mol/s
PARAMS = {
    # low and central ASSUMED; high SOURCED: D of O2 in water at 37 C ~3.1e-5 cm^2/s, used as the
    # model value in Orimi et al. 2025, doi:10.1002/bit.70095 (open full text, PMC12779220). That
    # paper reports "no significant difference between water and 2% Protanal" alginate; its alginate
    # D values are in figures, not text, so no gel value is taken from it.
    "D_O2_alginate_37C": (1.5e-9, 2.0e-9, 3.1e-9),   # m^2/s
    # ASSUMED (about 0.2 mM); no solubility value was found in an open full text.
    "C0_air_saturated_37C": (0.18, 0.20, 0.22),      # mol/m^3
    # SOURCED: OCR of human iPSC-derived cardiomyocytes in monolayer, 0.71 +/- 0.38 pmol/h/cell
    # (abstract), Sekine et al. 2014, doi:10.1016/j.bbrc.2014.09.018. Low/high = mean -/+ SD. It is a
    # measured OCR, used here as q_max; hiPSC-CM, not AC16.
    "q_max_cardiomyocyte": ((0.71 - 0.38) * _PMOL_PER_H, 0.71 * _PMOL_PER_H, (0.71 + 0.38) * _PMOL_PER_H),
    # ASSUMED. The same paper measured cardiac fibroblasts but the value is not in the abstract and
    # the full text is not open, so it was not read.
    "q_max_fibroblast": (1e-17, 3e-17, 1e-16),       # mol/cell/s
    # ASSUMED (about 1-10 uM). Orimi 2025 quotes ~0.44 mmHg for islets (secondary citation of
    # Avgoustiniatos and Colton 1997); that is islets, not used here.
    "K_m": (1e-3, 5e-3, 1e-2),                       # mol/m^3
}


def _rate(C, rho, q, Km):
    """Uptake rate and its derivative with respect to C; C is clipped at 0."""
    Cp = np.maximum(C, 0.0)
    r = rho * q * Cp / (Km + Cp)
    dr = np.where(C > 0, rho * q * Km / (Km + Cp) ** 2, 0.0)
    return r, dr


def solve_profile(L, D, C0, q, Km, rho, n=400, two_faces=False, tol=1e-10, max_iter=200):
    """Solve D C'' = rho q C/(Km + C) on [0, L] and return (x, C).

    rho is a number or a callable rho(x) [cells/m^3]. one face open: C(0)=C0, C'(L)=0.
    two_faces: C(0)=C(L)=C0. Newton with Levenberg-Marquardt damping when needed; raises RuntimeError if it fails.
    Source and validity: see module docstring (finite differences, second order in L/n).
    """
    x = np.linspace(0.0, L, n + 1)
    h = L / n
    rhov = rho(x) if callable(rho) else np.full_like(x, float(rho))
    C = np.full_like(x, C0)
    # unknown nodes: 1..n (one face open) or 1..n-1 (two faces open)
    last = n if not two_faces else n - 1
    idx = np.arange(1, last + 1)

    def residual(Cv):
        r, _ = _rate(Cv, rhov, q, Km)
        Cm = Cv[idx - 1]
        Cc = Cv[idx]
        Cp = Cv[np.minimum(idx + 1, n)]
        if not two_faces:
            Cp = np.where(idx == n, Cv[n - 1], Cp)  # ghost node mirrors n-1 (no flux)
        res = D * (Cm - 2 * Cc + Cp) / h**2 - r[idx]
        return res

    scale = D / h**2
    mu = 0.0  # Levenberg-Marquardt damping in units of D/h^2; stays 0 when plain Newton works
    for _ in range(max_iter * 5):
        res = residual(C)
        base = np.max(np.abs(res))
        if base < tol * (D * C0 / h**2 + np.max(rhov) * q):
            return x, C
        _, dr = _rate(C, rhov, q, Km)
        m = len(idx)
        while True:
            ab = np.zeros((3, m))
            ab[1] = -2 * D / h**2 - dr[idx] - mu * scale
            ab[0, 1:] = D / h**2
            ab[2, :-1] = D / h**2
            if not two_faces:
                ab[2, m - 2] = 2 * D / h**2  # last row: lower neighbour counted twice
            dC = solve_banded((1, 1), ab, -res)
            Ct = C.copy()
            Ct[idx] = np.maximum(C[idx] + dC, 0.0)
            if np.max(np.abs(residual(Ct))) < base:
                break
            mu = max(mu * 10, 1e-4)
            if mu > 1e8:
                raise RuntimeError("Newton iteration did not converge")
        C = Ct
        mu = mu / 10 if mu > 1e-4 else 0.0
    raise RuntimeError("Newton iteration did not converge")


def min_concentration(L, D, C0, q, Km, rho, two_faces=False, n=400):
    """Lowest O2 concentration in the slab [mol/m^3] (at the closed face, or the midplane)."""
    _, C = solve_profile(L, D, C0, q, Km, rho, n=n, two_faces=two_faces)
    return float(C.min())


def critical_thickness(threshold, D, C0, q, Km, rho, two_faces=False, L_max=0.05, n=400):
    """Largest slab thickness [m] at which the minimum O2 stays at or above `threshold` [mol/m^3].

    Bisection on the numerical solution (min C falls with L). Returns inf if the threshold is
    still met at L_max, and 0.0 if it is not met even for a very thin slab. For two_faces the
    thickness returned is the full thickness (both faces open).
    """
    if threshold >= C0:
        return 0.0
    if min_concentration(L_max, D, C0, q, Km, rho, two_faces, n) >= threshold:
        return float("inf")
    lo, hi = L_max * 1e-6, L_max
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if min_concentration(mid, D, C0, q, Km, rho, two_faces, n) >= threshold:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-9 * L_max:
            break
    return 0.5 * (lo + hi)


def surface_flux(x, C, D):
    """Uptake flux into the open face at x=0 [mol/m^2/s], second-order one-sided difference."""
    h = x[1] - x[0]
    return float(-D * (-3 * C[0] + 4 * C[1] - C[2]) / (2 * h))


def critical_density(threshold, L, D, C0, q, Km, two_faces=False, rho_lo=1e8, rho_hi=1e18, n=400):
    """Cell density [cells/m^3] at which the minimum O2 in a slab of thickness L reaches `threshold`.

    Bisection in log(rho) on the numerical solution. Returns inf if even rho_hi stays above the
    threshold, and rho_lo if it is already below at rho_lo. L is the full thickness.
    """
    def lowest(rho):
        return min_concentration(L, D, C0, q, Km, rho, two_faces, n)

    if lowest(rho_hi) >= threshold:
        return float("inf")
    if lowest(rho_lo) < threshold:
        return rho_lo
    a, b = np.log(rho_lo), np.log(rho_hi)
    for _ in range(60):
        mid = 0.5 * (a + b)
        if lowest(np.exp(mid)) >= threshold:
            a = mid
        else:
            b = mid
    return float(np.exp(0.5 * (a + b)))
