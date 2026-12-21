"""First-order decay fits and the Arrhenius relation.

First order: y(t) = y0 exp(-k t), fitted as a straight line in ln y. Arrhenius:
k = A exp(-Ea / (R T)). Two temperatures fix Ea, but cannot test whether Arrhenius holds.
"""
from __future__ import annotations

import math

import numpy as np

R_GAS = 8.314462618  # J/(mol K)


def fit_first_order(t, y) -> dict[str, float]:
    """Least-squares fit of ln y = ln y0 - k t over points with y > 0.

    Returns k [1/time unit of t], its standard error, y0 and R^2 in log space.
    """
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = y > 0
    t, ly = t[m], np.log(y[m])
    A = np.c_[np.ones_like(t), -t]
    coef, *_ = np.linalg.lstsq(A, ly, rcond=None)
    resid = ly - A @ coef
    n = len(t)
    s2 = float(resid @ resid) / (n - 2)
    cov = s2 * np.linalg.inv(A.T @ A)
    r2 = 1 - float(resid @ resid) / float(((ly - ly.mean()) ** 2).sum())
    return {"k": float(coef[1]), "k_se": float(math.sqrt(cov[1, 1])), "y0": float(math.exp(coef[0])),
            "r2": r2, "n": n}


def activation_energy(k1: float, T1: float, k2: float, T2: float) -> float:
    """Ea [J/mol] from rate constants k1 at T1 and k2 at T2 (K)."""
    return R_GAS * math.log(k1 / k2) / (1 / T2 - 1 / T1)
