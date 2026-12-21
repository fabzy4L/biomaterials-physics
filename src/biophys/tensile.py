"""Uniaxial tensile analysis of MTS exports (gels pulled to failure at 1 mm/min).

Loader for data/raw/tensile_mts_*.xlsx plus the small calculations used on them. Sources:
ASTM D638 for the MTS method settings (secant modulus between two strain points), and
Treloar, The Physics of Rubber Elasticity (3rd ed., 1975) for G = E/3.
Validity: small strains (below about 0.1 here) on a gel that is incompressible
(Poisson ratio 0.5); the fit window and secant points are choices, not material limits.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from biophys.io import RAW

SPECIMENS = ["1_A", "1_B", "1_C", "2_A", "2_B", "2_C"]
GROUPS = {"1": "1 week after 24 h crosslinking", "2": "3 weeks after 24 h crosslinking"}


def load_mts(name: str) -> dict:
    """Read one MTS workbook: curve (displacement mm, force N) and the Test Report results.

    Sheet layout differs between files (the curve sheet is 'Sheet2' or 'Values', and the
    columns are offset), so the curve is the last two numeric columns of the sheet that is
    neither 'Test Report' nor 'Sheet3'. Force is exported in micro-newtons.
    """
    import openpyxl

    wb = openpyxl.load_workbook(RAW / f"tensile_mts_{name}.xlsx", data_only=True, read_only=True)
    res = {}
    for r in wb["Test Report"].iter_rows(min_row=35, max_row=70, values_only=True):
        if r[0] is not None:
            res[str(r[0]).strip()] = r[1]
    sheet = next(s for s in wb.sheetnames if s not in ("Test Report", "Sheet3"))
    rows = [(r[-2], r[-1]) for r in wb[sheet].iter_rows(values_only=True)
            if isinstance(r[-2], (int, float)) and isinstance(r[-1], (int, float))]
    a = np.array(rows, dtype=float)
    return {"disp_mm": a[:, 0], "force_N": a[:, 1] * 1e-6, "report": res}


def gauge_length(disp_at_peak_mm: float, strain_at_peak: float) -> float:
    """Gauge length L0 [mm] = displacement at maximum load / reported nominal strain at peak.

    Exact for engineering strain eps = dL / L0. The reported strain is rounded to 2-3
    digits, so L0 carries about 0.5/strain_in_percent relative error.
    """
    return disp_at_peak_mm / strain_at_peak


def uts_kpa(max_load_N: float, width_mm: float, thickness_mm: float) -> float:
    """Ultimate tensile strength [kPa] = maximum load / initial cross-section (engineering)."""
    return max_load_N / (width_mm * thickness_mm * 1e-6) / 1e3


def zero_and_smooth(force_N: np.ndarray, n_zero: int = 100, window: int = 51) -> np.ndarray:
    """Subtract the median of the first n_zero points, then apply a centred rolling median.

    The first n_zero points are taken as unloaded (loading start is not detectable in the
    noise, which is +-0.1 to 0.4 N against peak loads of 0.2 to 0.9 N).
    """
    f = np.asarray(force_N, float) - np.median(force_N[:n_zero])
    return pd.Series(f).rolling(window, center=True, min_periods=1).median().to_numpy()


def linear_modulus(strain: np.ndarray, stress_kpa: np.ndarray, lo: float = 0.02, hi: float = 0.08):
    """Young's modulus E [kPa] from a least-squares line (with intercept) of stress on strain in [lo, hi].

    Returns (E, intercept, r_squared, n_points).
    """
    m = (strain >= lo) & (strain <= hi)
    x, y = strain[m], stress_kpa[m]
    slope, icpt = np.polyfit(x, y, 1)
    ss_res = float(np.sum((y - (slope * x + icpt)) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return float(slope), float(icpt), 1 - ss_res / ss_tot, int(m.sum())


def secant_modulus(strain: np.ndarray, stress_kpa: np.ndarray, e1: float = 0.05, e2: float = 0.10) -> float:
    """Secant modulus [kPa] = (stress(e2) - stress(e1)) / (e2 - e1), stress interpolated.

    strain must be increasing (displacement is monotonic in these files).
    """
    s1, s2 = np.interp([e1, e2], strain, stress_kpa)
    return float((s2 - s1) / (e2 - e1))


def shear_modulus(E: float) -> float:
    """G = E / 3 for an incompressible isotropic solid (Poisson ratio 0.5); Treloar 1975."""
    return E / 3.0


def spline_fit(strain: np.ndarray, stress_kpa: np.ndarray, n_bins: int = 200):
    """Smoothing spline of stress on strain, smoothing chosen by generalised cross-validation.

    Source: Craven & Wahba, Numer. Math. 31:377 (1979) for GCV; scipy.interpolate.make_smoothing_spline
    (cubic, penalised second derivative). The raw points (thousands, closely spaced, repeated
    displacement values possible) are first averaged into n_bins equal-width strain bins so the
    abscissae are strictly increasing. Input should run from zero strain to the peak only.
    Returns the spline (callable, with .derivative()).
    """
    from scipy.interpolate import make_smoothing_spline

    edges = np.linspace(strain.min(), strain.max(), n_bins + 1)
    idx = np.clip(np.digitize(strain, edges) - 1, 0, n_bins - 1)
    xs, ys = [], []
    for b in range(n_bins):
        m = idx == b
        if m.any():
            xs.append(strain[m].mean())
            ys.append(stress_kpa[m].mean())
    return make_smoothing_spline(np.array(xs), np.array(ys), lam=None)


def spline_modulus(spline, lo: float = 0.02, hi: float = 0.08) -> float:
    """Mean slope [kPa] of the spline over [lo, hi]: (S(hi) - S(lo)) / (hi - lo)."""
    return float((spline(hi) - spline(lo)) / (hi - lo))
