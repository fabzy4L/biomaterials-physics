"""Humidity-sensor calibration against saturated-salt fixed points.

The readings are an R notebook's printed output: Fabian's own Arduino/ESP32 humidity readout, run
over saturated NaCl and MgCl2 solutions at about 25 C, logged every 10 min for 150 min. A
collaborator took the readings; the notebook names the collaborator in its object names, and this
module does not repeat that name. The sensor model is not named in the notebook.
"""
from __future__ import annotations

import html
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

NOTEBOOK = Path(__file__).resolve().parents[2] / "data" / "raw" / "humidity_sensor_lm.nb.html"

# Reference RH of the saturated solutions at 25 C, percent.
# Greenspan 1977, J Res NBS 81A:89, as given in the plan: 75.29 (NaCl)
# and 32.78 (MgCl2). The paper itself could not be opened from this session, so these two numbers
# are taken from the plan and are not re-checked against the table. The notebook uses 32.79 for
# MgCl2. Valid at 25 C only; the temperature dependence was not verified and is not used.
REF_RH_25C = {"NaCl": 75.29, "MgCl2": 32.78}
REF_RH_NOTEBOOK = {"NaCl": 75.29, "MgCl2": 32.79}

# The logger reports whole percent RH. A rounding error uniform within +-0.5 has SD 1/sqrt(12).
QUANT_SD = 1.0 / math.sqrt(12.0)  # assumed: the data are integers, the true sensor resolution is unknown


def load_readings(path: Path = NOTEBOOK) -> dict:
    """Recover the printed data frames from the notebook HTML.

    R Notebook output embeds each printed data frame as one line of JSON that starts with
    {"columns":[ (a paged table). The full table (16 rows, 0-150 min) is the first such line whose
    column labels are dT.10.m., NaCl, MgCl; the 90-150 min subset (7 rows, row names 10-16) is the
    second. Returns {"t", "NaCl", "MgCl"} for the full table and the same keys under "subset".
    """
    tables = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith('{"columns":['):
            continue
        obj = json.loads(html.unescape(line))
        labels = [c["label"][0] for c in obj["columns"]]
        if labels in (["dT.10.m.", "NaCl", "MgCl"], ["", "dT.10.m.", "NaCl", "MgCl"]):
            tables.append(obj["data"])
    if len(tables) < 2:
        raise ValueError("expected the 16-row table and the 7-row subset in the notebook output")

    def cols(rows):
        return {"t": np.array([float(r["1"]) for r in rows]),
                "NaCl": np.array([float(r["2"]) for r in rows]),
                "MgCl2": np.array([float(r["3"]) for r in rows])}

    out = cols(tables[0])
    out["subset"] = cols(tables[1])
    return out


def load_notebook_literature(path: Path = NOTEBOOK) -> dict:
    """The literature RH table typed into the notebook (T in C, RH in percent), unverified.

    The notebook cites a semanticscholar PDF for it. Its NaCl and MgCl2 values at 25 C differ from
    Greenspan's, so it is reported for comparison only.
    """
    text = html.unescape(re.sub(r"<[^>]+>", "", path.read_text(encoding="utf-8", errors="replace")))
    out = {}
    for key, name in (("NaCl.lit.RH", "NaCl_RH"), ("NaCl.lit.T", "T"), ("MgCl.lit.RH", "MgCl2_RH")):
        m = re.search(re.escape(key) + r" <- c\(([^)]*)\)", text)
        out[name] = [float(v) for v in m.group(1).split(",")]
    return out


def equilibrium_approach(t, rh0, rh_eq, tau):
    """RH(t) = RH_eq + (RH_0 - RH_eq) exp(-t/tau).

    First-order relaxation of a sensor and its microenvironment to a new fixed RH: the standard
    solution of dRH/dt = (RH_eq - RH)/tau for one time constant. Assumed model form (the plan's
    choice), not a derived law and not taken from a source. Valid for t >= 0, tau > 0; it
    cannot describe an overshoot or a second time constant.
    """
    return rh_eq + (rh0 - rh_eq) * np.exp(-np.asarray(t, float) / tau)


def fit_equilibrium_approach(t, rh, sigma=None, p0=None) -> dict:
    """Least-squares fit of equilibrium_approach to (t, rh).

    sigma=None: parameter covariance scaled by the residual variance (relative weights).
    sigma given (percent RH, scalar or array): absolute weights, covariance not rescaled.
    Returns the parameters, 1-sigma standard errors, residuals and the fraction of the step
    remaining at 90 and 150 min from the fitted curve, exp(-t/tau).
    """
    t = np.asarray(t, float)
    rh = np.asarray(rh, float)
    if p0 is None:
        p0 = (rh[0], rh[-1], max(t[-1] / 5.0, 1.0))
    kw = {} if sigma is None else {"sigma": np.broadcast_to(sigma, rh.shape), "absolute_sigma": True}
    popt, pcov = curve_fit(equilibrium_approach, t, rh, p0=p0,
                           bounds=([-np.inf, -np.inf, 1e-6], [np.inf, np.inf, np.inf]), **kw)
    se = np.sqrt(np.diag(pcov))
    res = rh - equilibrium_approach(t, *popt)
    tau = float(popt[2])
    return {
        "RH_0": float(popt[0]), "RH_eq": float(popt[1]), "tau_min": tau,
        "se_RH_0": float(se[0]), "se_RH_eq": float(se[1]), "se_tau_min": float(se[2]),
        "rmse_fit": float(np.sqrt(np.mean(res ** 2))), "residuals": res.tolist(),
        "fraction_remaining_90": float(math.exp(-90.0 / tau)),
        "fraction_remaining_150": float(math.exp(-150.0 / tau)),
    }


def two_point_calibration(x_ref, y_obs):
    """Linear sensor model y = a + s x from two fixed points; returns (a, s).

    x_ref = (x1, x2) true RH, y_obs = (y1, y2) mean readings. s = (y2 - y1)/(x2 - x1),
    a = y1 - s x1. Standard two-point (gain and offset) calibration; exact at the two points,
    so it says nothing about linearity between or beyond them.
    """
    (x1, x2), (y1, y2) = x_ref, y_obs
    s = (y2 - y1) / (x2 - x1)
    return y1 - s * x1, s


def corrected(y, x_ref, y_obs):
    """Calibrated RH for a reading y: x = (y - a)/s = x1 + (y - y1)(x2 - x1)/(y2 - y1)."""
    a, s = two_point_calibration(x_ref, y_obs)
    return (np.asarray(y, float) - a) / s


def calibration_uncertainty(y, x_ref, y_obs, u_y_obs, u_y=0.0) -> dict:
    """First-order propagation of the uncertainty in the two mean readings (and in a new reading).

    The two means y1, y2 are independent with standard uncertainties u_y_obs; the reference RH is
    treated as exact (Greenspan's stated uncertainties were not retrieved). Uses the analytic
    partials of x = x1 + (y - y1)(x2 - x1)/(y2 - y1). Returns u of gain, offset and corrected RH.
    """
    (x1, x2), (y1, y2) = x_ref, y_obs
    u1, u2 = u_y_obs
    dx, dy = x2 - x1, y2 - y1
    s = dy / dx
    # gain s = dy/dx
    u_s = math.hypot(u1, u2) / abs(dx)
    # offset a = y1 - s x1 = (y1 x2 - y2 x1)/dx
    u_a = math.hypot(u1 * x2 / dx, u2 * x1 / dx)
    # corrected value
    dc_dy = dx / dy
    dc_dy1 = -dx / dy + (y - y1) * dx / dy ** 2
    dc_dy2 = -(y - y1) * dx / dy ** 2
    u_c = math.sqrt((dc_dy * u_y) ** 2 + (dc_dy1 * u1) ** 2 + (dc_dy2 * u2) ** 2)
    return {"gain": s, "u_gain": u_s, "offset": y1 - s * x1, "u_offset": u_a, "u_corrected": u_c}


def bias_and_rmse(obs, ref) -> dict:
    """Mean error (obs - ref) and root-mean-square error sqrt(mean((obs - ref)^2)), in % RH."""
    e = np.asarray(obs, float) - ref
    return {"mean_error": float(e.mean()), "rmse": float(np.sqrt(np.mean(e ** 2)))}
