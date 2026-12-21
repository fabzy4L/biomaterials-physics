"""Humidity-sensor calibration from the notebook readings. Every number in ANALYSIS_humidity.md
comes from this script: docs/humidity_results.json and docs/figures/humidity_*.png.

    python scripts/fetch_data.py && python scripts/humidity_analysis.py
"""
from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from biophys import humidity as h

OUT = "docs"
SALTS = ("NaCl", "MgCl2")


def main() -> None:
    d = h.load_readings()
    sub = d["subset"]
    lit = h.load_notebook_literature()
    res: dict = {"n_readings": len(d["t"]), "interval_min": 10,
                 "resolution_assumed_sd": h.QUANT_SD,
                 "reference_rh_25C": h.REF_RH_25C, "notebook_reference_rh": h.REF_RH_NOTEBOOK}

    # 1. Notebook check, n = 7 (90-150 min)
    nb = {}
    for s in SALTS:
        obs = sub[s]
        ref_nb = h.REF_RH_NOTEBOOK[s]
        ref = h.REF_RH_25C[s]
        mean = float(obs.mean())
        sd = float(obs.std(ddof=1))
        # the notebook's RMSE(m, o) = sqrt(mean(m - o)^2): the square is outside the mean, so it
        # returns |mean error| and not a root-mean-square
        nb_rmse_vs_mean = abs(ref_nb - mean)
        nb_rmse_vs_all16 = abs(ref_nb - float(d[s].mean()))
        nb[s] = {"n": len(obs), "mean_observed": mean, "sd": sd, "sem": sd / math.sqrt(len(obs)),
                 "error_ref_minus_mean_notebook_ref": ref_nb - mean,
                 "notebook_style_RMSE_vs_mean": nb_rmse_vs_mean,
                 "notebook_style_RMSE_vs_all16": nb_rmse_vs_all16, "mean_all16": float(d[s].mean()),
                 "true_rmse_n7_notebook_ref": h.bias_and_rmse(obs, ref_nb)["rmse"],
                 "true_rmse_n7": h.bias_and_rmse(obs, ref)["rmse"],
                 "mean_error_obs_minus_ref": h.bias_and_rmse(obs, ref)["mean_error"]}
    res["notebook_check_n7"] = nb

    # 2. First-order approach fits, 0-150 min
    fits = {}
    for s in SALTS:
        f_res = h.fit_equilibrium_approach(d["t"], d[s])
        f_abs = h.fit_equilibrium_approach(d["t"], d[s], sigma=h.QUANT_SD)
        # same fit on 10-150 min, dropping the t = 0 reading
        f_10 = h.fit_equilibrium_approach(d["t"][1:], d[s][1:])
        dr = f_res["residuals"]
        # A time constant longer than the record by orders of magnitude means the data do not
        # follow an approach to a new level (MgCl2 starts at its final level): no usable tau.
        ident = f_res["tau_min"] < 1000.0
        if not ident:
            for f in (f_res, f_abs, f_10):
                for k in ("RH_eq", "tau_min", "se_RH_eq", "se_tau_min", "fraction_remaining_90",
                          "fraction_remaining_150"):
                    f[k] = None
        fits[s] = {"fit_residual_scaled": f_res, "fit_quantization_sigma": f_abs,
                   "fit_from_10min": f_10, "tau_identifiable": bool(ident),
                   "step_fitted": (f_res["RH_eq"] - f_res["RH_0"]) if ident else None,
                   "max_reading": float(d[s].max()), "time_of_max_min": float(d["t"][np.argmax(d[s])]),
                   "min_reading": float(d[s].min()),
                   "reading_at_0": float(d[s][0]), "reading_at_90": float(d[s][9]),
                   "reading_at_150": float(d[s][-1]),
                   "max_abs_residual": float(np.max(np.abs(dr)))}
    res["first_order_fits"] = fits

    # 3. Two-point calibration
    y_obs = tuple(float(sub[s].mean()) for s in SALTS)
    x_ref = tuple(h.REF_RH_25C[s] for s in SALTS)
    sem = [float(sub[s].std(ddof=1) / math.sqrt(len(sub[s]))) for s in SALTS]
    # standard uncertainty of each mean: SEM of the 7 readings and the rounding term, not reduced
    # by averaging (assumed: rounding is the same for all readings near one value)
    u_mean = [math.hypot(e, h.QUANT_SD) for e in sem]
    cal = h.calibration_uncertainty(y_obs[0], x_ref, y_obs, u_mean)
    after = {}
    for s, y in zip(SALTS, y_obs, strict=True):
        before_err = y - h.REF_RH_25C[s]
        c = float(h.corrected(y, x_ref, y_obs))
        u = h.calibration_uncertainty(y, x_ref, y_obs, u_mean, u_y=h.QUANT_SD)
        after[s] = {"mean_reading": y, "error_before": before_err, "corrected": c,
                    "error_after": c - h.REF_RH_25C[s], "u_corrected_incl_reading": u["u_corrected"]}
    # corrected uncertainty at a few mid-range readings for the reader
    mid = {}
    for y in (20.0, 30.0, 40.0, 50.0, 60.0):
        mid[str(int(y))] = {"corrected": float(h.corrected(y, x_ref, y_obs)),
                            "u_corrected": h.calibration_uncertainty(y, x_ref, y_obs, u_mean,
                                                                     u_y=h.QUANT_SD)["u_corrected"]}
    # Monte Carlo check of the propagation
    rng = np.random.default_rng(0)
    y1 = rng.normal(y_obs[0], u_mean[0], 200000)
    y2 = rng.normal(y_obs[1], u_mean[1], 200000)
    s_mc = (y2 - y1) / (x_ref[1] - x_ref[0])
    res["two_point_calibration"] = {
        "reading_means": dict(zip(SALTS, y_obs, strict=True)), "sem": dict(zip(SALTS, sem, strict=True)),
        "u_mean_used": dict(zip(SALTS, u_mean, strict=True)),
        "gain": cal["gain"], "u_gain": cal["u_gain"], "offset": cal["offset"], "u_offset": cal["u_offset"],
        "gain_mc_sd": float(s_mc.std()), "offset_mc_sd": float((y1 - s_mc * x_ref[0]).std()),
        "salts": after, "midrange": mid,
        "reading_span_for_gain_pct": float(y_obs[0] - y_obs[1]),
    }
    # reference sensitivity: notebook MgCl2 value 32.79 instead of 32.78
    x_alt = tuple(h.REF_RH_NOTEBOOK[s] for s in SALTS)
    a2, s2 = h.two_point_calibration(x_alt, y_obs)
    res["two_point_calibration"]["with_notebook_reference"] = {"gain": s2, "offset": a2}

    # 4. Notebook literature table vs Greenspan 25 C values
    i25 = lit["T"].index(25.0)
    res["notebook_literature_25C"] = {"NaCl": lit["NaCl_RH"][i25], "MgCl2": lit["MgCl2_RH"][i25],
                                      "diff_NaCl_vs_ref": lit["NaCl_RH"][i25] - h.REF_RH_25C["NaCl"],
                                      "diff_MgCl2_vs_ref": lit["MgCl2_RH"][i25] - h.REF_RH_25C["MgCl2"]}

    os.makedirs(f"{OUT}/figures", exist_ok=True)
    with open(f"{OUT}/humidity_results.json", "w") as fh:
        json.dump(res, fh, indent=2)

    # Figures
    tt = np.linspace(0, 150, 301)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, s in zip(axs, SALTS, strict=True):
        f = fits[s]["fit_residual_scaled"]
        ax.plot(d["t"], d[s], "o", ms=4, label="readings")
        if fits[s]["tau_identifiable"]:
            ax.plot(tt, h.equilibrium_approach(tt, f["RH_0"], f["RH_eq"], f["tau_min"]), "-",
                    label=f"first-order fit, tau = {f['tau_min']:.0f} min")
        ax.axhline(h.REF_RH_25C[s], ls="--", c="k", lw=0.8, label="reference, 25 C")
        ax.axvspan(90, 150, color="0.9", zorder=0)
        ax.set_xlabel("time (min)")
        ax.set_ylabel("RH reading (%)")
        ax.set_title(s)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/humidity_approach.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.5, 4))
    xs = np.linspace(0, 100, 101)
    a, g = cal["offset"], cal["gain"]
    ax.plot(xs, a + g * xs, "-", label=f"reading = {a:.1f} + {g:.4f} x")
    ax.plot(xs, xs, ":", c="k", label="ideal")
    for s, y in zip(SALTS, y_obs, strict=True):
        ax.errorbar(h.REF_RH_25C[s], y, yerr=u_mean[SALTS.index(s)], fmt="o", capsize=3, label=s)
    ax.set_xlabel("reference RH (%)")
    ax.set_ylabel("sensor reading (%)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/humidity_calibration.png", dpi=150)
    plt.close(fig)
    print(json.dumps({k: res[k] for k in ("notebook_check_n7", "two_point_calibration")}, indent=1)[:200])


if __name__ == "__main__":
    main()
