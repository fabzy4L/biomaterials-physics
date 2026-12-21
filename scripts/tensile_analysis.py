"""Tensile modulus of the SWCNT-alginate hydrogel specimens. Every tensile number in
ANALYSIS_hydrogel.md comes from this script: docs/tensile_results.json and
docs/figures/tensile_stress_strain.png.

    python scripts/fetch_data.py && python scripts/tensile_analysis.py
"""
from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from biophys.network import N_A, chain_density
from biophys.tensile import (
    SPECIMENS,
    gauge_length,
    linear_modulus,
    load_mts,
    secant_modulus,
    shear_modulus,
    spline_fit,
    spline_modulus,
    uts_kpa,
    zero_and_smooth,
)

T = 298.15        # K, assumed room temperature
# Cross-sections [mm] from Fabian's Tensile Data R.Rmd, as given in the plan. The MTS reports
# carry their own Width/Thickness; the two differ for 2_A and 2_C (see 'dims_plan' in the JSON).
DIMS_PLAN = {"1_A": (3.55, 2.92), "1_B": (3.890, 3.08), "1_C": (3.6, 3.05),
             "2_A": (3.6, 3.05), "2_B": (3.8, 3.34), "2_C": (3.6, 3.05)}
UTS_REPORTED = {"1_A": 66, "1_B": 78.6, "1_C": 70.5, "2_A": 48.8, "2_B": 39.1, "2_C": 22.1}


def main() -> None:
    with open("docs/hydrogel_results.json") as fh:
        rheo = json.load(fh)
    G_rheo = rheo["rheology"]["groups"]["Control"]["G_low_mean_Pa"]
    per, curves = [], {}
    for name in SPECIMENS:
        m = load_mts(name)
        rep = m["report"]
        w, t = rep["Width"], rep["Thickness"]            # used for stress: they reproduce the reported UTS
        i = int(np.argmax(m["force_N"]))
        L0 = gauge_length(m["disp_mm"][i], rep["Nominal Strain at Peak"])
        f = zero_and_smooth(m["force_N"])
        strain = m["disp_mm"] / L0
        stress = f / (w * t * 1e-6) / 1e3                # kPa
        E, icpt, r2, n = linear_modulus(strain, stress)
        E_sec = secant_modulus(strain, stress)
        raw_stress = (m["force_N"] - np.median(m["force_N"][:100])) / (w * t * 1e-6) / 1e3
        spl = spline_fit(strain[: i + 1], raw_stress[: i + 1])
        E_spl = spline_modulus(spl)
        G = shear_modulus(E)
        uts = uts_kpa(rep["Maximum Load"], w, t)
        uts_plan = uts_kpa(rep["Maximum Load"], *DIMS_PLAN[name])
        row = {
            "specimen": name, "group": name[0], "width_mm": w, "thickness_mm": t,
            "dims_plan_mm": list(DIMS_PLAN[name]),
            "L0_mm": L0, "disp_at_peak_mm": float(m["disp_mm"][i]),
            "strain_at_peak_reported": rep["Nominal Strain at Peak"],
            "max_load_N": rep["Maximum Load"],
            "UTS_reported_kPa": UTS_REPORTED[name], "UTS_file_dims_kPa": uts,
            "UTS_file_dims_error_pct": 100 * (uts / UTS_REPORTED[name] - 1),
            "UTS_plan_dims_kPa": uts_plan,
            "UTS_plan_dims_error_pct": 100 * (uts_plan / UTS_REPORTED[name] - 1),
            "force_zero_offset_N": float(np.median(m["force_N"][:100])),
            "E_linear_kPa": E, "E_fit_intercept_kPa": icpt, "E_fit_r2": r2, "E_fit_points": n,
            "E_secant_0.05_0.10_kPa": E_sec,
            "E_spline_kPa": E_spl, "G_from_spline_kPa": shear_modulus(E_spl),
            "G_from_E_kPa": G,
            "G_from_secant_kPa": shear_modulus(E_sec),
        }
        for tag, Gv in (("E", G), ("secant", shear_modulus(E_sec)), ("spline", shear_modulus(E_spl))):
            Gp = Gv * 1e3
            row[f"nu_affine_{tag}_mol_m3"] = chain_density(Gp, T, "affine") / N_A if Gp > 0 else None
            row[f"nu_phantom_{tag}_mol_m3"] = chain_density(Gp, T, "phantom", f=4) / N_A if Gp > 0 else None
        row["G_over_Grheo_E"] = G * 1e3 / G_rheo
        row["G_over_Grheo_spline"] = shear_modulus(E_spl) * 1e3 / G_rheo
        row["G_over_Grheo_secant"] = shear_modulus(E_sec) * 1e3 / G_rheo
        per.append(row)
        curves[name] = (strain[: i + 1], stress[: i + 1], spl)

    def stats(key, grp):
        v = np.array([r[key] for r in per if r["group"] == grp and r[key] is not None], float)
        return {"mean": float(v.mean()), "sd": float(v.std(ddof=1)) if len(v) > 1 else None, "n": len(v)}

    keys = ["E_linear_kPa", "E_secant_0.05_0.10_kPa", "G_from_E_kPa", "G_from_secant_kPa",
            "UTS_reported_kPa", "nu_affine_E_mol_m3", "nu_phantom_E_mol_m3",
            "nu_affine_secant_mol_m3", "nu_phantom_secant_mol_m3",
            "G_over_Grheo_E", "G_over_Grheo_secant",
            "E_spline_kPa", "G_from_spline_kPa", "nu_affine_spline_mol_m3",
            "nu_phantom_spline_mol_m3", "G_over_Grheo_spline"]
    groups = {g: {k: stats(k, g) for k in keys} for g in ("1", "2")}
    L0s = np.array([r["L0_mm"] for r in per])
    out = {
        "source": "fabzy4L/DATA_ANALYTICS @ bab3b54 (data/manifest.json), MTS exports tensile_mts_*.xlsx",
        "method": {
            "gauge_length": "L0 = displacement at maximum load / reported nominal strain at peak",
            "force_zero": "median of first 100 points subtracted",
            "smoothing": "centred rolling median, 51 points",
            "spline": "smoothing spline (GCV), raw zeroed stress to peak in 200 strain bins; E = mean slope 0.02-0.08",
            "E_fit": "least-squares line with intercept, stress vs strain, strain 0.02-0.08",
            "secant": "(stress(0.10) - stress(0.05)) / 0.05 on smoothed stress",
            "G": "E/3, incompressible", "T_assumed_K": T, "f_phantom": 4,
            "G_rheometer_Control_Pa": G_rheo,
        },
        "L0_mean_mm": float(L0s.mean()), "L0_sd_mm": float(L0s.std(ddof=1)),
        "per_specimen": per, "groups": groups,
    }
    with open("docs/tensile_results.json", "w") as fh:
        json.dump(out, fh, indent=2)

    fig, ax = plt.subplots(figsize=(6, 4))
    col = {"1": "tab:blue", "2": "tab:red"}
    lab = {"1": "1 week", "2": "3 weeks"}
    seen = set()
    for name, (e, s, spl) in curves.items():
        g = name[0]
        ax.plot(e, s, color=col[g], lw=0.8, alpha=0.5, label=lab[g] if g not in seen else None)
        ee = np.linspace(e.min(), e.max(), 300)
        ax.plot(ee, spl(ee), color=col[g], lw=2, ls="--", label="spline" if not seen else None)
        seen.add(g)
    ax.axvspan(0.02, 0.08, color="grey", alpha=0.15, label="E fit window")
    ax.set_xlabel("engineering strain"); ax.set_ylabel("stress (kPa)")
    ax.legend(); fig.tight_layout()
    fig.savefig("docs/figures/tensile_stress_strain.png", dpi=150)

    for r in per:
        print(r["specimen"], f"L0={r['L0_mm']:.2f}", f"UTS={r['UTS_file_dims_kPa']:.1f}/{r['UTS_reported_kPa']}",
              f"E={r['E_linear_kPa']:.1f} (r2 {r['E_fit_r2']:.2f})", f"Esec={r['E_secant_0.05_0.10_kPa']:.1f}", f"Espl={r['E_spline_kPa']:.1f}")


if __name__ == "__main__":
    main()
