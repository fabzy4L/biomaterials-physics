"""CNT percolation, I-V conductance and field alignment. Every number in ANALYSIS_cnt.md comes from
this script: docs/cnt_results.json and docs/figures/cnt_*.png.

    python scripts/fetch_data.py && python scripts/cnt_analysis.py
"""
from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from biophys import alignment as al
from biophys import percolation as pc
from biophys.io import RAW, _read_csv

OUT = "docs"
PPM = 25e-6                      # 25 ppm by mass SWCNT (Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802)
RHO_GEL = 1.0                    # g/cm3, assumed (water-like)
RHO_CNT = (1.3, 1.5)             # g/cm3, assumed range
ASPECT_HIPCO = (100.0, 1000.0)   # assumed range for individual HiPco tubes
NC_RANGE = (1.0, 3.0)            # N_c<V_ex> bracket used for phi_c ranges (assumed, see ANALYSIS_cnt.md)
D_CHI = (1e-6, 1e-4)             # SI volume susceptibility anisotropy of SWCNT, ASSUMED range (unverified)
ETA = (1.0, 10.0)                # Pa s, 4 % alginate before gelation, ASSUMED range
TUBE = {"D": (0.8e-9, 1.2e-9), "L": (100e-9, 1000e-9)}    # individual tubes, assumed
BUNDLE = {"D": (10e-9, 50e-9), "L": (0.5e-6, 2e-6)}       # bundles, assumed
T = 298.15


def vol_frac(rho_cnt: float) -> float:
    return (PPM / rho_cnt) / (PPM / rho_cnt + (1 - PPM) / RHO_GEL)


def geometry() -> dict:
    L = _read_csv("cnt_length.csv")["Length"].astype(float).to_numpy()
    D = _read_csv("cnt_diameter.csv")["Length"].astype(float).to_numpy()
    ratio = L / D.mean()
    return {"n_length": len(L), "n_diameter": len(D), "L_mean": float(L.mean()), "L_sd": float(L.std(ddof=1)),
            "D_mean": float(D.mean()), "D_sd": float(D.std(ddof=1)),
            "aspect_of_means": float(L.mean() / D.mean()),
            "aspect_dist_L_over_meanD": {"mean": float(ratio.mean()), "min": float(ratio.min()),
                                          "max": float(ratio.max())},
            "units": "unknown (nm or pixels); only the ratio is used"}


def mc_block() -> dict:
    nv = np.arange(0.6, 2.65, 0.2)
    runs = [("AR 33.6, box 70 D", 33.6, 70, 40), ("AR 33.6, box 105 D", 33.6, 105, 40),
            ("AR 100, box 220 D", 100.0, 220, 20)]
    out, curves = [], {}
    for name, A, box, trials in runs:
        n, p, _ = pc.percolation_curve(A, box, nv, trials, seed=7)
        nc = pc.crossing(n, p)
        out.append({"name": name, "aspect": A, "box_over_D": box, "trials": trials,
                    "rods_at_Nc_approx": round(nc / pc.vex_isotropic(A - 1, 1.0) * box**3),
                    "Nc_Vex_p50": nc, "phi_c_MC": pc.phi_c_exact(A, nc),
                    "phi_c_slender_0.7": pc.phi_c_slender(A)})
        curves[name] = (n.tolist(), p.tolist())
    return {"runs": out, "curves": curves}


def conductance_block() -> dict:
    x = pd.read_excel(RAW / "hydrogel_IV.xlsx", header=None)
    names = list(x.iloc[0, 1:6])
    V = x.iloc[1:, 0].astype(float).to_numpy()
    theirs = {"R": x.iloc[1, 10:15].astype(float).tolist(), "G": x.iloc[2, 10:15].astype(float).tolist()}
    res = {}
    for k, nm in enumerate(names):
        I = x.iloc[1:, 1 + k].astype(float).to_numpy()
        slope, icpt = np.polyfit(V, I, 1)
        w = np.abs(V) <= 1.0
        slope_lo = np.polyfit(V[w], I[w], 1)[0]
        r2 = 1 - ((I - (slope * V + icpt)) ** 2).sum() / ((I - I.mean()) ** 2).sum()
        res[nm] = {"G_fit_all_S": float(slope), "intercept_A": float(icpt), "R2": float(r2),
                   "G_fit_pm1V_S": float(slope_lo), "R_fit_ohm": float(1 / slope) if slope else None,
                   "G_Fabian_S": theirs["G"][k], "R_Fabian_ohm": theirs["R"][k],
                   "ratio_fit_over_Fabian": float(slope / theirs["G"][k]),
                   "I_at_5V_A": float(I[-1]), "I_over_V_at_5V": float(I[-1] / 5.0)}
    return res


def percolation_block(aspect_mean: float, nc_mc: float) -> dict:
    rows = {}
    for rho in RHO_CNT:
        phi = vol_frac(rho)
        rows[f"rho_{rho}"] = {"phi": phi}
    phi_lo, phi_hi = vol_frac(RHO_CNT[1]), vol_frac(RHO_CNT[0])
    cases = {"measured": aspect_mean, "HiPco_100": ASPECT_HIPCO[0], "HiPco_1000": ASPECT_HIPCO[1]}
    tab = {}
    for k, A in cases.items():
        phic_s = pc.phi_c_slender(A)
        phic_rng = (pc.phi_c_slender(A, NC_RANGE[0]), pc.phi_c_slender(A, NC_RANGE[1]))
        tab[k] = {"aspect": A, "phi_c_slender_0.7D_over_L": phic_s,
                  "phi_c_range_Nc_1_to_3": phic_rng,
                  "phi_c_MC_Nc": pc.phi_c_exact(A, nc_mc),
                  "phi_over_phi_c_slender": [phi_lo / phic_s, phi_hi / phic_s],
                  "phi_over_phi_c_range": [phi_lo / phic_rng[1], phi_hi / phic_rng[0]]}
    return {"phi_25ppm": {"low_rho1.5": phi_lo, "high_rho1.3": phi_hi}, "cases": tab}


def alignment_block() -> dict:
    res = {"assumed": {"d_chi_SI": D_CHI, "eta_Pa_s": ETA, "tube": TUBE, "bundle": BUNDLE, "T_K": T}}
    fields = {}
    for kind, g in (("tube", TUBE), ("bundle", BUNDLE)):
        Lm = math.sqrt(g["L"][0] * g["L"][1])
        Dm = math.sqrt(g["D"][0] * g["D"][1])
        row = {"L_geomean_m": Lm, "D_geomean_m": Dm}
        for a in (1.0, 10.0):
            row[f"B_for_a{int(a)}_T"] = {
                "d_chi_1e-4(strong)": al.field_for_a(a, D_CHI[1], Lm, Dm),
                "d_chi_1e-5": al.field_for_a(a, 1e-5, Lm, Dm),
                "d_chi_1e-6(weak)": al.field_for_a(a, D_CHI[0], Lm, Dm)}
        row["a_at_1T_d_chi_1e-5"] = al.alignment_parameter(1e-5, Lm, Dm, 1.0)
        row["a_at_10T_d_chi_1e-5"] = al.alignment_parameter(1e-5, Lm, Dm, 10.0)
        row["a_at_1T_range"] = [al.alignment_parameter(D_CHI[0], g["L"][0], g["D"][0], 1.0),
                                al.alignment_parameter(D_CHI[1], g["L"][1], g["D"][1], 1.0)]
        row["Dr_per_s_eta1"] = al.rotational_diffusion(Lm, Dm, 1.0)
        row["tau_rot_s"] = {f"eta_{e}": al.alignment_time(Lm, Dm, e, 1.0) for e in ETA}
        # time at a=10 (only meaningful if the field reaches that)
        row["tau_a10_s"] = {f"eta_{e}": al.alignment_time(Lm, Dm, e, 10.0) for e in ETA}
        row["tau_range_s_eta_1_to_10_at_a1"] = [al.alignment_time(g["L"][0], g["D"][0], ETA[0], 1.0),
                                                al.alignment_time(g["L"][1], g["D"][1], ETA[1], 1.0)]
        fields[kind] = row
    res["rods"] = fields
    need = al.levitation_gradient()
    res["levitation"] = {"chi_water": al.CHI_WATER, "B_dBdz_needed_T2_per_m": need,
                         "magnet_1T_over_1cm": 1.0 / 0.01, "magnet_1T_over_3cm": 1.0 / 0.03,
                         "ratio_1T_1cm_over_needed": (1.0 / 0.01) / need,
                         "ratio_1T_3cm_over_needed": (1.0 / 0.03) / need,
                         "B_needed_over_1cm_T": math.sqrt(need * 0.01),
                         "B_needed_over_3cm_T": math.sqrt(need * 0.03)}
    return res


def figures(mc: dict, geom: dict) -> None:
    fig, ax = plt.subplots(figsize=(6, 4))
    for name, (n, p) in mc["curves"].items():
        ax.plot(n, p, "o-", ms=3, label=name)
    ax.axvline(pc.NC_VEX_SLENDER, color="k", ls=":", label="1.4 (slender estimate)")
    ax.set_xlabel(r"$N\langle V_{ex}\rangle$"); ax.set_ylabel("spanning probability")
    ax.legend(fontsize=8); fig.tight_layout()
    fig.savefig(f"{OUT}/figures/cnt_percolation_mc.png", dpi=150); plt.close(fig)

    B = np.logspace(-1, 2, 100)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for kind, g, c in (("tube", TUBE, "C0"), ("bundle", BUNDLE, "C1")):
        Lm, Dm = math.sqrt(g["L"][0] * g["L"][1]), math.sqrt(g["D"][0] * g["D"][1])
        lo = [al.alignment_parameter(D_CHI[0], Lm, Dm, b) for b in B]
        hi = [al.alignment_parameter(D_CHI[1], Lm, Dm, b) for b in B]
        axs[0].fill_between(B, lo, hi, color=c, alpha=0.3, label=f"{kind}, d_chi 1e-6 to 1e-4 (assumed)")
    axs[0].axhline(1, color="k", ls=":"); axs[0].set_xscale("log"); axs[0].set_yscale("log")
    axs[0].set_xlabel("B [T]"); axs[0].set_ylabel("a = U/kT"); axs[0].legend(fontsize=7)
    Ls = np.logspace(-7, -5.5, 50)
    for D, c in ((1e-9, "C0"), (16e-9, "C1")):
        for eta, ls in ((1.0, "-"), (10.0, "--")):
            axs[1].plot(Ls * 1e9, [al.alignment_time(L_, D, eta, 1.0) for L_ in Ls], c, ls=ls,
                        label=f"D {D*1e9:.0f} nm, eta {eta:g} Pa s")
    axs[1].set_xscale("log"); axs[1].set_yscale("log")
    axs[1].set_xlabel("L [nm]"); axs[1].set_ylabel("1/(6 D_r) [s]"); axs[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{OUT}/figures/cnt_alignment.png", dpi=150); plt.close(fig)


def main() -> None:
    os.makedirs(f"{OUT}/figures", exist_ok=True)
    geom = geometry()
    mc = mc_block()
    nc33 = float(np.nanmean([r["Nc_Vex_p50"] for r in mc["runs"] if r["aspect"] < 50]))
    res = {"geometry": geom, "monte_carlo": {"runs": mc["runs"], "Nc_Vex_mean_AR33": nc33},
           "iv": conductance_block(), "percolation": percolation_block(geom["aspect_of_means"], nc33),
           "alignment": alignment_block(),
           "assumed": {"rho_cnt_g_cm3": RHO_CNT, "rho_gel_g_cm3": RHO_GEL, "ppm_mass": PPM * 1e6,
                       "aspect_hipco": ASPECT_HIPCO, "Nc_Vex_range": NC_RANGE}}
    with open(f"{OUT}/cnt_results.json", "w") as f:
        json.dump(res, f, indent=2)
    figures(mc, geom)
    print(json.dumps({k: res[k] for k in ("geometry", "monte_carlo", "percolation")}, indent=1)[:3500])


if __name__ == "__main__":
    main()
