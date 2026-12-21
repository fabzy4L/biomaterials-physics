"""Hydrogel network physics on Fabian's dissertation data. Every number in ANALYSIS_hydrogel.md
comes from this script: docs/hydrogel_results.json and docs/figures/*.png.

    python scripts/fetch_data.py && python scripts/hydrogel_analysis.py
"""
from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from biophys import io
from biophys.kinetics import activation_energy, fit_first_order
from biophys.network import N_A, chain_density, entropic_modulus, mesh_size

T_RHEO = 298.15          # K; rheometer temperature not recorded in the data, assumed room temperature
GROUP_ORDER = ["Control", "PF108", "SDS", "CTAB"]
FIT_FROM_DAY = 7         # first-order fits start once the 25 C samples begin to fall
OUT = "docs"


def rheology_block() -> dict:
    d = io.rheology()
    per_sample = []
    for (g, r), s in d.groupby(["group", "replicate"]):
        s = s.sort_values("freq")
        G_low = float(s["G_storage"].iloc[0])                           # lowest frequency, 0.5
        G_ref = float(np.interp(1.99, s["freq"], s["G_storage"]))       # the paper's reference point
        n = float(np.polyfit(np.log(s["freq"]), np.log(s["G_storage"]), 1)[0])
        tan_d = float((s["G_loss"] / s["G_storage"]).iloc[0])
        per_sample.append({"group": g, "replicate": int(r), "G_low_Pa": G_low, "G_1.99_Pa": G_ref,
                           "powerlaw_n": n, "tan_delta_low": tan_d})
    groups = {}
    for g in GROUP_ORDER:
        rows = [p for p in per_sample if p["group"] == g]
        G = np.array([p["G_low_Pa"] for p in rows])
        n = np.array([p["powerlaw_n"] for p in rows])
        Gm = float(G.mean())
        groups[g] = {
            "G_low_mean_Pa": Gm, "G_low_sd_Pa": float(G.std(ddof=1)),
            "powerlaw_n_mean": float(n.mean()), "powerlaw_n_sd": float(n.std(ddof=1)),
            "nu_affine_mol_m3": chain_density(Gm, T_RHEO, "affine") / N_A,
            "nu_phantom_mol_m3": chain_density(Gm, T_RHEO, "phantom", f=4) / N_A,
            "mesh_size_nm": mesh_size(Gm, T_RHEO) * 1e9,
        }
    return {"T_assumed_K": T_RHEO, "per_sample": per_sample, "groups": groups, "data": d}


def dma_block(rheo_groups: dict) -> dict:
    runs = {}
    for name in io.DMA_RUNS:
        d = io.dma(name).sort_values("T")
        win = d[(d["T"] >= 25) & (d["T"] <= 60)]
        slope = float(np.polyfit(win["T"], np.log(win["E_storage"]), 1)[0])     # d ln E'/dT, 1/K
        E25 = float(np.interp(25.0, d["T"], d["E_storage"]))
        E60 = float(np.interp(60.0, d["T"], d["E_storage"]))
        runs[name] = {
            "E25_MPa": E25 / 1e6, "E60_MPa": E60 / 1e6, "E60_over_E25": E60 / E25,
            "ideal_entropic_ratio": entropic_modulus(1.0, 298.15, 333.15),
            "dlnE_dT_per_K": slope,
            # 1 - T dlnE/dT: the energetic share of the force if the network stayed fixed.
            # Values above 1 mean the structure itself changed with temperature.
            "apparent_energetic_fraction": 1 - 298.15 * slope,
            "tan_delta_25": float(np.interp(25.0, d["T"], d["tan_delta"])),
            "tan_delta_60": float(np.interp(60.0, d["T"], d["tan_delta"])),
            "data": d,
        }
    spec = io.dma_specimens()
    L0, W0, H0 = io.DMA_MOLD_MM
    vol0 = L0 * W0 * H0
    vols = spec.groupby("sample")[["length", "width", "height"]].mean().prod(axis=1)
    G_control = rheo_groups["Control"]["G_low_mean_Pa"]
    E_rheo = 3 * G_control   # incompressible: E = 3G
    return {
        "runs": runs,
        "mold_volume_mm3": vol0,
        "specimen_volume_change_pct": {k: float((v / vol0 - 1) * 100) for k, v in vols.items()},
        "E_dma_over_3G_rheology": {k: r["E25_MPa"] * 1e6 / E_rheo for k, r in runs.items()},
    }


def longitudinal_block() -> dict:
    d = io.longitudinal()
    fits = {}
    for (T, s), g in d.groupby(["temp_C", "sample"]):
        g = g[g["day"] >= FIT_FROM_DAY]
        fits[f"{int(T)}C_{s}"] = fit_first_order(g["day"], g["ratio"])
    out = {"fit_from_day": FIT_FROM_DAY, "fits": fits, "data": d}
    for T in (25, -4):
        ks = np.array([v["k"] for k, v in fits.items() if k.startswith(f"{T}C_")])
        out[f"k_{T}C_mean_per_day"] = float(ks.mean())
        out[f"k_{T}C_sd_per_day"] = float(ks.std(ddof=1))
        out[f"half_life_{T}C_days"] = math.log(2) / float(ks.mean())
    k1, k2 = out["k_25C_mean_per_day"], out["k_-4C_mean_per_day"]
    T1, T2 = 298.15, 269.15
    Ea = activation_energy(k1, T1, k2, T2)
    rel = math.hypot(out["k_25C_sd_per_day"] / k1, out["k_-4C_sd_per_day"] / k2)
    out["Ea_kJ_mol"] = Ea / 1e3
    out["Ea_sd_kJ_mol"] = 8.314462618 * rel / (1 / T2 - 1 / T1) / 1e3
    return out


def figures(rh, dm, lg) -> None:
    os.makedirs(f"{OUT}/figures", exist_ok=True)
    colors = dict(zip(GROUP_ORDER, ["#444444", "#1f77b4", "#ff7f0e", "#2ca02c"]))

    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=140)
    d = rh["data"]
    for g in GROUP_ORDER:
        s = d[d["group"] == g].groupby("freq")["G_storage"].agg(["mean", "std"]).reset_index()
        ax.errorbar(s["freq"], s["mean"] / 1e3, yerr=s["std"] / 1e3, label=g, color=colors[g],
                    marker="o", ms=3, capsize=2, lw=1)
    ax.set(xscale="log", yscale="log", xlabel="Frequency (as exported)", ylabel="G′ [kPa]",
           title="Storage modulus of cast SWCNT–alginate gels (mean ± SD, n = 3)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/rheology_G_storage.png")

    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=140)
    Ts = np.linspace(25, 100, 50)
    ax.plot(Ts, entropic_modulus(1.0, 298.15, Ts + 273.15), "k--", label="ideal entropic network (E ∝ T)")
    for name, r in dm["runs"].items():
        dd = r["data"]
        E25 = r["E25_MPa"] * 1e6
        ax.plot(dd["T"], dd["E_storage"] / E25, label=f"{name} (E′₂₅ = {r['E25_MPa']:.0f} MPa)")
    ax.set(xlabel="Sample temperature [°C]", ylabel="E′ / E′(25 °C)",
           title="DMA, 1 Hz: measured vs entropic prediction")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/dma_vs_entropic.png")

    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=140)
    d = lg["data"]
    tt = np.linspace(FIT_FROM_DAY, 30, 50)
    for (T, c) in ((25, "#d62728"), (-4, "#1f77b4")):
        s = d[d["temp_C"] == T]
        ax.plot(s["day"], s["ratio"], "o", color=c, ms=3, alpha=0.6, label=f"{T} °C, samples 1A–1C")
        k = lg[f"k_{T}C_mean_per_day"]
        y0 = np.mean([v["y0"] for kk, v in lg["fits"].items() if kk.startswith(f"{T}C_")])
        ax.plot(tt, y0 * np.exp(-k * tt), "-", color=c, lw=1.2,
                label=f"first-order fit from day {FIT_FROM_DAY}, k = {k:.3f}/day")
    ax.set(xlabel="Day", ylabel="Ratio (exported as SR)", title="Scaffold stability in storage")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/longitudinal_kinetics.png")


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k != "data"}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def main() -> None:
    rh = rheology_block()
    dm = dma_block(rh["groups"])
    lg = longitudinal_block()
    figures(rh, dm, lg)
    res = {"source": "fabzy4L/DATA_ANALYTICS @ bab3b54 (data/manifest.json)",
           "rheology": strip(rh), "dma": strip(dm), "longitudinal": strip(lg)}
    os.makedirs(OUT, exist_ok=True)
    with open(f"{OUT}/hydrogel_results.json", "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps({"rheology_groups": res["rheology"]["groups"],
                      "dma": {k: {kk: vv for kk, vv in v.items()} for k, v in res["dma"]["runs"].items()},
                      "dma_vol": res["dma"]["specimen_volume_change_pct"],
                      "E_over_3G": res["dma"]["E_dma_over_3G_rheology"],
                      "long": {k: v for k, v in res["longitudinal"].items() if k != "fits"},
                      "fits_r2": {k: round(v["r2"], 3) for k, v in res["longitudinal"]["fits"].items()}},
                     indent=1))


if __name__ == "__main__":
    main()
