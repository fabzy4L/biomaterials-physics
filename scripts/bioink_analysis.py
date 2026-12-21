"""Extrusion physics at the operating points of the 2020 printability study
(Alvarez-Primo co-author, doi:10.1016/j.matlet.2020.127382). Numbers for ANALYSIS_bioink.md
go to docs/bioink_results.json; figures to docs/figures/.

Reported in the paper: 7 % alginate - 4 % gelatin, 22 G needle (0.41 mm ID), 3 mm/s,
BioX (3 mL cartridge) at 100-130 kPa, BioAssembly Bot (30 mL) at 138-207 kPa, printed ring
thickness 2.06 +/- 0.27 mm, crosslinked 5 min in 420 mM CaCl2.

Not reported, so treated as ranges (marked ASSUMED): needle length, barrel bore and fill
height, filament height, ink density.
"""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from biophys import bioink as bk

# reported
R_NEEDLE = 0.41e-3 / 2
SPEED = 3e-3
P_BIOX = (100e3, 130e3)
P_BAB = (138e3, 207e3)
RING_W, RING_W_SD = 2.06e-3, 0.27e-3
# ASSUMED ranges
L_NEEDLES = (6.35e-3, 12.7e-3)             # 0.25 in and 0.5 in precision tips
BARRELS = {                                 # bore radius range, fill height range [m]
    "BioX 3 mL": ((4.0e-3, 5.5e-3), (0.02, 0.06)),
    "BAB 30 mL": ((9.5e-3, 12.0e-3), (0.04, 0.11)),
}
N_RANGE = (0.2, 1.0)                        # flow index: strongly shear-thinning to Newtonian
RHO = 1050.0
H_RANGE = (0.41e-3, RING_W)                 # filament height: from needle bore to round
OUT = "docs"


def main() -> None:
    res = {}

    # 1. Wall shear stress: rheology-free.
    tau = {}
    for name, (p0, p1) in (("BioX", P_BIOX), ("BAB", P_BAB)):
        for L in L_NEEDLES:
            tau[f"{name}, L = {L*1e3:.2f} mm"] = [bk.wall_shear_stress(p, R_NEEDLE, L) for p in (p0, p1)]
    res["wall_shear_stress_Pa"] = tau

    # 2. Can the barrel explain the extra 8-107 kPa on the BAB?
    worst = 0.0
    for n in np.linspace(*N_RANGE, 17):
        for L_n in L_NEEDLES:
            (rb0, rb1), (hb0, hb1) = BARRELS["BAB 30 mL"]
            r = bk.barrel_to_needle_ratio(n, R_NEEDLE, L_n, rb0, hb1)   # narrowest, tallest = worst case
            worst = max(worst, r)
    extra = (P_BAB[0] - P_BIOX[1], P_BAB[1] - P_BIOX[0])
    res["barrel_question"] = {
        "extra_pressure_on_BAB_kPa": [e / 1e3 for e in extra],
        "max_barrel_over_needle_dP": worst,
        "max_barrel_dP_at_207kPa_Pa": worst * P_BAB[1],
        "max_hydrostatic_head_Pa": bk.hydrostatic_head(RHO, BARRELS["BAB 30 mL"][1][1]),
    }

    # 3. What the printed ring implies.
    Qs = [bk.flow_from_filament(RING_W, SPEED, h) for h in H_RANGE]
    imp = {"Q_range_uL_s": [q * 1e9 for q in Qs]}
    rows = []
    for n in (0.3, 0.5, 0.7):
        for L in L_NEEDLES:
            for q in Qs:
                K = bk.implied_consistency(np.mean(P_BIOX), q, n, R_NEEDLE, L)
                rows.append({"n": n, "L_mm": L * 1e3, "Q_uL_s": q * 1e9, "K_Pa_s^n": K,
                             "wall_shear_rate_1_s": bk.wall_shear_rate(q, n, R_NEEDLE),
                             "residence_time_s": bk.residence_time(q, R_NEEDLE, L)})
    imp["rows"] = rows
    imp["K_range"] = [min(r["K_Pa_s^n"] for r in rows), max(r["K_Pa_s^n"] for r in rows)]
    imp["residence_time_range_s"] = [min(r["residence_time_s"] for r in rows),
                                     max(r["residence_time_s"] for r in rows)]
    imp["wall_shear_rate_range"] = [min(r["wall_shear_rate_1_s"] for r in rows),
                                    max(r["wall_shear_rate_1_s"] for r in rows)]
    res["ring_implies"] = imp

    os.makedirs(f"{OUT}/figures", exist_ok=True)
    with open(f"{OUT}/bioink_results.json", "w") as f:
        json.dump(res, f, indent=2)

    # figures
    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=140)
    p = np.linspace(50e3, 250e3, 100)
    for L, ls in zip(L_NEEDLES, ("-", "--")):
        ax.plot(p / 1e3, bk.wall_shear_stress(p, R_NEEDLE, L) / 1e3, "k" + ls, label=f"needle {L*1e3:.2f} mm")
    ax.axvspan(*(x / 1e3 for x in P_BIOX), color="#1f77b4", alpha=0.2, label="BioX (reported)")
    ax.axvspan(*(x / 1e3 for x in P_BAB), color="#ff7f0e", alpha=0.2, label="BAB (reported)")
    ax.set(xlabel="Extrusion pressure [kPa]", ylabel="Wall shear stress [kPa]",
           title="22 G needle: wall shear stress, any ink")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/bioink_wall_shear.png")

    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=140)
    ns = np.linspace(*N_RANGE, 50)
    for name, ((rb0, rb1), (hb0, hb1)) in BARRELS.items():
        for L_n, ls in zip(L_NEEDLES, ("-", "--")):
            ax.plot(ns, [bk.barrel_to_needle_ratio(n, R_NEEDLE, L_n, rb0, hb1) for n in ns], ls,
                    label=f"{name}, needle {L_n*1e3:.2f} mm (worst case)")
    ax.set(yscale="log", xlabel="Flow index n (1 = Newtonian)", ylabel="ΔP barrel / ΔP needle",
           title="Share of the pressure lost in the barrel")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(f"{OUT}/figures/bioink_barrel_ratio.png")

    print(json.dumps({k: (v if k != "ring_implies" else {kk: vv for kk, vv in v.items() if kk != "rows"})
                      for k, v in res.items()}, indent=1))


if __name__ == "__main__":
    main()
