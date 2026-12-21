"""Oxygen limits in cell-laden alginate constructs. Every number in ANALYSIS_oxygen.md comes from
this script: docs/oxygen_results.json and docs/figures/oxygen_*.png.

    python scripts/fetch_data.py && python scripts/oxygen_analysis.py

Parameter ranges are in biophys.oxygen.PARAMS: q_max for cardiomyocytes and the high D are sourced
(DOIs there); the rest are ASSUMED. Cell densities are in cells/mL here (1 mL = 1e-6 m^3).
"""
from __future__ import annotations

import json
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from biophys.io import _read_csv
from biophys.oxygen import PARAMS, critical_density, critical_thickness, min_concentration, solve_profile

ML = 1e-6                 # m^3 per mL
THRESH_FRAC = 0.01        # ASSUMED hypoxic threshold, fraction of C0 (5 % tried as sensitivity)
SEED_DENSITY = 2e5        # cells/mL, Alvarez-Primo et al. 2019
TISSUE_DENSITY = 1e8      # cells/mL, ASSUMED tissue-like
DISC_DIAMETER = 8e-3      # m
DISC_DEPTH = 1e-3         # m
FILAMENT_WIDTH = 2e-3     # m, printed filament (doi:10.1016/j.matlet.2020.127382)
LAYER = 20e-6             # m, ASSUMED thickness of a cells-on-top layer (about one cell diameter)
SEED_VOLUMES_ML = (0.1, 1.0)   # ASSUMED volumes of suspension seeded onto the disc

CENTRAL = {k: v[1] for k, v in PARAMS.items()}
LOW_SUPPLY = {  # pessimistic corner: poor supply, high demand
    "D": PARAMS["D_O2_alginate_37C"][0], "C0": PARAMS["C0_air_saturated_37C"][0],
    "Km": PARAMS["K_m"][2], "q_idx": 2}
HIGH_SUPPLY = {
    "D": PARAMS["D_O2_alginate_37C"][2], "C0": PARAMS["C0_air_saturated_37C"][2],
    "Km": PARAMS["K_m"][0], "q_idx": 0}


def pset(cell, which):
    """Parameter set (D, C0, q, Km) for 'cardiomyocyte'/'fibroblast' at 'central', 'low' or 'high' supply."""
    qk = "q_max_" + cell
    if which == "central":
        return CENTRAL["D_O2_alginate_37C"], CENTRAL["C0_air_saturated_37C"], CENTRAL[qk], CENTRAL["K_m"]
    c = LOW_SUPPLY if which == "low" else HIGH_SUPPLY
    return c["D"], c["C0"], PARAMS[qk][c["q_idx"]], c["Km"]


def fmt(v):
    return None if (isinstance(v, float) and math.isinf(v)) else float(v)


def viability():
    out = {}
    for name in ("cell_viability_1.csv", "cell_viability_2.csv"):
        d = _read_csv(name)
        d = d.dropna()
        live = d[d["group"].str.contains("Live")]
        out[name] = {g.replace(" Live Cells", ""): float(v) for g, v in zip(live["group"], live["percent"])}
    return out


def main() -> None:
    res = {"assumed": {"hypoxic_threshold_fraction_of_C0": THRESH_FRAC, "tissue_density_cells_per_mL": TISSUE_DENSITY,
                       "cells_on_top_layer_um": LAYER * 1e6, "seed_volumes_mL": list(SEED_VOLUMES_ML),
                       "params": {k: list(v) for k, v in PARAMS.items()}},
           "viability_live_percent": viability()}

    dens_mL = np.logspace(5, 9, 21)           # cells/mL
    crit = {}
    for cell in ("cardiomyocyte", "fibroblast"):
        crit[cell] = {}
        for which in ("low", "central", "high"):
            D, C0, q, Km = pset(cell, which)
            for faces, two in (("one_face", False), ("two_faces", True)):
                vals = [critical_thickness(THRESH_FRAC * C0, D, C0, q, Km, r * 1e6, two_faces=two) for r in dens_mL]
                crit[cell][f"{which}_{faces}"] = [fmt(v * 1e3) if not math.isinf(v) else None for v in vals]
    res["critical_thickness_mm"] = {"density_cells_per_mL": dens_mL.tolist(), **crit}

    ref = {}
    for cell in ("cardiomyocyte", "fibroblast"):
        ref[cell] = {}
        for which in ("low", "central", "high"):
            D, C0, q, Km = pset(cell, which)
            ref[cell][which] = {f"{r:.0e}_cells_per_mL": fmt(1e3 * critical_thickness(
                THRESH_FRAC * C0, D, C0, q, Km, r / ML)) for r in (SEED_DENSITY, TISSUE_DENSITY)}
    res["critical_thickness_one_face_mm_at_reference_densities"] = ref

    # Fabian's constructs
    cons = {}
    for cell in ("cardiomyocyte", "fibroblast"):
        cons[cell] = {}
        for which in ("low", "central", "high"):
            D, C0, q, Km = pset(cell, which)
            thr = THRESH_FRAC * C0
            r = {}
            for label, L, two in (("disc_1mm_one_face", DISC_DEPTH, False),
                                  ("filament_2mm_two_faces", FILAMENT_WIDTH, True)):
                cmin = min_concentration(L, D, C0, q, Km, SEED_DENSITY / ML, two_faces=two)
                r[label] = {
                    "min_O2_fraction_of_C0_at_2e5_per_mL_encapsulated": cmin / C0,
                    "critical_density_cells_per_mL": fmt(critical_density(thr, L, D, C0, q, Km, two_faces=two) * ML),
                    "min_O2_fraction_at_tissue_density": min_concentration(L, D, C0, q, Km, TISSUE_DENSITY / ML,
                                                                           two_faces=two) / C0,
                    "critical_density_5pct_threshold_cells_per_mL": fmt(
                        critical_density(0.05 * C0, L, D, C0, q, Km, two_faces=two) * ML),
                }
            # seeded on top: all cells in a surface layer, top at C0 (medium film neglected)
            area = math.pi * (DISC_DIAMETER / 2) ** 2
            top = {}
            for v in SEED_VOLUMES_ML:
                n_cells = SEED_DENSITY * v
                rho_layer = n_cells / (area * LAYER)

                def rho_fn(x, rho_layer=rho_layer):
                    return np.where(x <= LAYER, rho_layer, 0.0)
                top[f"seed_{v}_mL"] = {
                    "cells_per_disc": n_cells, "layer_density_cells_per_mL": rho_layer * ML,
                    "min_O2_fraction_of_C0": min_concentration(DISC_DEPTH, D, C0, q, Km, rho_fn) / C0}
            r["seeded_on_top"] = top
            cons[cell][which] = r
    res["constructs"] = cons

    with open("docs/oxygen_results.json", "w") as fh:
        json.dump(res, fh, indent=2)

    # Figure 1: profiles, 1 mm one face, cardiomyocyte, central params
    D, C0, q, Km = pset("cardiomyocyte", "central")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for r_mL in (2e5, 1e6, 5e6, 2e7, 1e8):
        x, C = solve_profile(1e-3, D, C0, q, Km, r_mL / ML)
        ax[0].plot(x * 1e3, C / C0, label=f"{r_mL:.0e} cells/mL")
        x, C = solve_profile(2e-3, D, C0, q, Km, r_mL / ML, two_faces=True)
        ax[1].plot(x * 1e3, C / C0, label=f"{r_mL:.0e} cells/mL")
    for a, t in zip(ax, ("1 mm, one face open (x = 1 mm closed)", "2 mm, both faces open")):
        a.axhline(THRESH_FRAC, color="k", ls=":", lw=1)
        a.set_xlabel("depth x (mm)")
        a.set_ylabel("C / C0")
        a.set_title(t, fontsize=10)
    ax[0].legend(fontsize=8)
    fig.suptitle("O2 profiles, cardiomyocyte-like uptake, central assumed parameters", fontsize=10)
    fig.tight_layout()
    fig.savefig("docs/figures/oxygen_profiles.png", dpi=150)
    plt.close(fig)

    # Figure 2: critical thickness vs density, band between low and high supply
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for cell, col in (("cardiomyocyte", "C0"), ("fibroblast", "C1")):
        lo = np.array([np.nan if v is None else v for v in crit[cell]["low_one_face"]])
        hi = np.array([np.nan if v is None else v for v in crit[cell]["high_one_face"]])
        ce = np.array([np.nan if v is None else v for v in crit[cell]["central_one_face"]])
        ax.fill_between(dens_mL, lo, hi, color=col, alpha=0.2)
        ax.plot(dens_mL, ce, color=col, label=f"{cell}, one face open")
    ax.set_xscale("log")
    ax.set_yscale("log")
    for L, t in ((1.0, "1 mm disc"), (2.0, "2 mm filament")):
        ax.axhline(L, color="k", ls="--", lw=0.8)
        ax.text(1.2e5, L * 1.05, t, fontsize=8)
    ax.axvline(SEED_DENSITY, color="gray", ls=":")
    ax.text(SEED_DENSITY * 1.1, 0.12, "2e5/mL", fontsize=8, rotation=90)
    ax.axvline(TISSUE_DENSITY, color="gray", ls=":")
    ax.text(TISSUE_DENSITY * 1.1, 0.12, "tissue (assumed)", fontsize=8, rotation=90)
    ax.set_xlabel("cell density (cells/mL)")
    ax.set_ylabel("critical thickness (mm)")
    ax.set_title("Thickness at which min O2 = 1 % of C0 (bands: assumed parameter ranges)", fontsize=9)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("docs/figures/oxygen_critical_thickness.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
