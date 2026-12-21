"""Pore analysis of Fabian's PF108-alginate SWCNT gel SEM frames, and electron ranges.

Reads data/sem/PF108-*.tif with their S-4800 sidecars, writes docs/micrograph_results.json and
docs/figures/micrograph_*.png. Images are git-ignored (see data/sem_manifest.json).

Reference value from the plan: mean pore diameter of PF108 gels by ImageJ in the 2019 paper,
241.36 um (taken from the plan text; I did not re-read the paper's table here).
ASSUMED (not measured): coating thickness range, Au:Pd ratio, dried alginate density.
"""
from __future__ import annotations

import glob
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from skimage import segmentation

from biophys import micrograph as mg
from biophys import sem

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEMDIR = os.path.join(ROOT, "data", "sem")
FIG = os.path.join(ROOT, "docs", "figures")
PAPER_PF108_UM = 241.36
SIGMA_UM = 2.0  # smoothing, assumed
MIN_D_UM = 10.0  # smallest object kept, assumed


def analyse(path_tif):
    base = os.path.splitext(os.path.basename(path_tif))[0]
    side = mg.parse_sidecar(os.path.join(SEMDIR, base + ".txt"))
    full = mg.read_image(path_tif)
    img = mg.crop_data_bar(full)
    px_um = side["pixel_size_nm"] / 1000.0
    span = mg.scale_bar_span_px(full)
    marker_um = side["marker_nm"] / 1000.0
    rec = {
        "image": base,
        "shape_after_crop": list(img.shape),
        "pixel_um": px_um,
        "magnification": side["magnification"],
        "voltage_kV": side["voltage_kV"],
        "field_um": [img.shape[1] * px_um, img.shape[0] * px_um],
        "ruler_span_px": span,
        "ruler_um_from_sidecar_scale": span * px_um if span else None,
        "marker_um": marker_um,
    }
    labels, t = mg.segment_pores(img, px_um, sigma_um=SIGMA_UM, min_diameter_um=MIN_D_UM)
    st = mg.pore_statistics(labels, px_um)
    rec.update(otsu_threshold=t, **{k: v for k, v in st.items() if k != "diameters_um"})
    rec["diameters_um"] = st["diameters_um"]
    sens = {}
    for name, kw in {
        "no_watershed": {"watershed": False},
        "thr_minus10": {"threshold": t - 10},
        "thr_plus10": {"threshold": t + 10},
        "sigma_5um": {"sigma_um": 5.0},
    }.items():
        args = {"sigma_um": SIGMA_UM, "min_diameter_um": MIN_D_UM}
        args.update(kw)
        lab2, _ = mg.segment_pores(img, px_um, **args)
        s2 = mg.pore_statistics(lab2, px_um)
        sens[name] = {"mean_um": s2.get("mean_um"), "area_fraction": s2["area_fraction"], "n_used": s2["n_used"]}
    rec["sensitivity"] = sens
    return rec, img, labels


def main():
    results = {"images": [], "paper_pf108_um": PAPER_PF108_UM,
               "assumed": {"sigma_um": SIGMA_UM, "min_diameter_um": MIN_D_UM}}
    fig, axes = plt.subplots(2, 4, figsize=(16, 6.2))
    keep = {}
    for ax, tif in zip(axes.ravel(), sorted(glob.glob(os.path.join(SEMDIR, "PF108-*.tif")))):
        rec, img, labels = analyse(tif)
        keep[rec["image"]] = rec
        results["images"].append(rec)
        ax.imshow(segmentation.mark_boundaries(img / 255.0, labels, color=(1, 0.2, 0.2)))
        ax.set_title(f"{rec['image']}  x{rec['magnification']:.0f}", fontsize=9)
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "micrograph_segmentation.png"), dpi=110)
    plt.close(fig)

    # pooled over frames
    ims = results["images"]
    pooled = np.concatenate([np.array(r["diameters_um"]) for r in ims if r["diameters_um"]])
    results["pooled"] = {
        "n": int(pooled.size),
        "mean_um": float(pooled.mean()), "sd_um": float(pooled.std(ddof=1)),
        "median_um": float(np.median(pooled)),
        "mean_of_frame_means_um": float(np.mean([r["mean_um"] for r in ims if r.get("mean_um")])),
        "diff_vs_paper_um": float(pooled.mean() - PAPER_PF108_UM),
        "ratio_to_paper": float(pooled.mean() / PAPER_PF108_UM),
        "largest_field_um": float(max(r["field_um"][0] for r in ims)),
    }
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].hist(pooled, bins=30, color="0.4")
    ax[0].axvline(PAPER_PF108_UM, color="C3", label="paper ImageJ mean 241.36 um")
    ax[0].set_xlabel("equivalent-circle diameter (um)"); ax[0].set_ylabel("objects"); ax[0].legend(fontsize=8)
    mags = [r["magnification"] for r in ims]
    ax[1].scatter(mags, [r.get("mean_um", np.nan) for r in ims], color="0.2")
    ax[1].axhline(PAPER_PF108_UM, color="C3")
    ax[1].set_xlabel("magnification"); ax[1].set_ylabel("frame mean diameter (um)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "micrograph_pore_distribution.png"), dpi=110)
    plt.close(fig)

    # electron ranges
    alg = sem.mass_fractions_from_formula({"C": 6, "H": 7, "O": 6, "Na": 1})  # sodium alginate repeat unit
    ranges = {"formula": "C6H7O6Na repeat unit (sodium alginate, dry)", "mass_fractions": alg, "by_voltage": {}}
    rho_auPd = sem.mixture_density({"Au": (0.6, 19.32), "Pd": (0.4, 12.02)})  # 60:40 ASSUMED
    for kV in (5.0, 12.0, 15.6):
        d = {}
        for rho in (0.1, 0.5, 1.6):  # ASSUMED density range: porous freeze-dried to solid
            d[f"alginate_rho_{rho}"] = sem.range_in_material(kV, alg, rho)
        d["AuPd_60_40"] = sem.range_in_material(kV, {"Au": 0.6, "Pd": 0.4}, rho_auPd)
        d["carbon_rho_2.0"] = sem.range_in_material(kV, {"C": 1.0}, 2.0)
        ranges["by_voltage"][str(kV)] = d
    ranges["assumed"] = {
        "AuPd_ratio_mass": "60:40, ASSUMED", "AuPd_density_g_cm3": rho_auPd,
        "elemental_densities_g_cm3": "Au 19.32, Pd 12.02 (standard handbook values, not re-verified here)",
        "carbon_density": "2.0 g/cm3, ASSUMED amorphous",
        "alginate_density_range": "0.1 (porous freeze-dried) to 1.6 g/cm3 (solid wall), ASSUMED",
        "coating_thickness_nm_range": [5, 20],
    }
    cth = [5, 10, 20]
    r12 = ranges["by_voltage"]["12.0"]["AuPd_60_40"]["range_um"]
    ranges["coating_vs_range_12kV"] = {f"{t}_nm": t / (r12 * 1000.0) for t in cth}
    ranges["coating_vs_range_note"] = "thickness / Au-Pd range at 12 kV; fractions of the range"
    results["electron_range"] = ranges
    with open(os.path.join(ROOT, "docs", "micrograph_results.json"), "w") as fh:
        json.dump(results, fh, indent=1)

    fig, ax = plt.subplots(figsize=(5, 3.6))
    e = np.linspace(2, 20, 50)
    for lab, mf, rho in (("alginate, 0.5 g/cm3 (assumed)", alg, 0.5), ("alginate, 1.6 g/cm3 (assumed)", alg, 1.6),
                         ("Au/Pd 60:40 (assumed)", {"Au": 0.6, "Pd": 0.4}, rho_auPd), ("carbon, 2.0 (assumed)", {"C": 1.0}, 2.0)):
        ax.plot(e, [sem.range_in_material(x, mf, rho)["range_um"] for x in e], label=lab)
    ax.set_yscale("log"); ax.set_xlabel("beam energy (keV)"); ax.set_ylabel("Kanaya-Okayama range (um)")
    ax.legend(fontsize=7); fig.tight_layout()
    fig.savefig(os.path.join(FIG, "micrograph_electron_range.png"), dpi=110)
    print("ok")


if __name__ == "__main__":
    main()
