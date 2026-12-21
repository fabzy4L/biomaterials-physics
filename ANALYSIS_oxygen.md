# Oxygen limits in cell-laden alginate constructs

Fabian Alvarez-Primo, 2026-12-21. Every number below comes from `scripts/oxygen_analysis.py` and is stored in
`docs/oxygen_results.json`. Figures: `docs/figures/oxygen_profiles.png`, `docs/figures/oxygen_critical_thickness.png`.
These are model estimates with assumed parameters. I have not measured oxygen in any of my gels.

## Introduction

My SWCNT-alginate gels were seeded with AC16 cardiomyocytes at 2e5 cells/mL, with live cells at 80 +/- 5 %
(PF108) and 92 +/- 8 % (alginate) after 72 h (Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802). The
discs were cast about 1 mm deep and 8 mm across, and the printed filaments were about 2 mm wide
(doi:10.1016/j.matlet.2020.127382). The question here is whether oxygen could have limited those constructs, and at
what cell density a 1 mm or 2 mm construct would become hypoxic. Tissue-like densities are included for comparison.

## Methods

Steady one-dimensional reaction-diffusion in a slab, D C'' = rho q C / (K_m + C), with C = C0 at the open face. The other face is
closed (no flux) or also open (two faces). The equation is solved with a finite-difference Newton iteration
(400 intervals; `src/biophys/oxygen.py`). The critical thickness is the thickness at which the lowest
concentration equals the hypoxic threshold, found by bisection on the numerical solution; the critical density is found the same way.
I did not use a closed-form critical thickness. Tests cover a uniform profile without cells, the first-order
limit against the cosh solution, flux equal to total uptake, and the symmetry between one open face of
thickness L and two open faces of thickness 2L.

Parameters, as (low, central, high). Sourced: q_max for cardiomyocytes is the oxygen consumption rate of human
iPSC-derived cardiomyocytes in monolayer, 0.71 +/- 0.38 pmol/h/cell (Sekine et al. 2014,
doi:10.1016/j.bbrc.2014.09.018, read from the abstract), taken as mean minus SD, mean, mean plus SD: 9.2e-17, 2.0e-16, 3.0e-16 mol/cell/s.
This is a measured rate in a different cell type from AC16 and in monolayer, used here as q_max. The high value of D, 3.1e-9 m^2/s, is the diffusivity of
oxygen in water at 37 C used as the model value in Orimi et al. 2025 (doi:10.1002/bit.70095, open full text, 3.1e-5 cm^2/s). That paper reports no significant
difference between water and 2 % Protanal alginate, so the water value is the upper end for a gel; its gel values are in figures, not text, and I did not take
any from it. Assumed, because I could not verify them: D in alginate low and central, 1.5 and 2.0e-9 m^2/s; C0 for air-saturated medium
0.18, 0.20, 0.22 mol/m^3; q_max for fibroblasts 1e-17, 3e-17, 1e-16 mol/cell/s (the Sekine paper also measured cardiac fibroblasts, but the value is
not in the abstract and the full text is not open); K_m 1e-3, 5e-3, 1e-2 mol/m^3 (Orimi quotes about 0.44 mmHg for islets, a different cell type, not used).
The "low supply" corner takes low D, low C0, high q and high K_m, and the "high supply" corner the opposite.
The hypoxic threshold is assumed to be 1 % of C0 (5 % as a check). Tissue-like density is assumed to be 1e8 cells/mL.

Constructs. Cells encapsulated at 2e5 cells/mL in a 1 mm disc (one open face) and in a 2 mm filament (two open faces, treated as a slab). For
cells seeded on top I assumed all cells sit in a 20 um surface layer, seeded in 0.1 or 1 mL (both assumed), with the top of the layer
held at C0, so any medium film above the gel is ignored. The live-cell percentages in `cell_viability_1.csv` and
`_2.csv` (ZnO and TiO2 alginate gels, doi:10.2147/IJN.S255937) are loaded and listed, nothing more.

## Results

Encapsulated at 2e5 cells/mL, the lowest oxygen in the 1 mm disc is 95.2 % of C0 for cardiomyocyte-like uptake with central parameters
(89.4 % at the low-supply corner, 98.7 % at the high-supply corner). For fibroblast-like uptake it is 99.3 % (central). The 2 mm filament with two open faces gives
the same values as the 1 mm disc, as the symmetry test requires.

Critical cell density for a 1 mm disc (one face) or a 2 mm filament (two faces), 1 % threshold, cardiomyocyte-like: 6.1e6 cells/mL central
(3.6e6 low supply, 1.6e7 high supply). Fibroblast-like: 4.0e7 central (1.1e7 to 1.5e8). With a 5 % threshold the central cardiomyocyte value is 4.7e6 cells/mL.
So 2e5 cells/mL is about 30 times below the central critical density for cardiomyocytes, and about 18 times below even the low-supply corner.

Critical one-face thickness at 2e5 cells/mL, cardiomyocyte-like: 5.5 mm central (4.3 to 9.0). At the assumed tissue density of
1e8 cells/mL it is 0.25 mm central (0.19 to 0.40); fibroblast-like 0.63 mm (0.33 to 1.2). At tissue density the 1 mm disc is anoxic in its
deeper part for every cardiomyocyte case (lowest oxygen 0 % of C0).

Seeded on top, the lowest oxygen in the 1 mm disc stays at 97.85 % of C0 (cardiomyocyte, central, 1 mL seeded) and 99.8 % (0.1 mL); the lowest value over
all parameter sets is 95.3 % (low supply, 1 mL).

Viability files: live cells 89.86 % for alginate and 90.06 % for control in both files; 1 % ZnO 88.4 % and 0.5 % ZnO 73.0 % (file 2); 1 % TiO2 93.4 %.

## Discussion

On these assumed parameters the 1 mm discs at 2e5 cells/mL were not oxygen-limited, whether the cells were seeded on top or encapsulated. A lack of
oxygen is then an unlikely explanation for the 80 % versus 92 % live-cell difference between PF108 and alginate gels. That
difference would have to come from something else, such as the gel chemistry. A 1 mm or 2 mm construct would become hypoxic at roughly
3.6e6 to 1.6e7 cells/mL for cardiomyocyte-like uptake, which is between 18 and 82 times my seeding density and still below
the 1e8 cells/mL of tissue. Constructs at tissue density would need to be thinner than about 0.25 mm, or perfused.

The alginate value in the viability files (89.86 %) is close to, but not the same as, the 92 +/- 8 % reported in the 2019 paper. They come from a different experiment and I do not compare them further.

## Limitations

Several parameters are still assumed (D in the gel, C0, fibroblast q_max, K_m). The sourced cardiomyocyte rate is for hiPSC-derived cells in monolayer, not AC16, and the uptake rate per cell remains the largest uncertainty. The model is steady, one-dimensional and has no
medium film, convection, cell growth or oxygen production. Cells under the gel surface in the seeded-on-top case are treated as a uniform layer, and
the seed volume and layer thickness are assumed. A 2 mm printed filament is a cylinder, not a slab, so the slab result is only an approximation of its limit. Nothing here was measured.

## Next

Replace the remaining assumed ranges with verified values and cite them. Measure oxygen in a gel (for example with an optical probe) at one density to anchor q_max.

## Declarations

Prepared with Claude Code (Anthropic) as an assistant. No experiment was run for this note.
