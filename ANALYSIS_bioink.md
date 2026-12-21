# Extrusion physics of an alginate–gelatin bioink

Fabian Alvarez-Primo, 2026-12-21. Every number comes from `scripts/bioink_analysis.py`
([results](docs/bioink_results.json)); the model is `src/biophys/bioink.py`.

## Introduction

In 2020 we printed a 7 % alginate–4 % gelatin ink on two pneumatic printers and moved the
designs from a small CELLINK BioX (3 mL cartridge) to an Advanced Solutions BioAssembly Bot
(30 mL) ([Alvarez-Primo et al. 2020](https://doi.org/10.1016/j.matlet.2020.127382)). Everything
was kept the same except extrusion pressure: 100–130 kPa on the BioX and 138–207 kPa on the BAB,
which the paper put down to the barrel size. This analysis asks three questions of the physics.
Can the barrel explain the extra pressure? What shear stress did the ink see? And what does the
printed line say about the ink's flow?

## Methods

Power-law fluid (τ = K·γ̇ⁿ) in steady, laminar, fully developed flow through the needle, no
wall slip (Bird, Armstrong and Hassager 1987; for bioprinting needles,
[Paxton et al. 2017](https://doi.org/10.1088/1758-5090/aa8dd8)).

From the paper: 22 G needle (0.41 mm bore), print speed 3 mm/s, the pressures above, printed
ring thickness 2.06 ± 0.27 mm.

Not recorded, so treated as ranges: needle length 6.35 or 12.7 mm (the two common precision-tip
lengths); barrel bore 8–11 mm and fill 20–60 mm for the 3 mL cartridge, 19–24 mm and 40–110 mm
for the 30 mL barrel; flow index n from 0.2 (strongly shear-thinning) to 1 (Newtonian); filament
height from the needle bore (0.41 mm) to a round filament (2.06 mm); ink density 1,050 kg/m³.

Three results are used:
- Wall shear stress τ_w = ΔP·R/(2L), from the force balance alone, so it holds for any ink.
- The pressure lost in the barrel over that lost in the needle, (L_b/L_n)(R_n/R_b)^(3n+1) at the
  same flow rate. K and Q cancel, so it needs no rheology data.
- Volume conservation for the printed line, Q = v·(π/4)·w·h, then the K that would deliver that
  Q at the BioX pressure.

## Results

### The barrel cannot account for the extra pressure

The BAB ran 8–107 kPa higher than the BioX. With the narrowest, tallest 30 mL barrel, the short
needle and the most shear-thinning ink considered (n = 0.2), the barrel takes 3.7 % of the
pressure drop, 7.7 kPa at 207 kPa. At n = 0.3 that falls to 2.5 kPa, at n = 0.5 to 0.25 kPa,
and a Newtonian ink loses under 1 Pa in the barrel. The ink column adds at most 1.1 kPa
([figure](docs/figures/bioink_barrel_ratio.png)). Nearly all of the pressure is spent in the
needle, so the barrel could explain at most the low end of the difference, and only for an
extremely shear-thinning ink.

Candidates that can explain it, none of which the paper recorded: a different needle length or
tip type on the BAB, ink temperature (gelatin's viscosity changes steeply between room
temperature and its gel point), where and how each printer measures pressure, losses in fittings
and tubing, and a yield stress that must be exceeded before any flow. A direct test: the same ink
and needle on both printers, weighing the extruded mass against pressure.

### Shear stress at the wall

| Printer | Pressure (kPa) | τ_w, 12.7 mm needle (kPa) | τ_w, 6.35 mm needle (kPa) |
|---|---|---|---|
| BioX | 100–130 | 0.81–1.05 | 1.61–2.10 |
| BAB | 138–207 | 1.11–1.67 | 2.23–3.34 |

Wall shear stress scales with pressure, so at the same needle the BAB's cells would see up to
1.6 times the stress ([figure](docs/figures/bioink_wall_shear.png)). Cell viability in extrusion
falls with shear stress ([Blaeser et al. 2016](https://doi.org/10.1002/adhm.201500677);
[Ouyang et al. 2016](https://doi.org/10.1088/1758-5090/8/3/035020), who found an exponential
relation for gelatin/alginate inks). The paper's closing question, how pressure would change
viability across the two printers, starts from these numbers.

### What the printed line implies

| Quantity | Range over the assumptions |
|---|---|
| Flow rate | 2.0–10.0 µL/s |
| Consistency K needed at 115 kPa | 5–294 Pa·sⁿ |
| Wall shear rate | 330–2,300 s⁻¹ |
| Time in the needle | 0.08–0.84 s |

The ring width fixes the flow only to within a factor of five, because filament height was not
measured, and K spans almost two orders of magnitude over n and needle length. These are
consistency checks, not measurements. A flow curve of the ink (viscosity against shear rate at
the print temperature) would pin K and n, and the model would then predict flow, line width and
wall stress for any needle and pressure.

## Discussion

The physics supports most of the paper and corrects one point. Moving the designs across
printers with only a pressure change worked. But the reason given for the pressure change, the
larger barrel, is not where the pressure goes: almost all of it is spent in the needle. Ink
temperature and needle geometry are the more likely causes, and both matter for cells, since
wall shear stress follows the pressure.

For LabOps.AI's print-run checks, this gives two checks that need no rheology: wall shear stress
from pressure and needle, and line width from flow and speed. A third, pressure from flow, needs
the ink's K and n.

## Limitations

- Power law only: no yield stress, no wall slip, no entrance loss at the barrel-to-needle
  contraction, and isothermal flow. Gelatin inks are temperature-sensitive and often have a
  yield stress.
- Needle length, barrel geometry and filament height were not recorded; results are given over
  ranges.
- No rheology of this ink was measured, so K and n are inferred ranges.
- Gelation in the CaCl₂ bath is not modelled here yet (study unit B3).

## Next

1. Measure the ink's flow curve on the new printer build and fit K and n (or Herschel–Bulkley).
2. Gelation front in the 420 mM CaCl₂ bath (B3), then whether 5 min gels a 2 mm line through.
3. Shear history of cells across the needle (B2) against published viability curves.

## Declarations

Model code and this write-up were prepared with Claude Code (Anthropic) as an assistant. Print
parameters are from the 2020 paper; no new measurements were made. Regenerate with
`python scripts/bioink_analysis.py`.
