# Network physics of SWCNT–alginate hydrogels from my dissertation data

Fabian Alvarez-Primo, 2026-12-21. Data: my PhD measurements in
[DATA_ANALYTICS](https://github.com/fabzy4L/DATA_ANALYTICS/tree/bab3b541c1c590ecf5eb3da5232f88a4b1f322f6/education/phd_dissertation/RMD_Files_PhD),
pinned to commit `bab3b54` with checksums in `data/manifest.json`. Every number below comes from
`scripts/hydrogel_analysis.py` ([results](docs/hydrogel_results.json)).

## Introduction

In my dissertation I made calcium-crosslinked alginate gels (4 % w/v, 0.25 M CaCl₂) carrying
25 ppm HiPco SWCNT dispersed with PF108, SDS or CTAB, and measured them by rheometry, DMA and
over 30 days of storage ([Alvarez-Primo et al. 2019](https://doi.org/10.3390/ijms20194802)).
Those analyses were statistical: which groups differ. This pass asks what the same measurements
say about the network itself: how many elastic chains it has, how large its mesh is, whether its
elasticity is entropic, and how fast it degrades.

## Methods

Rheology: oscillatory frequency sweeps at 1 % strain on an 8 mm parallel plate, three gels per
group. I take G′ at the lowest frequency (0.5) as the plateau estimate and fit G′ ∝ fⁿ across
the sweep. Chain density from rubber elasticity, ν = G/kT (affine) and ν = G/((1 − 2/f)kT) with
f = 4 (phantom), which bracket the real network; mesh size ξ ≈ (kT/G)^(1/3). The rheometer
temperature was not recorded with the data; I assume 25 °C.

DMA: three temperature sweeps at 1 Hz (25–60 °C at 2 and 5 °C/min, 25–100 °C at 5 °C/min).
An ideal entropic network has E ∝ T, so E′ should rise 12 % from 25 to 60 °C. I compare the
measured E′(T)/E′(25 °C) with that, and compute the apparent energetic fraction
1 − T·∂ln E′/∂T at 25 °C, which is 0 for an ideal network and only means something between 0
and 1. Specimen volumes come from my caliper measurements against the 30 × 8.7 × 2 mm mold.

Tensile: MTS pull-to-failure exports for six specimens, three at one week and three at three
weeks after 24 h crosslinking, at 1 mm/min (`scripts/tensile_analysis.py`,
[results](docs/tensile_results.json)). The files hold displacement and force but no gauge length,
so I take L₀ = displacement at maximum load ÷ the nominal strain at peak that the MTS software
reported. Stress is force over the initial width × thickness, strain is displacement over L₀. The
force signal has an offset and noise of about ±0.1 to 0.4 N against peak loads of 0.2 to 0.9 N, so
I subtract the median of the first 100 points and apply a centred rolling median over 51 points.
E is the least-squares slope (with intercept) of stress against strain from 0.02 to 0.08; the
secant modulus is the slope between strain 0.05 and 0.10, the points the MTS method was set to
use. In 2020 I smoothed these curves with polynomial fits for the same reason, so I add a second
estimate: a cubic smoothing spline fitted to the zeroed, unsmoothed stress up to the peak (averaged
into 200 strain bins first), with the smoothing chosen by generalised cross-validation, and E as
its mean slope from 0.02 to 0.08. G = E/3 for an incompressible gel, and chain density follows from G as above (25 °C assumed).
I compare with the rheometer G′ of the Control group (3.78 kPa). The tensile specimens' additive
is not recorded in the files.

Storage stability: the ratio recorded for samples 1A–1C over 30 days at 25 °C and −4 °C. I fit
first-order decay from day 7, when the 25 °C samples start to fall, and get an activation energy
from the two mean rate constants (Arrhenius).

## Results

### Network from rheology

| Group | G′ at 0.5 (kPa, mean ± SD) | n in G′ ∝ fⁿ | ν affine (mol/m³) | ν phantom (mol/m³) | Mesh size (nm) |
|---|---|---|---|---|---|
| Control | 3.78 ± 1.22 | 0.099 | 1.5 | 3.0 | 10.3 |
| PF108 | 5.28 ± 0.99 | 0.110 | 2.1 | 4.3 | 9.2 |
| SDS | 5.37 ± 0.98 | 0.101 | 2.2 | 4.3 | 9.2 |
| CTAB | 7.52 ± 0.65 | 0.093 | 3.0 | 6.1 | 8.2 |

G′ exceeds G″ at every frequency in every gel, and G′ rises only weakly with frequency
(n ≈ 0.1), as expected for a crosslinked gel. CTAB gives the densest network, about twice the
control's chain density, which fits the electrostatic CTAB–alginate interaction proposed in the
paper. The mesh size of 8–10 nm is far below the 241 µm pores seen by SEM, so the two describe
different length scales: SEM sees the freeze-dried pore walls, rheology the polymer network
inside them.

### Tensile modulus

| Specimen | Group | L₀ (mm) | UTS reported (kPa) | UTS recomputed (kPa) | E, linear fit (kPa) | R² of fit | E, spline (kPa) | Secant 0.05–0.10 (kPa) |
|---|---|---|---|---|---|---|---|---|
| 1A | 1 week | 19.02 | 66 | 66.0 | 185 | 0.60 | 170 | 211 |
| 1B | 1 week | 19.00 | 78.6 | 78.5 | 75 | 0.34 | 174 | 266 |
| 1C | 1 week | 19.05 | 70.5 | 70.5 | 139 | 0.50 | 151 | 151 |
| 2A | 3 weeks | 19.02 | 48.8 | 48.8 | 105 | 0.51 | 79 | 105 |
| 2B | 3 weeks | 19.03 | 39.1 | 39.2 | 121 | 0.51 | 82 | 127 |
| 2C | 3 weeks | 19.02 | 22.1 | 22.1 | 104 | 0.42 | 115 | 90 |

The gauge length comes out at 19.02 mm (SD 0.01 mm over six specimens), the same for every
specimen, which supports the method. Maximum load over the cross-section reproduces the reported
tensile strength within 0.2 % for all six specimens when I use the width and thickness stored
in the MTS file (3.8 × 3.34 mm for 2A, 3.46 × 2.97 mm for 2C).
My 2020 notebook lists 3.6 × 3.05 mm for both; I use the file values here, since they reproduce
the reported strengths.

| Group | E linear (kPa, mean ± SD) | E spline (kPa) | Secant (kPa) | G = E/3, linear (kPa) | ν affine (mol/m³) | ν phantom (mol/m³) | G / G′ rheometer |
|---|---|---|---|---|---|---|---|
| 1 week | 133 ± 55 | 165 ± 12 | 209 ± 58 | 44 ± 18 | 17.9 ± 7.5 | 35.8 ± 14.9 | 11.8 ± 4.9 |
| 3 weeks | 110 ± 10 | 92 ± 20 | 107 ± 19 | 36.6 ± 3.3 | 14.8 ± 1.3 | 29.5 ± 2.6 | 9.7 ± 0.9 |

Chain densities from the linear-fit modulus are 10 to 12 times those from the rheometer
(1.5 mol/m³ affine for the Control group). With the spline modulus, G is 55 ± 4 kPa at one week
and 31 ± 7 kPa at three weeks, ν (affine) is 22 ± 2 and 12 ± 3 mol/m³, and G/G′ is 14.6 ± 1.1 and
8.1 ± 1.8, so the ratio stays between 8 and 15 whichever estimate is used. The spline puts the
two groups further apart (165 against 92 kPa) than the linear fit does, but with n = 3 and a
three-week SD of 20 kPa I do not read a trend into it. The linear fits are poor: R² is 0.34 to 0.60 because the
fit window of 0.02 to 0.08 strain spans only 0.4 to 1.5 mm of displacement, where the noise is
comparable to the signal ([figure](docs/figures/tensile_stress_strain.png)). The spline smooths over the noise but cannot add information the curves lack. The
ratio to G′ is a ratio of a large-strain, low-rate measurement to a small-strain oscillatory one on
gels that may differ in additive and age, and I report it without adjusting either number.

### Temperature: the gels are not entropic springs

| DMA run | E′ at 25 °C (MPa) | E′(60)/E′(25) | Ideal entropic | ∂ln E′/∂T (1/K) | Apparent energetic fraction |
|---|---|---|---|---|---|
| 25–60 °C, 2 °C/min | 54 | 0.68 | 1.12 | −0.013 | 4.8 |
| 25–60 °C, 5 °C/min | 26 | 0.59 | 1.12 | −0.017 | 5.9 |
| 25–100 °C, 5 °C/min | 87 | 0.56 | 1.12 | −0.019 | 6.6 |

Every run softens on heating, by 32–44 % between 25 and 60 °C, where an ideal network would
stiffen by 12 % ([figure](docs/figures/dma_vs_entropic.png)). The apparent energetic fraction
comes out at 4.8–6.6, which is impossible for a fixed network, so the network is not fixed: its
structure changes with temperature. Candidates are the ionic Ca²⁺ junctions weakening as they
are heated, and water leaving the specimen during the sweep. tan δ rises from 0.20–0.24 to
0.24–0.29, consistent with junctions loosening.

### DMA and rheometry disagree by three orders of magnitude

E′ by DMA is 2,300 to 7,700 times 3G′ from the rheometer (E = 3G for an incompressible gel).
The DMA specimens had shrunk 7–49 % in volume from the mold by the time they were measured, so
they were partly dried, and polymer concentration raises modulus steeply. Shrinkage alone is
unlikely to explain a factor of thousands; the DMA geometry settings (clamp mode and the
dimensions entered) should be checked before the absolute DMA values are used. The temperature
trend above is a ratio within each run and does not depend on them.

### Degradation in storage

| | 25 °C | −4 °C |
|---|---|---|
| k, first order from day 7 (1/day, mean ± SD of 3) | 0.142 ± 0.069 | 0.0119 ± 0.0059 |
| Half-life (days) | 4.9 | 58 |
| R² of the per-sample fits | 0.86–0.98 | 0.40–0.88 |

The rate constants give an apparent activation energy of 57 ± 16 kJ/mol
([figure](docs/figures/longitudinal_kinetics.png)). At 25 °C the samples hold steady for about a
week and then fall, so first order describes the decline but not the lag.

## Discussion

The rheology gives a consistent picture of an ionically crosslinked network of a few mol/m³ of
elastic chains with a mesh of about 10 nm, densest with CTAB. The DMA shows that this network's
stiffness is not entropic over 25–60 °C: it loses stiffness as it warms, which points at the
Ca²⁺ junctions rather than chain entropy, and matters for any use at body temperature. The
storage data puts a number on what my longitudinal model described: at room temperature the
gels lose half their measured ratio in about five days after the first week, and storage at −4 °C
slows that about twelvefold.

## Limitations

- Rubber elasticity assumes Gaussian chains and an equilibrium network; alginate chains are
  semi-rigid and the junctions are physical, so ν and ξ are estimates.
- Rheometer temperature assumed (25 °C).
- DMA absolute moduli are in question (see above); only within-run trends are used.
- Two temperatures fix an activation energy but cannot test whether Arrhenius applies, and
  the −4 °C samples may be partly frozen.
- The quantity in the storage data is exported as "SR"; its exact definition should be checked
  against the original protocol.
- Tensile: the gauge length is inferred from a rounded strain value (about 0.5 to 4 % uncertainty
  per specimen); the force noise is of the order of the signal below 0.1 strain; zero point is the
  median of the first 100 points, which assumes the specimen is unloaded there; n = 3 per group;
  cross-sections for 2A and 2C taken from the MTS files; additive and
  crosslinking details of the tensile specimens are not in the files.

## Next

1. Tensile modulus is done above with an inferred gauge length (19.02 mm). Confirm it against the grip
   separation recorded at the test, and repeat with a lower noise floor (larger load cell range or
   slower rate) for a third, independent ν.
2. A lag model for the 25 °C degradation (study unit H4).
3. Flory–Rehner with the paper's swelling data (H3).
4. Percolation with the CNT dimensions and I–V data.

## Declarations

Analysis code and this write-up were prepared with Claude Code (Anthropic) as an assistant. The
data are my own measurements from my PhD work at UTEP. Regenerate everything with
`python scripts/fetch_data.py && python scripts/hydrogel_analysis.py`.
