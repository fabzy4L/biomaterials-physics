# Pore size from SEM frames, and electron range

Fabian Alvarez-Primo, 2026-12-21.

## Introduction

The 2019 hydrogel paper reports a mean pore diameter of 241.36 µm for the PF108 SWCNT-alginate gel,
the smallest of the groups, measured in ImageJ on freeze-dried cross-sections imaged at 12 kV
(Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802, section 2.6). This note builds a repeatable pore-segmentation tool and applies it to eight of my
own SEM frames of PF108 gels, to see how a scripted threshold compares with the ImageJ value. It
also gives the Kanaya-Okayama electron range for the materials in the column, so the interaction
depth can be compared with the coating thickness.

## Methods

Images. Eight Hitachi S-4800 frames (PF108-1 to PF108-8, 1280 x 960 TIFF, 5.0 kV, secondary
electrons) from my Google Drive, downloaded read-only on 2026-12-21 and listed with SHA-256 in
`data/sem_manifest.json`. The images are git-ignored. Each has a text sidecar with the pixel size.
I treat PixelSize as nm per pixel; the drawn ruler agrees (about 406 px at 248.05 nm/px is 100.7 µm
for a 100 µm ruler, and 527 px at 76.32 nm/px is 40.2 µm for a 40 µm ruler).

Segmentation (`src/biophys/micrograph.py`). The 124-row data bar is cropped off. Gaussian smoothing
(sigma 2 µm, assumed), global Otsu threshold, dark pixels are pore, objects smaller than a 10 µm
circle removed (assumed), holes filled, touching objects split by a distance-transform watershed.
Diameters are equivalent-circle, d = 2 sqrt(A/pi). Objects touching the image edge are left out of
the diameter statistics but counted in the area fraction. Sensitivity runs: no watershed, Otsu
threshold +/- 10 grey levels, sigma 5 µm. Tests use synthetic images with known circles.

Electron range (`src/biophys/sem.py`). R = 0.0276 A E^1.67 / (Z^0.889 rho) in µm (Kanaya and Okayama,
1972, J Phys D 5:43). I could not retrieve the paper here, so the coefficient and exponents are the
textbook form and are not checked against the primary source. For mixtures A and Z are mass-fraction
weighted. Dry sodium alginate is the C6H7O6Na repeat unit. Density of dried alginate is not known
for my samples, so I give 0.1, 0.5 and 1.6 g/cm3 (assumed). Au/Pd is taken as 60:40 by mass
(assumed), density from ideal mixing of 19.32 and 12.02 g/cm3, 15.54 g/cm3. Carbon is 2.0 g/cm3
(assumed). Coating thickness is not recorded; I use 5 to 20 nm (assumed).

## Results

Pore frames (`docs/micrograph_results.json`). Field of view is 317 µm at x400, 253 µm at x500 and
98 µm at x1300.

| Frame | Mag | Objects (used) | Area fraction | Mean d (µm) |
|---|---|---|---|---|
| PF108-1 | x400 | 56 (44) | 0.404 | 20.8 |
| PF108-2 | x500 | 17 (12) | 0.259 | 24.3 |
| PF108-3 | x500 | 18 (13) | 0.258 | 23.2 |
| PF108-4 | x1300 | 1 (1) | 0.274 | 46.6 |
| PF108-5 | x1300 | 1 (1) | 0.230 | 42.8 |
| PF108-6 | x1100 | 4 (0) | 0.206 | none |
| PF108-7 | x1300 | 1 (1) | 0.219 | 41.7 |
| PF108-8 | x1300 | 1 (1) | 0.216 | 41.4 |

Pooled over the 73 objects used, the mean equivalent diameter is 23.0 µm (SD 18.0, median 17.5). The
mean of the frame means is 34.4 µm. Against 241.36 µm the pooled value is 218.3 µm lower, a ratio of
0.095.

Sensitivity. Moving the threshold by 10 grey levels changes the area fraction of PF108-1 from 0.232 to
0.694. Switching off the watershed drops its mean from 20.8 to 16.4 µm. At sigma 5 µm the Otsu split
inverts on PF108-1 (area fraction 0.905). The x1300 frames give one large cavity each, and its
diameter moves from 36 to 48 µm across the threshold range.

Electron range (µm), Kanaya-Okayama:

| Material | 5 kV | 12 kV | 15.6 kV |
|---|---|---|---|
| Alginate, 1.6 g/cm3 | 0.64 | 2.75 | 4.26 |
| Alginate, 0.5 g/cm3 | 2.04 | 8.79 | 13.6 |
| Alginate, 0.1 g/cm3 | 10.2 | 43.9 | 68.1 |
| Au/Pd 60:40 | 0.101 | 0.438 | 0.679 |
| Carbon, 2.0 g/cm3 | 0.495 | 2.14 | 3.31 |

Mass-fraction mean A and Z for dry alginate are 14.83 and 7.37. At 12 kV a 5, 10 and 20 nm coating
is 1.1, 2.3 and 4.6 % of the Au/Pd range (0.438 µm).

## Discussion

The scripted mean is about a tenth of the ImageJ value, and the gap is mostly a matter of what is
being counted. A 241 µm pore does not fit in the x500 frames (253 µm wide) and the x1300 frames
(98 µm wide) show one cavity each that already fills a third to a half of the field. The ImageJ number
presumably came from different, lower-magnification frames or from measuring wall-to-wall distances
by hand; I cannot tell which from these files. Other likely causes: Otsu on a secondary-electron
image calls shadowed cavity floors "pore" and lit walls "solid", so the segmented object is the
dark void inside the section, not the pore in 3D; a 2D cut through a freeze-dried 3D network gives
chord-like sizes smaller than the pore diameter; the lamellar morphology in PF108-1 does not
break into round pores, so the watershed cuts straight lines through it (visible in the overlay);
and the threshold sensitivity above is large.

The tool recovers known circles in synthetic tests (diameters within 1 µm at 20 and 40 µm, area
fraction within 0.004). It has not been shown to give a meaningful pore size on these frames.

Electron range. The accelerating voltage recorded in the sidecars is 5.0 kV, not the 12 kV given in the
paper's methods; I report both. At 12 kV the range in dry alginate of solid density is 2.7 µm, comparable to
a thin wall of the freeze-dried network, and for a porous wall it is tens of µm, so at that voltage
the beam passes through thin walls and the contrast mixes in what lies behind. At 5 kV it is 0.64
µm. A 5 to 20 nm Au/Pd layer is 1 to 5 % of the metal's own range and the beam goes through it; the
coating serves to drain charge and raise secondary yield at the surface, not to stop the beam.

## Limitations

- Eight frames of one sample name ("1" in the sidecars) in one condition; no CTAB, SDS or
  control frames were analysed, so there is no comparison across gels.
- Equivalent diameters from 2D images; no stereological correction.
- The x1300 frames contain one object each, so their means are single-object values.
- Smoothing, minimum size, density, Au:Pd ratio and coating thickness are assumed.
- The Kanaya-Okayama constants were not checked against the original paper.
- The ImageJ reference value is taken from the plan.

## Next

- Find the low-magnification frames used for the 241.36 µm value, or re-measure by hand on these
  eight frames and compare with the scripted result.
- Analyse the CTAB and SDS frames in the same Drive tree with the same settings.
- Retrieve Kanaya and Okayama (1972) and confirm the constants.

## Declarations

Prepared with Claude Code (Anthropic) as an assistant. Images and sidecars are my own data; every
number above comes from `scripts/micrograph_analysis.py` and `docs/micrograph_results.json`.
Computational results are estimates, not validated measurements.
