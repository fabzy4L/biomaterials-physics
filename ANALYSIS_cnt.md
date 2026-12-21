# CNT percolation and field alignment in alginate gels

Fabian Alvarez-Primo, 2026-12-21. Every number below comes from `scripts/cnt_analysis.py` and is stored in
`docs/cnt_results.json`. Figures: `docs/figures/cnt_percolation_mc.png`, `docs/figures/cnt_alignment.png`.
These are estimates from models and one small Monte Carlo run, not measurements of a network.

## Introduction

In 2020 I built an electromagnetic field generator to align carbon nanotubes while an alginate gel
cured, with the aim of forming conducting networks. The idea follows Cherukuri's Teslaphoresis work, where
a field both moves and orients nanotubes. The generator was built and reached about 1 T in pulses, but I never made gels with it that were measured, and I never put a number on how
strong the orientation force should be, or on how close the 25 ppm single-walled nanotube (SWCNT) loading is to
a conducting network. This note does both with simple physics. The 2019 paper reported the gels'
conductivity with a conductivity meter (Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802); the I-V sweeps
used here are from my dissertation measurements of the same gel types on silicon.

Questions: (1) what volume fraction would a random network of rods with my measured aspect ratio need
to percolate, (2) how far below that is a 25 ppm gel, (3) how strong a field, and how long, would be needed
to orient the tubes in alginate before it sets, and (4) is a levitation-style magnetic setup within reach of a
bench magnet.

## Methods

Geometry. ImageJ "Length" columns for 11 nanotube lengths and 11 diameters (`cnt_length.csv`,
`cnt_diameter.csv`). The units are not recorded (nm or pixels), so only the aspect ratio is used: the ratio of the mean
length to the mean diameter, and each length divided by the mean diameter.

Percolation theory. For randomly oriented spherocylinders the isotropic excluded volume is
<V_ex> = (pi/2) l^2 D + 2 pi D^2 l + (4/3) pi D^3 (Onsager 1949), and percolation sets in at a critical
number density N_c with N_c <V_ex> of order 1 (Balberg, Anderson, Alexander and Wagner 1984, Phys Rev B 30:3933,
doi:10.1103/PhysRevB.30.3933). For slender rods N_c <V_ex> = 1.4 gives phi_c = 0.7 D/L. I could confirm the
paper's title, authors and DOI, but I did not read the constant 1.4 from it. I therefore treat 1.4 as the
commonly used slender-rod estimate, and carry a bracket of 1 to 3 (assumed) for phi_c.

Monte Carlo. Spherocylinders (contact when segment-to-segment distance is below D) are placed uniformly with random
orientation in a cube, periodic in x and y. A trial spans if a contact cluster joins a rod touching z = 0 with one
touching z = box. Clusters are found as connected components of the contact graph (scipy). Rod ends are not clipped at
the z faces. Cases: aspect ratio 33.6 in boxes of 70 D and 105 D (40 trials per density) and aspect ratio 100 in a box of
220 D (20 trials). Densities from N<V_ex> = 0.6 to 2.6 in steps of 0.2. N_c<V_ex> is where the spanning probability crosses
0.5 by linear interpolation, with no error bar beyond the spread between runs.

Conversion to volume fraction. 25 ppm by mass in a gel of density 1.0 g/cm3 (assumed), SWCNT density 1.3 to
1.5 g/cm3 (assumed range).

I-V. Each current column against voltage over -5 to 5 V was fitted with a straight line; conductance is the slope. I
also fitted only |V| <= 1 V. I compared with the Resistance and Conductance rows in my 2019 sheet.

Alignment. U(theta) = -a kT cos^2(theta), with a = d_chi V B^2 / (2 mu0 kT) and V = (pi/4) D^2 L (Landau and
Lifshitz, Electrodynamics of Continuous Media). Rotational diffusion D_r = 3 kT ln(L/D) / (pi eta L^3) (Doi and Edwards
1986, slender rod, end correction ignored). The alignment time is 1/(6 D_r), divided by a when a > 1; this is an
order-of-magnitude estimate. Levitation of water: B dB/dz = mu0 rho g / |chi|, chi = -9.035e-6 (commonly quoted,
not checked against a primary source here).

Assumed, not sourced: d_chi of SWCNT and of bundles, 1e-6 to 1e-4 (SI, volume); viscosity of 4 % alginate before
gelation, 1 to 10 Pa s; individual tube diameter 0.8 to 1.2 nm and length 100 to 1000 nm; bundle diameter
10 to 50 nm and length 0.5 to 2 um; HiPco aspect ratio 100 to 1000; temperature 298.15 K. Published magneto-optical
estimates of the anisotropy of semiconducting tubes exist (of order 1e-5 emu/mol, indirect), but I could not
verify the source or the unit basis, so I sweep the range instead. The Boltzmann order parameter
S(a) is not computed here.

## Results

### Geometry and percolation threshold

Lengths 532.6 +/- 109.6 and diameters 15.87 +/- 3.31 (same unknown unit), 11 each. The aspect ratio of the
means is 33.56; individual lengths over mean diameter run from 22.5 to 44.6.

| Case | Aspect ratio | phi_c, 0.7 D/L | phi_c, N_c<V_ex> = 1 to 3 | phi_c, MC N_c<V_ex> = 1.39 |
|---|---|---|---|---|
| Measured | 33.56 | 0.0209 | 0.0149 to 0.0447 | 0.0194 |
| HiPco, low | 100 | 0.0070 | 0.0050 to 0.0150 | 0.0068 |
| HiPco, high | 1000 | 0.00070 | 0.00050 to 0.0015 | 0.00069 |

Monte Carlo (figure `cnt_percolation_mc.png`):

| Run | Rods near N_c | N_c<V_ex> | phi_c (MC) | phi_c (0.7 D/L) |
|---|---|---|---|---|
| AR 33.6, box 70 D | 243 | 1.33 | 0.0185 | 0.0208 |
| AR 33.6, box 105 D | 895 | 1.45 | 0.0202 | 0.0208 |
| AR 100, box 220 D | 716 | 1.08 | 0.0053 | 0.0070 |

The two aspect ratio 33.6 runs average 1.39, close to the 1.4 estimate. The aspect ratio 100 run gives 1.08 with
20 trials per density, a lower value than the shorter rods; I cannot say from this run whether that is a real trend with aspect
ratio or noise and boundary effects (rod ends protrude through the z faces, which lowers the threshold slightly).

### Gel loading

25 ppm by mass is a volume fraction of 1.67e-5 (SWCNT at 1.5 g/cm3) to 1.92e-5 (1.3 g/cm3).

| Case | phi/phi_c with 0.7 D/L | phi/phi_c range, N_c<V_ex> = 1 to 3 |
|---|---|---|
| Measured, aspect ratio 33.56 | 8.0e-4 to 9.2e-4 | 3.7e-4 to 1.3e-3 |
| HiPco, aspect ratio 100 | 2.4e-3 to 2.7e-3 | 1.1e-3 to 3.8e-3 |
| HiPco, aspect ratio 1000 | 0.024 to 0.027 | 0.011 to 0.038 |

### I-V conductance

Current is taken to be in A, voltage in V. Linear fit of I against V over all 201 points, compared with the Conductance
row in the sheet.

| Sample | G fit (S) | R^2 | G fit, |V| <= 1 V (S) | G in sheet (S) | fit / sheet |
|---|---|---|---|---|---|
| Si | 1.55e-9 | 0.66 | 1.46e-10 | 6.67e-9 | 0.23 |
| Control on Si | 3.01e-4 | 0.94 | 1.99e-4 | 6.20e-4 | 0.49 |
| SDS on Si | 6.14e-4 | 0.93 | 2.67e-4 | 1.48e-3 | 0.41 |
| PF108 on Si | 1.39e-4 | 0.95 | 7.79e-5 | 2.50e-4 | 0.56 |
| CTAB on Si | 9.45e-5 | 0.98 | 6.59e-5 | 1.31e-4 | 0.72 |

My fitted conductances are 0.23 to 0.72 of the values in the sheet, and the sheet's order of the gels
(SDS > Control > PF108 > CTAB) is the same as mine. The curves are not straight lines (R^2 0.93 to 0.98 for the gels),
so the slope depends on the voltage window: the slope at |V| <= 1 V is 0.4 to 0.7 of the full-range slope, and the current at
5 V divided by 5 V (e.g. 3.6e-4 S for Control) is also below the sheet's value. The sheet values
were calculated by the electrical instrument itself and its method was not recorded, so I compare only the ordering
and did not change anything to match them. The Si blank has R^2 of 0.66 and sits
at the instrument floor, so its ratio means little.

### Alignment

Table values use the geometric means of the assumed ranges: individual tube 316 nm by 0.98 nm, bundle 1.0 um by
22 nm. Field needed (T) for a = 1 and a = 10:

| Object | d_chi 1e-4 | d_chi 1e-5 | d_chi 1e-6 |
|---|---|---|---|
| Tube, a = 1 | 20.8 | 65.9 | 208 |
| Tube, a = 10 | 65.9 | 208 | 659 |
| Bundle, a = 1 | 0.51 | 1.62 | 5.13 |
| Bundle, a = 10 | 1.62 | 5.13 | 16.2 |

At 1 T and d_chi = 1e-5, a = 2.3e-4 for the tube and 0.38 for the bundle. At 10 T the bundle reaches 38.

Rotational diffusion at 1 Pa s is 0.72 /s for the tube and 0.015 /s for the bundle, giving 1/(6 D_r) of 0.23 s
(tube) and 11 s (bundle), ten times longer at 10 Pa s (2.3 s and 112 s). With a = 10 the bundle times fall to 1.1 s
and 11 s. Across the full assumed ranges of length, diameter and viscosity, the a = 1 time runs from 0.009 s to 63 s for tubes and
1.4 s to 920 s for bundles (figure `cnt_alignment.png`).

### Levitation check

Levitating water needs B dB/dz = 1364 T^2/m. A 1 T magnet whose field falls over 1 cm gives about 100 T^2/m
(0.073 of the need); over 3 cm, about 33 T^2/m (0.024 of the need). The field would need to be 3.7 T over 1 cm or
6.4 T over 3 cm. The 1364 value matches the figure I expected from the formula.

## Discussion

At the measured aspect ratio the 25 ppm gels sit at about 1e-3 of the threshold volume fraction, and even
for long individual HiPco tubes (aspect ratio up to 1000) at 0.01 to 0.04 of it, using the 1 to 3 range. On this model a randomly
oriented, uniformly dispersed nanotube network does not form at 25 ppm. The conductivity rise in the gels would then
come from ions (Ca2+ crosslinker and the ionic or polar surfactants) rather than from tube-to-tube contact. That is a
hypothesis from a threshold estimate, not a test: the Si blank (no gel) is about five orders of magnitude lower
in conductance, but I have no gel without nanotubes in the I-V sheet to separate the two contributions.
A tube-free control with the same surfactant and Ca2+ would settle it.

Alignment does not rescue the picture by itself. For aligned rods the L^2 term of the excluded volume shrinks as the
angle between rods shrinks, so a fully aligned set of rods has a much larger threshold in volume fraction terms, because
parallel rods rarely touch (Balberg et al. 1984 treat the dependence on orientation randomness; I do not quantify it
here). Alignment therefore helps conduction along the field only after the rods are numerous enough to touch, and it
does not lower the density needed for a random contact network. Field-driven motion of tubes toward each other would be a separate concentration effect, not covered by this orientation estimate.

For orientation by a magnetic field, the energy is a small fraction of kT for individual tubes at accessible fields
(a of 2e-4 at 1 T with d_chi = 1e-5), and needs tens of tesla. Bundles do much better because U scales with volume;
a = 1 to 10 at 1.6 to 5 T under the same assumption. The alignment times are seconds to minutes; I have no gelation time for these gels in this repo, so I cannot say whether alignment finishes before the gel sets, and the rise in viscosity during gelation would be the real limit. The
2020 generator was a pulsed electromagnetic device rated at about 1 T, so the magnetic case applies directly. Its
pulsed coil also induces electric fields, and Teslaphoresis itself works through the electric field of a Tesla coil;
that coupling runs through the tubes' dielectric and conductivity anisotropy, which are different numbers from d_chi
and are not modelled here.

## Limitations

- The magnetic anisotropy, alginate viscosity, tube and bundle dimensions and densities are assumed ranges. Results
  that scale with d_chi (every alignment number) are only as good as that range, which spans two decades.
- N_c<V_ex> = 1.4 was not read from the source. The MC gives 1.33 and 1.45 at aspect ratio 33.6 and 1.08 at aspect ratio 100,
  with 20 to 40 trials per density, no error bars, and no clipping of rod ends at the z faces.
- The ImageJ lengths have no recorded unit. If they are nm, the objects are bundles (533 nm by 16 nm), not individual tubes;
  I do not know which. Measured lengths and diameters came from 11 objects each.
- Percolation here is for hard rods with no waviness, no tunnelling and no bundling; real tubes in alginate are wavy and
  clustered, which usually moves the threshold in either direction.
- The I-V sheet shows non-linear curves; a single conductance depends on the window. The sheet's
  resistance and conductance came from the instrument's own calculation, whose method was not recorded; my fits give
  0.23 to 0.72 of those values, so only the ordering of the gels is compared.
- The rotational diffusion formula ignores the end correction (tens of percent at aspect ratio ~30), and alginate is
  not Newtonian at these concentrations. The alignment times are order-of-magnitude.
- chi_water = -9.035e-6 was not checked against a primary source.

## Next

1. Fetch a primary source for the SWCNT magnetic anisotropy (and for the 1.4 constant) and replace the assumed ranges.
2. Add error bars to the MC with more trials, and clip rods at the z faces.
3. Measure or find the unit of the ImageJ lengths from the original images.
4. Run a nanotube-free gel with the same surfactant and Ca2+ to separate ionic from network conductivity.
5. Model the electric-field case separately (dielectric anisotropy), using the generator's coil and drive specifications if they turn up on the laptop.

## Declarations

Claude Code (Anthropic) wrote the code, tests and a first draft of this note under my direction. I supplied the data
and the questions, and I take responsibility for the content. The numbers come from the scripts named above. No
experiment was run for this note.
