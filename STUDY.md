# Study track

Fabian's. Same rules as `starship-reentry-sim/STUDY.md`: I derive on paper and write the code
in [src/biophys/study.py](src/biophys/study.py); checks in [tests/test_study.py](tests/test_study.py)
skip until a function is written. Claude gives hints by level (1: a question, 2: the principle by
name, 3: the setup), a worked solution only on "show me", and reviews finished units. Log in
[study/LOG.md](study/LOG.md).

The data is mine, so every unit ends by turning the result on my own measurements.

## H1 Rubber elasticity from chain statistics

- Paper: entropy of a Gaussian chain from the number of random-walk configurations; affine
  deformation of a network of ν chains per volume; free energy change; differentiate to get
  stress. Show G = νkT. Then why the phantom model gives (1 − 2/f)νkT.
- Code: `neo_hookean_stress(G, stretch)`, nominal stress in uniaxial tension.
- Check: G = 4 kPa, λ = 1.5 gives 4,222 Pa.
- My data, tensile: fit my own neo-Hookean curve to the 2019 tensile runs (`tensile_mts_*.xlsx`,
  strain from the gauge length in `docs/tensile_results.json`) and compare its G with the
  small-strain modulus the analysis reports. Where does the gel leave neo-Hookean behaviour?
- My data: the analysis gets 1.5–3.0 mol/m³ of chains (affine) from my rheology. If the gel is
  4 % alginate, how many chains is that per alginate molecule? Look up a molecular weight for
  medium-viscosity alginate and say what the number means.

## H2 Thermoelasticity

- Paper: from F = U − TS, show that the force at fixed length splits into an energetic part and
  an entropic part, and that the entropic part is T(∂f/∂T). Hence f_e/f = 1 − T·∂ln f/∂T.
- Code: `energetic_fraction(dlnE_dT, T)`.
- Check: an ideal entropic network gives 0.
- My data: my DMA runs give 4.8 to 6.6. A fraction above 1 is not a fraction. What assumption
  failed? List the candidates (junctions dissociating, water loss, the specimen not at
  equilibrium) and say which measurement would tell them apart.

## H3 Swelling (Flory–Rehner)

- Paper: Flory–Huggins free energy of mixing for polymer and solvent; add the elastic term
  from H1; set the solvent chemical potential inside equal to outside. Get the equilibrium
  relation between polymer fraction φ, χ and ν.
- Code: `flory_rehner_residual(phi, chi, nu, v1)` and `swelling_phi(chi, nu, v1)` (solve it).
- Check: round trip (χ from a solved φ gives the same φ back), and more crosslinks means less
  swelling.
- My data: the 2019 paper's swelling degree and my rheology ν. What χ do they imply for alginate
  and water? Is it near published values?

## H4 Degradation kinetics

- Paper: integrated first-order law; Arrhenius from collision theory or transition-state theory.
- My data: the analysis fits first order from day 7 and gets Ea ≈ 57 ± 16 kJ/mol, but the 25 °C
  samples hold flat for a week and then fall. Choose a model with a lag (JMAK, logistic, or
  something I justify), fit it, and compare residuals. No stub; I design it.
- Question: the −4 °C samples may be partly frozen. Does an Arrhenius line through a phase
  change mean anything?

## B1 Power-law flow in the needle

- Paper: force balance on a cylindrical shell gives τ(r) = r·ΔP/(2L) for any fluid. With
  τ = K·γ̇ⁿ, integrate for u(r), then for Q. Show the profile flattens as n falls.
- Code: `powerlaw_velocity(r, dP, K, n, R, L)`.
- Check: Newtonian centreline speed is twice the mean; the profile integrates to
  `bioink.flow_rate`.

## B2 How much of the ink sees high stress

- Paper: since τ grows linearly with r, cells near the wall see the most. Find the share of the
  flow that passes through the region where τ > τ*.
- Code: `flow_fraction_above_stress(tau_star, dP, K, n, R, L)`.
- Check: Newtonian at τ* = τ_w/2 gives 0.5625; limits 1 and 0.
- My data: at the BAB pressures, what share of a cell-laden ink would pass above 1 kPa? Read
  Ouyang 2016 and Blaeser 2016 (in ANALYSIS_bioink.md) and say what that means for viability.

## B3 Crosslinking front in the bath

- Paper: Ca²⁺ diffuses into the filament and is bound as it goes. Set up the moving-boundary
  problem and solve it in the pseudo-steady limit (bound sites much more than free Ca²⁺ in the
  gelled layer). The front goes as √t.
- Code: `gel_front_depth(t, D, c_bath, c_sites)`.
- Check: D = 1e-9 m²/s, 420 mol/m³ bath, 100 mol/m³ sites, 5 min gives 1.59 mm.
- My data: estimate c_sites for 7 % alginate from its guluronate content (look it up), and say
  whether 5 min in 420 mM CaCl₂ gels a 2 mm filament through.

## C1 Rods in a field: the order parameter

- Paper: a rod with energy U(θ) = −a·kT·cos²θ in a field. Write the orientational partition
  function over the sphere, then ⟨P₂(cos θ)⟩ as a function of a. Find the small-a and large-a
  limits by expansion.
- Code: `order_parameter(a)`.
- Check: 0 at a = 0, 0.1439 at a = 1, 0.9697 at a = 50, −0.485 at a = −50.
- My data: take the a values from `ANALYSIS_cnt.md` for my 2020 generator. What order could it
  have produced, for single tubes and for bundles?

## C2 Excluded volume and the percolation threshold

- Paper: Onsager's excluded volume of two spherocylinders, averaged over random orientations.
  Why does the threshold density scale with 1/⟨V_ex⟩, and why φ_c ∝ D/L for slender rods?
- Code: `excluded_volume(L, D)`.
- Check: L = 0 gives a sphere of radius D; L/D = 33 gives 1,922 D³.
- My data: compare φ_c for my measured aspect ratio with the 25 ppm in my gels.

## O1 Oxygen: the critical thickness

- Paper: steady diffusion with zero-order consumption in a slab, open on one face. Integrate
  twice, apply the boundary conditions, and find the thickness at which O2 just reaches zero
  at the closed face. Then the slab open on both faces. Then say what changes with
  Michaelis–Menten uptake and why zero order is the conservative case.
- Code: `critical_thickness(D, C0, consumption, faces)`.
- Check: D = 2e-9 m²/s, C0 = 0.2 mol/m³, uptake 1e-2 mol/m³/s gives 0.283 mm (one face) and
  0.566 mm (two faces).
- My data: compare with the numerical solver in `ANALYSIS_oxygen.md` at my cell densities.

## W1 Why a saturated salt fixes the humidity

- Paper: at equilibrium the vapour above a solution has the water's chemical potential.
  Show RH = 100·a_w, then Raoult's law for an ideal solution, a_w = x_water, with the salt
  counted as its ions. Why is the RH constant over a saturated solution as long as solid is
  present (phase rule)?
- Code: `ideal_water_activity(molality, ions_per_formula)`.
- Check: saturated NaCl (6.15 mol/kg) gives 0.8186.
- My data: the measured value for saturated NaCl is about 75.3 % RH, not 81.9 %. Explain the
  gap (osmotic coefficient, activity coefficients), and what it means for my sensor calibration.

## Later units

A regular-solution phase diagram and a small molecular-dynamics code.
