# Plan: tensile modulus, CNT percolation, field alignment

2026-12-21. Two builders work in parallel on disjoint files (A: steps 1–4, B: steps 5–10).
Read `CLAUDE.md` first and follow it. Do not commit or push; the main session reviews and commits.

Shared rules for both builders:
- Do NOT touch: `STUDY.md`, `src/biophys/study.py`, `tests/test_study.py`, `study/`, `README.md`,
  `data/sources.py`, `data/manifest.json`, `src/biophys/io.py`, `pyproject.toml`, or files owned
  by the other builder.
- Python: run with `/tmp/claude-0/s/528645389306/scratchpad/venv/bin/python` (package installed
  editable; data already in `data/raw/`). `pytest -q` must stay green; `ruff check src scripts tests`
  clean for your files.
- Loaders for new files go in your own module (import `RAW` and `_read_csv` from `biophys.io`).
- Every model function: docstring with source (author, year, DOI or book) and validity range, and
  a hand-checked test. Never cite a number or source you did not verify; if a parameter is not
  sourced, expose it as an assumed range and say "assumed" in code and write-up.
- Write-ups follow Fabian's writing rules (CLAUDE.md, global rules): first person as Fabian,
  IMRaD headings, numbers not adjectives, no banned words (comprehensive, robust, novel,
  leverage, crucial, seamless, etc.), no em-dashes, no bold in body text, hedge to the evidence,
  end with a Declarations section stating Claude Code assistance. Every number in the write-up
  comes from the script's JSON output.
- Report back: files written, key numbers, anything uncertain or unsourced.

## Builder A: tensile modulus (hydrogel)

Files owned: `src/biophys/tensile.py`, `scripts/tensile_analysis.py`, `tests/test_tensile.py`,
`docs/tensile_results.json`, `docs/figures/tensile_*.png`, and a new "Tensile" subsection plus
table rows in `ANALYSIS_hydrogel.md` (edit only: add a Results subsection "Tensile modulus",
update Methods with one paragraph, update the Limitations bullet about tensile and the "Next"
list item 1; keep everything else).

1. Data: `data/raw/tensile_mts_{1_A,1_B,1_C,2_A,2_B,2_C}.xlsx`. Sheet "Test Report" holds
   results (rows ~33–52: "Tensile Strength" kPa, "Maximum Load" N, "Nominal Strain at Peak"
   mm/mm, "Test Rate" mm/min). Sheet "Sheet2" holds the curve: displacement mm (col 3), force µN
   (col 4), header rows first. Group 1 = 1 week after 24 h crosslinking, group 2 = 3 weeks
   (from Fabian's notebook legend). Cross-sections (mm, width × thickness, from Fabian's
   `Tensile Data R.Rmd`): 1A 3.55×2.92, 1B 3.890×3.08, 1C 3.6×3.05, 2A 3.6×3.05, 2B 3.8×3.34,
   2C 3.6×3.05.
2. Gauge length L0 = displacement at maximum load / nominal strain at peak (report values).
   Check: UTS = max load / area reproduces the reported tensile strength (66, 78.6, 70.5, 48.8,
   39.1, 22.1 kPa) within ~2 %; if not, report the mismatch.
3. Engineering strain = displacement / L0; stress = force / area. The force signal has offsets
   and noise near zero (±0.5 N early on); zero the force with the median of the first points
   before loading starts, smooth lightly (rolling median), and say exactly how. Young's modulus
   E from a linear least-squares fit of stress vs strain over 0.02–0.08 strain (also report the
   secant modulus between 0.05 and 0.10, which the MTS method was set to compute). Shear modulus
   G = E/3 (incompressible). Chain density via `biophys.network.chain_density` (affine and
   phantom, T = 298.15 K assumed). Compare G with the rheometer G′ (Control group,
   `docs/hydrogel_results.json`) as a ratio. Do NOT implement a neo-Hookean fit (that is
   Fabian's study unit H1).
4. Figure `docs/figures/tensile_stress_strain.png` (curves to peak, both groups). Tests:
   gauge-length arithmetic on a hand example, linear-fit modulus on synthetic data, UTS
   reproduction on the real files (skip if data missing).

## Builder B: CNT percolation and field alignment

Files owned: `src/biophys/percolation.py`, `src/biophys/alignment.py`,
`scripts/cnt_analysis.py`, `tests/test_cnt.py`, `docs/cnt_results.json`,
`docs/figures/cnt_*.png`, `ANALYSIS_cnt.md` (new).

5. Data: `data/raw/cnt_length.csv`, `data/raw/cnt_diameter.csv` (ImageJ "Length" column, units
   unknown: nm or pixels; use only the dimensionless aspect ratio L/D from the means, and also
   the distribution of L / mean D). `data/raw/hydrogel_IV.xlsx` (Voltage, then current columns
   for Si, Control on Si, SDS on Si, PF108 on Si, CTAB on Si; Fabian's own Resistance and
   Conductance rows sit in columns 9–14; recompute conductance from a linear fit of I vs V and
   compare with his values).
6. Excluded-volume percolation for randomly oriented slender rods (Balberg, Anderson, Alexander
   & Wagner 1984, Phys Rev B 30:3933; Bug, Safran & Webman 1985): <V_ex> ≈ (π/2) L² D for
   isotropic orientation, critical density N_c <V_ex> ≈ 1.4 in the slender limit, so
   φ_c ≈ 0.7 D/L. Verify the constant against the source if you can reach it; otherwise state
   the formula as the commonly used slender-rod estimate and give it as a range.
7. Monte Carlo check in `percolation.py`: soft-core spherocylinders (or line segments with
   contact distance D) placed uniformly with random orientation in a cube, periodic in x,y,
   spanning in z; cluster by union-find using segment–segment minimum distance < D; estimate
   percolation probability vs number density for at least two box sizes at aspect ratio ~33
   (and one higher, e.g. 100) and report N_c <V_ex>. Keep runtime under ~2 minutes total.
   Test: segment distance function on hand cases; percolation probability → 0 and → 1 at the
   extremes.
8. Compare with the gels: 25 ppm SWCNT (mass, Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802)
   → volume fraction using densities (gel ~1.0 g/cm³; SWCNT density as an assumed range
   1.3–1.5 g/cm³). Report φ/φ_c for the measured aspect ratio and for individual HiPco tubes
   (assumed L/D range ~100–1000). State what this means for the conductivity rise (ionic Ca²⁺
   and surfactant contributions versus a nanotube network) as a hypothesis.
9. Field alignment in `alignment.py`:
   - Rod orientation energy in a field, U(θ) = −a·kT·cos²θ. Report a = U_max/kT for the magnetic
     case U = Δχ V B²/(2 μ0) (Δχ = volume susceptibility anisotropy, SI). Δχ for SWCNT: only
     use a value with a verified source (search PubMed / web via what you have); if none is
     verified, sweep an assumed range and say so. V = (π/4) D² L per tube or per bundle.
     Report B needed for a = 1 and a = 10 for individual tubes and for bundles (L, D ranges).
   - Rotational diffusion of a slender rod, D_r = 3 kT ln(L/D) / (π η L³) (Doi & Edwards 1986,
     slender-rod limit; state the end correction is ignored); alignment time ~ 1/(6 D_r) scaled
     by 1/a when a > 1 (say this is an order-of-magnitude estimate). Viscosity of 4 % alginate
     before gelation: assumed range 1–10 Pa·s unless you verify a source.
   - Do NOT implement the Boltzmann order parameter S(a) = <P2(cos θ)> (Fabian's study unit).
   - Diamagnetic levitation of water: required B·dB/dz = μ0 ρ g / |χ_water|, χ_water =
     −9.035e-6 (SI, verify the value). Expected ~1.36e3 T²/m. Compare with a 1 T magnet whose
     field falls over 1–3 cm (B·dB/dz ≈ B²/Δz).
   - Excluded-volume consequence of alignment: for perfectly aligned rods the L² term vanishes
     (state the result from Balberg et al. qualitatively and only quantify if sourced).
10. `ANALYSIS_cnt.md`: Introduction (the 2020 field generator after Cherukuri's Teslaphoresis,
   aligning HiPco SWCNT in alginate; conductivity data from the 2019 paper), Methods, Results
   (percolation tables, MC figure, I–V conductances, alignment energy and time tables,
   levitation check), Discussion, Limitations, Next, Declarations. Figures:
   `docs/figures/cnt_percolation_mc.png`, `docs/figures/cnt_alignment.png`.
