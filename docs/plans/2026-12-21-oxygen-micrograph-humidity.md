# Plan: oxygen limit, micrograph toolkit, humidity sensor

2026-12-21. Three builders in parallel on disjoint files (C: oxygen, E: micrographs, F: humidity).
Read `CLAUDE.md` first and follow it. Do not commit or push; the main session reviews and commits.

Shared rules (same as `2026-12-21-tensile-percolation-alignment.md`):
- Do NOT touch: `STUDY.md`, `src/biophys/study.py`, `tests/test_study.py`, `study/`, `README.md`,
  `data/sources.py`, `data/manifest.json`, `src/biophys/io.py`, `pyproject.toml`, other builders'
  files, or any existing ANALYSIS file.
- Python: `/tmp/claude-0/s/528645389306/scratchpad/venv/bin/python` (package installed editable;
  pinned data in `data/raw/`). Install extra packages into that venv only if needed (e.g.
  scikit-image) and say so. `pytest -q` green; `ruff check` clean on your files.
- Every model function: docstring with source (author, year, DOI or book) and validity range;
  hand-checked tests. Verify any literature constant you cite (PubMed tools or web, whatever you
  have); otherwise expose it as an assumed range and say "assumed" in code and write-up. Never
  invent a source, number or DOI.
- Write-ups: first person as Fabian ("Fabian Alvarez-Primo, 2026-12-21." under the title),
  IMRaD headings (Introduction, Methods, Results, Discussion, Limitations, Next, Declarations),
  numbers not adjectives, no banned words (comprehensive, robust, novel, leverage, crucial,
  seamless, significant as praise, etc.), no em-dashes, no bold in body text, hedge to the
  evidence. Declarations: prepared with Claude Code (Anthropic) as an assistant. Every number
  comes from the script's JSON output. Computational results are estimates, never "validated".
- Report back in under 300 words: files, key numbers, what is sourced (DOI) vs assumed, doubts.

## Builder C: oxygen limit in tissue constructs

Files: `src/biophys/oxygen.py`, `scripts/oxygen_analysis.py`, `tests/test_oxygen.py`,
`docs/oxygen_results.json`, `docs/figures/oxygen_*.png`, `ANALYSIS_oxygen.md`.

1. Model: steady 1D reaction-diffusion of O2 in a cell-laden hydrogel slab, D C'' = ρ q_max
   C/(K_m + C), surface at C0 (one face open, other face no-flux; also the two-face case).
   Solve numerically (scipy `solve_bvp` or a finite-difference Newton solver). Output: profile,
   minimum O2, and the critical thickness where C falls to a set hypoxic threshold (assumed,
   state it, e.g. 1 % of C0 or a pO2 value) as a function of cell density.
   Do NOT implement the closed-form zero-order critical thickness L_c = sqrt(2 D C0 / (ρ q)):
   that is Fabian's study unit O1. The numerical solver must stand on its own.
2. Parameters, each sourced or labelled assumed: D_O2 in alginate gel at 37 °C; C0 for
   air-saturated medium at 37 °C; per-cell O2 consumption q_max for cardiomyocyte-like cells
   and for fibroblasts; K_m. Report ranges.
3. Fabian's constructs: cast SWCNT-alginate discs ~1 mm deep, 8 mm diameter, seeded on top with
   AC16 cardiomyocytes at 2e5 cells/mL, viability 80 ± 5 % (PF108) vs 92 ± 8 % (alginate) at
   72 h (Alvarez-Primo et al. 2019, doi:10.3390/ijms20194802); printed filaments ~2 mm wide
   (doi:10.1016/j.matlet.2020.127382). `data/raw/cell_viability_1.csv` and `_2.csv` are his
   live/dead percentages for ZnO/TiO2 alginate gels (wound-healing paper,
   doi:10.2147/IJN.S255937); load them and report, but do not over-interpret.
   Questions: were his 1 mm constructs O2-limited at 2e5 cells/mL (seeded on top versus
   encapsulated)? At what cell density would a 1 mm and a 2 mm construct become hypoxic? Compare
   with tissue-like densities (assumed ~1e8 cells/mL, say so).
4. Figures: O2 profiles at several densities; critical thickness vs cell density with his
   construct sizes marked.

## Builder E: micrograph toolkit (with SEM electron range)

Files: `src/biophys/micrograph.py`, `src/biophys/sem.py`, `scripts/fetch_sem.py`,
`scripts/micrograph_analysis.py`, `tests/test_micrograph.py`, `data/sem_manifest.json`,
`docs/micrograph_results.json`, `docs/figures/micrograph_*.png`, `ANALYSIS_micrograph.md`.
Images go in `data/sem/` (git-ignored); never commit images.

5. Find Fabian's SEM images in his Google Drive with the Drive tools you have. Start from these
   folders (ids): `12TJSR4zDbRBuNmpMvoCEBGPJl1liSBGE` (DissertationDataImages),
   `1Diem-bNn6ExTbByt0zCdww22QX8w3HO4` and `15B5NHp9ET8CS2CX1EO4IOHEVpMA6SuPY` (Dissertation Data
   Images), `1X-k3ctCphTmdh-VtFNG73Q_IVb2Jbukq` (Dissertation Images),
   `114To01JM1YEb_4kjyIlt8ms9vuLZIWgC` (Dissertation Figures). Search with
   `'<id>' in ancestors and mimeType contains 'image/'` and titles mentioning SEM, pore,
   cross-section, PF108, CTAB, SDS, control. Read-only: never edit, move or share anything in
   Drive. Download the SEM images of the SWCNT-alginate gels (and the printed scaffolds if
   present) to `data/sem/`; record in `data/sem_manifest.json` each Drive file id, title,
   size and SHA-256. Keep the download list short (aim for at most ~20 images); prefer raw SEM
   frames (Hitachi S-4800 TIFF/JPG, ideally with the scale bar or a `.txt` sidecar with pixel
   size) over composed figures. Avoid loading image bytes into your own context more than
   needed. If no SEM images are found, say so and build the toolkit on a synthetic test image.
6. Toolkit (`micrograph.py`): read image, find the scale (sidecar pixel size if present,
   otherwise detect the scale bar or take a pixel size as an argument), segment pores
   (Otsu or local threshold, small-object removal, distance-transform watershed), and report
   equivalent-circle pore diameters, area fraction of pores, and their distributions. Tests on
   synthetic images with known circles. Compare his gels' mean pore diameter with the paper's
   ImageJ value for PF108 (241.36 µm) if the right images are found; state the difference and
   its likely cause (threshold choice, 2D section of freeze-dried 3D pores).
7. `sem.py`: Kanaya–Okayama electron range R = 0.0276 A E^1.67 / (Z^0.889 ρ) µm (E in keV, ρ in
   g/cm³; Kanaya & Okayama 1972, J Phys D 5:43; verify the constants). Effective A and Z for a
   mixture by mass-fraction weighting (state the averaging rule used). Report the range at
   12 kV (his imaging voltage) in dried alginate, in a Au/Pd coating, and in carbon, and the
   coating thickness compared with the range. Test against a hand calculation.

## Builder F: humidity-sensor calibration

Files: `src/biophys/humidity.py`, `scripts/humidity_analysis.py`, `tests/test_humidity.py`,
`docs/humidity_results.json`, `docs/figures/humidity_*.png`, `ANALYSIS_humidity.md`.

8. Data: `data/raw/humidity_sensor_lm.nb.html` is Fabian's R notebook. It prints the data frames
   it used (`Relative.Humidity.Giselle`, `Nonparametric.study.Giselle`, the 90–150 min subset)
   inside its HTML output. Recover the readings by parsing the printed tables (R notebook output
   is embedded as text/JSON in the HTML); document exactly where in the HTML they come from.
   If they cannot be recovered, stop and report. The raw readings came from a collaborator:
   refer to them by role ("a collaborator") and never by name in code, output or write-up.
9. Physics: reference RH of saturated NaCl and MgCl2 at 25 °C (Greenspan 1977, J Res NBS 81A:89;
   verify: about 75.29 % and 32.78 %) and their temperature dependence from the same source if
   you can verify it. Fit a first-order approach to equilibrium RH(t) = RH_eq + (RH_0 − RH_eq)
   exp(−t/τ) to the 0–150 min readings for each salt; report τ and RH_eq with uncertainty, and
   whether 90 min was long enough (fraction of the step remaining). Two-point linear
   calibration (gain and offset) from the two salts, with propagated uncertainty, and the
   sensor's error at each salt before and after calibration. Reproduce his notebook's means,
   error and RMSE for n = 7 as a check.
   Do NOT derive or code water activity from Raoult's law or the colligative relations: that is
   Fabian's study unit W1.
10. Write-up `ANALYSIS_humidity.md`: the sensor was an Arduino/ESP32 readout (Fabian's own build);
    sensor model unknown unless the notebook names it.
