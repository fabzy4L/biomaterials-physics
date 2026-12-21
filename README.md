# biomaterials-physics

Physics models run on my own biomaterials data: the SWCNT–alginate hydrogels from my PhD, and
later bioink extrusion, oxygen limits in tissue constructs, field alignment of nanotubes and a
humidity-sensor calibration. Fabian Alvarez-Primo.

| Project | State | Write-up |
|---|---|---|
| Hydrogel network physics (rubber elasticity, thermoelasticity, tensile modulus, degradation kinetics) | first pass done | [ANALYSIS_hydrogel.md](ANALYSIS_hydrogel.md) |
| Bioink extrusion and gelation | extrusion done; gelation next | [ANALYSIS_bioink.md](ANALYSIS_bioink.md) |
| CNT percolation and field alignment | first pass done | [ANALYSIS_cnt.md](ANALYSIS_cnt.md) |
| Oxygen limit in tissue constructs | first pass done | [ANALYSIS_oxygen.md](ANALYSIS_oxygen.md) |
| Micrograph toolkit (pore segmentation, SEM electron range) | first pass done | [ANALYSIS_micrograph.md](ANALYSIS_micrograph.md) |
| Humidity sensor calibration (ESP32) | first pass done | [ANALYSIS_humidity.md](ANALYSIS_humidity.md) |

## Data

Raw data stays in [DATA_ANALYTICS](https://github.com/fabzy4L/DATA_ANALYTICS) and is fetched at a
pinned commit, with checksums, into `data/raw/` (git-ignored): see `data/sources.py`.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
python scripts/fetch_data.py          # download and verify
python scripts/hydrogel_analysis.py   # numbers -> docs/hydrogel_results.json, figures -> docs/figures/
python scripts/bioink_analysis.py     # numbers -> docs/bioink_results.json
python scripts/tensile_analysis.py    # numbers -> docs/tensile_results.json
python scripts/cnt_analysis.py        # numbers -> docs/cnt_results.json (about 30 s)
python scripts/oxygen_analysis.py     # numbers -> docs/oxygen_results.json
python scripts/humidity_analysis.py   # numbers -> docs/humidity_results.json
python scripts/micrograph_analysis.py # needs SEM frames in data/sem/ (from Drive; see data/sem_manifest.json)
pytest -q
```

## Study track

[STUDY.md](STUDY.md): the derivations behind each model, worked by me, with checks in
`tests/test_study.py`.
