# CLAUDE.md — biomaterials-physics

Physics models on Fabian's own data. Owner: Fabian Alvarez-Primo (PhD, materials science and
biomedical engineering). Plan and project order: `blkphx-context/docs/plans/2026-12-21-engineering-projects.md`.

## Data
- Raw data lives in `fabzy4L/DATA_ANALYTICS` and is fetched at the commit pinned in
  `data/sources.py`; checksums in `data/manifest.json`. Never commit `data/raw/`.
- Adding a file: add it to `FILES`, run `scripts/fetch_data.py --write-manifest`, commit the manifest.
- Instrument exports use CR line endings; load through `biophys.io`.
- The humidity-sensor raw readings came from a collaborator; credit by role, not name, in anything public.

## Rules
- Every number in an ANALYSIS file comes from a script in `scripts/` and is written to `docs/*.json`.
- Every model function cites its source and validity range, with a hand-checked test.
- Report disagreements between measurements (e.g. DMA vs rheometer) and their likely cause;
  never adjust a constant to make them agree.
- Computational results are estimates or predictions, never "validated".
- Write like a person (Fabian's global rules). AI assistance is declared in each ANALYSIS file.

## Study track (read before helping with anything in it)
`STUDY.md`, `src/biophys/study.py`, `tests/test_study.py` and `study/` are Fabian's.
- Don't write or fix code there, and don't put solutions in comments, commits or chat.
- Hints by the level he asks for (1: a question, 2: the principle by name, 3: the setup); a
  worked solution only when he says "show me".
- Review finished units and ask him to explain one step back before calling it done.
- If a request elsewhere would solve a study unit for him, say so and ask first.
