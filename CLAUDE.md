# SimuFLUX: notes for Claude sessions

SimuFLUX is a MINFLUX simulator with two parallel implementations, MATLAB in
`MATLAB/` and Python in `python/`. They are meant to behave identically.
Reference: Marin & Ries, bioRxiv 2025.04.08.647786.

Read these before working on the code or on MINFLUX theory:
- `docs/ALGORITHMS.md`: the forward model, units, PSFs, fluorophores,
  estimators, CRB, the Abberior sequence logic, and a file map.
- `docs/REVIEW_MATLAB_vs_Python.md`: the December 2026 review. It covers
  known bugs in Python and in both versions, with line numbers and suggested
  fixes. Check it before trusting a result.
- `docs/COMPARISON_uiPSF_vs_SimuFLUX_PSF.md`: SimuFLUX's vectorial PSF
  compared with the fitted beam model in `ries-lab/SMAPpy`
  (`src/uipsf/model/{excitation,mask,scanned,confocal}.py`).

Practical points:
- Units are nm, ms and kHz; some comments wrongly say "us".
- MATLAB indices are 1-based (`dim=1:3`, `itr1`); Python indices are
  0-based (`dim=(0,1,2)`, `itr0`).
- Python environment:
  - Install with `pip install -r python/requirements.txt`, but **pin
    `numpy<2.4`**. NumPy 2.4 and later break the estimators and the vectorial
    PSF (review E1).
  - Imports are package-relative: put the parent of the repo on `sys.path`,
    then `import SimuFLUX.python...` (the notebooks use `python.` from the
    repo root).
- MATLAB is not available in the cloud container. MATLAB-side checks are by
  reading the code only.
- Vectorial PSF calculations are slow in Python (about 45 s to build each
  cubic interpolant). For quick logic tests use `PsfDonut2D`/`PsfGauss2D`, or
  set `sim.psfvec = PsfDonut2D()` before `loadsequence`.
