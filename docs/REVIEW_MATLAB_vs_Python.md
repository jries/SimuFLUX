# SimuFLUX code review: MATLAB vs Python consistency and bugs

December 2026, against commit `9499927`. No code was changed; this is a list of
findings.

**How the findings were checked:**
- Every core file was read side by side in both languages.
- Items marked **[verified]** were reproduced by running the Python code.
- MATLAB was not available, so MATLAB-side statements come from reading the
  code.

**Severity:**
- **H**: wrong results or a crash in normal use.
- **M**: wrong in specific, plausible situations.
- **L**: cosmetic or latent.

Algorithm summary: [`ALGORITHMS.md`](ALGORITHMS.md).

## Overall verdict

- The core model is ported faithfully: forward model, fluorophore classes,
  estimator formulas, the vectorial-PSF numerics (pupil sampling, chirp-z,
  Fresnel, polarization, Zernike) and the Abberior sequence logic.
- The Python port still has a number of index and shape bugs that MATLAB does
  not have, and a few that crash in situations MATLAB handles.
- Several issues are shared by both versions. These matter for theory work:
  the unit errors in the abort criteria, the NaN freeze in the Abberior
  recentering, and the unused pinhole-orbit flag (section B).

## 0. Environment (Python) — blocker

| # | sev | finding |
|---|---|---|
| E1 | **H** [verified] | **numpy ≥ 2.4 breaks the package.** `photrate` has shape (n,1), so the estimators do `dr[0] = <size-1 array>` (`est_qLSQiter2D.py`, `est_qLSQiter1D.py`, …) and `psf_vectorial.py:239,296` do `float(np.array([x]))`. NumPy 2.4 turned the deprecated array→scalar conversion into an error: "setting an array element with a sequence". `requirements.txt` is unpinned, so a fresh install gets numpy 2.5 and every sequence fails. Short-term fix: pin `numpy<2.4`. Proper fix: pass 1-D `photrate` (`.ravel()`) and use `float(np.ravel(L)[0])`. |

## A. Python bugs (behaviour differs from MATLAB)

### Simulator core — `python/simulators/simulator.py`

| # | sev | where | finding | fix |
|---|---|---|---|---|
| A1 | **H** [verified] | 427, 431, 433 | **Off-by-one: the last localization is dropped.** `loccounter` is a 0-based index, but `removeempty(loc, loccounter)`, `photch[:loccounter]` and `photbg[:loccounter]` slice up to it, so `maxlocs=10` returns 9 rows. `abortcondition[-1]` also marks the wrong row. | use `loccounter+1` |
| A2 | **H** [verified] | 427–429 | `maxlocs=1` with one pattern gives empty arrays, then `IndexError` on `abortcondition[-1]`. | follows from A1 |
| A3 | **H** [verified] | 437, 481 | **`runSequence(..., repetitions>1)` crashes.** `np.sum(bgphot_est, axis=0)` is 0-d, and `np.concatenate` of 0-d arrays raises. `fl.pos`/`fl.int` are lists padded with `None`, and concatenating them fails as well (343–345, 476–477). | `np.atleast_1d`; trim and stack the fl lists |
| A4 | **H** [verified] | 262–272 | **Wrong z handling for collections.** `posEOD` is 1-D, so `posEOD[:,2]` always raises. The fallback `flposrel[2] -= …` then hits *row* 2, the third fluorophore, instead of the z column whenever there are ≥ 3 fluorophores. Measured: 3 identical fluorophores gave 2532 instead of 2838 counts with a z-pattern. With 1–2 fluorophores in a 2-D array, the z offset goes into `patternpos` instead. That is equivalent for analytic PSFs, but for the vectorial PSF the pinhole is then not descanned in z. It only matters if `pattern.pos` z ≠ 0 or `posEOD` z ≠ 0 (3-D / z-scans). | `flposrel = np.atleast_2d(flposrel)`; `flposrel[:,2] -= pattern.pos[k,2] + posEOD[2]`; `patternpos[2] = 0` |
| A5 | **H** [verified] | 495 | **`make_orbit_pattern("zscan")` returns z = −1, −1.** MATLAB returns −1, +1. | `[[0,0,-1],[0,0,1]]` |
| A6 | **M** [verified] | 216–229 | A `pointdwelltime` list with one value per point is stored 1-D, but `patternscan` indexes `[:,k]` → `TypeError`. A scalar `zeropos` (int) crashes at line 195 before the `isinstance` check. | always `np.atleast_2d(np.asarray(pdt, float))` |
| A7 | **M** [verified] | 544 | `calculateCRBdirect`: `dpdc = np.zeros(len(dim))` is indexed by the absolute dim, so `dim=(0,2)` or `(2,)` → `IndexError`. This is the CRB path for blinking or moving fluorophores. | `np.zeros(3)` |
| A8 | M | 377 | `if k == 1` stores `par` from the *second* localization (MATLAB: first). With `maxlocs=1`, `out.par` stays empty. | `k == 0` |
| A9 | L | 353 | `posgalvo_beforecenter = self.posgalvo` aliases the array, so in-place position updates change it too (MATLAB copies). Only matters with a `positionupdater`, which is used nowhere except old tests. | `.copy()` |
| A10 | L | 688–689 | `np.nanstd` uses ddof=0, while MATLAB `std` uses N−1, so std is smaller by a factor of sqrt((N−1)/N). | `ddof=1` |
| A11 | L | 48 | `flint = np.typing.ArrayLike = None` is a chained assignment that **sets `numpy.typing.ArrayLike = None` globally**. `PatternScan` also declares `time` twice (49, 53). | `flint: np.typing.ArrayLike = None` |
| A12 | L | 845 | `export` opens a file-*open* dialog (`askopenfilename`) instead of a save dialog. | `asksaveasfilename` |
| A13 | L | 375–376 | `fl.int[loccounter]` is allocated (nfl,3) and the (nfl,1) intensities are broadcast into 3 columns. MATLAB stores (loc, nfl). | (nfl,) |

### Sequence simulators — `sim_sequencefile.py`, `sim_sequencefile_abberior.py`

| # | sev | where | finding | fix |
|---|---|---|---|---|
| A14 | **H** [verified] | sim_sequencefile.py:136 | `xest = np.array([0,0,0])` is an **integer array**. Estimates are truncated to whole nm (verified: `xnm = −2, 3, −4, 0, …`), and a NaN estimate raises `ValueError`. | `dtype=float` |
| A15 | M | both, `scoutingSequence` | `self.posEOD = np.array([0,0,0])` is an int array, and the Abberior loop then updates it in place (`posEOD[ed] = …`), so the EOD is quantized to 1 nm. The effect on estimates is small because `xestabs` uses the truncated EOD, but the pattern centring is off. | float |
| A16 | M | sim_sequencefile.py:201–202, abberior:163–164 | `background_estimated` per iteration: when the list has length 2, `lenbe=1`, the test `> 1` fails, and the whole list is passed. | `be[min(itr, len(be)-1)]` if list |
| A17 | M | simulator.py:473 (`appendout`) | `raw` from runs with different pattern lengths (e.g. one run aborted before reaching the centre-probing iteration) cannot be concatenated. MATLAB pads. | pad with −1/0 |
| A18 | M | tools/psf_sequence.py:39 | `psfs[k] = globals()[Mode]` returns the **class**, not an instance (MATLAB `eval` constructs one). A JSON `PSF` section with a non-vectorial Mode therefore crashes. | `globals()[Mode]()` |
| A19 | L | sim_sequencefile.py:401, abberior:375 | `plotpositions`: typo `out.loc.locounter` → `AttributeError`. | `loccounter` |
| A20 | L | `makehexgrid` (both .py) | `np.arange(numpx)` vs MATLAB `0:numpx`: when numpx is an integer, the last column is missing. | `np.arange(np.floor(numpx)+1)` |
| A21 | L | `runSequence(resetfluorophores=True)` | `fluorophores[0].reset()` → `TypeError` fallback; `FlBlinkBleach.reset(time=None)` then also fails (`+= None`). MATLAB has the same problem with a missing `time`. | pass `self.time` |

### Estimators — `python/estimators/`

| # | sev | where | finding |
|---|---|---|---|
| A22 | **H** [verified] | est_qLSQ1_2D.py:6 | `np.sum(pi*patternpos)` has no `axis` and returns a scalar (MATLAB sums columns → [x y z]). The simulator then fails with `len()` of a float. Fix: `axis=0`. |
| A23 | L | est_qLSQiter1D.py, est_qMLE1D.py | `xest[...] = nan` needs an array; a 1-D `photonsi` input gives numpy scalars and crashes. It works only because `photrate` is (n,1). |
| A24 | L | est_qDirectFitBg1D.py | the 2-point branch raises `NotImplementedError`. MATLAB's `q2point` is broken too (undefined `p1`, `p2`, `photons`). |

### Fluorophores — `python/fluorophores/`

Consistent with MATLAB apart from these:

- A25 (L): `FlMoveBleach.posind = 1` is a MATLAB leftover. It is harmless,
  because the code uses `max(0, posind-1)`.
- `FlBleach` uses `<= 0` where MATLAB uses `== 0`. Python is better here; see
  B6.

### Vectorial PSF — `python/psfs/` (from a detailed line-by-line comparison)

| # | sev | where | finding |
|---|---|---|---|
| P1 | **H** [verified] | psf_vectorial.py:37–42 `Interpolator` | **If any query point is outside the PSF grid (±700 nm lateral, ±800 nm axial), *all* points in the call are evaluated with nearest-neighbour** (10 nm steps). MATLAB `griddedInterpolant(...,'cubic','nearest')` does this per point. Verified: an in-grid point at (3,4,0) nm gave 25.1 alone and 0.0 when evaluated together with a far point. Any collection with a distant fluorophore (examples 6, 8, 10), or a fluorophore diffusing off-grid, corrupts the donut-zero region for *every* fluorophore. Fix: mask in-bounds points, cubic for those and nearest for the rest. |
| P2 | **H** | psf_vectorial.py:239, 296 | halfmoon/tophat `float(Lxs)` with the 1-element array the simulator passes → `TypeError` on numpy ≥ 2.4 (see E1). It also fails when `L=None`, because the default becomes the list `[0]`. |
| P3 | M | psf_vectorial.py:212–213 | `normfactgauss` uses `zmid = ceil(nz/2)` as a 0-based index, i.e. the plane at z = +dz, not the focus. The error is 0.08% at dz = 10 nm and grows for coarser dz. Fix: `(nz-1)//2`. |
| P4 | M | library/effField.py:59,62 | `effField` permanently modifies the shared `sys` dict (`zo`, `ns`). `calculatePSFs` also writes `sys['Ei']`, `sys['delshift']` and `sys['Zr']` into `self.parameters['sys']`. MATLAB has value semantics. This is latent with the default yaml, but parameter state leaks between PSF calculations. Fix: `sys = copy.deepcopy(...)`. |
| P5 | M | library/gauss.py:39, phaseramp.py:24 | `np.tile` only works when the modifier comes first in `Ei`; `['circular','phaseramp']` crashes. Fix: broadcast `E*e`. |
| P6 | M | library/field.py:36, modifiers.py:53, stratified.py | stratified media (`strat`) cannot be activated from Python. The complex `er` is assigned into a float array, which drops the resonance guard. |
| P7 | M | — | Not ported: `seidel` (yaml `Wr` is ignored in both versions anyway), `polygon`, `lambda4`, `offset`, `piston`, `effFieldEx`, `effPhase`, `PsfVectorial.loadexperimental` (experimental PSF import) and partial-yaml `loadparameters`. |
| P8 | M | interpolator build | scipy cubic `RegularGridInterpolator` on 141×141×161 takes about 45 s per PSF key. It is also a not-a-knot spline rather than MATLAB's cubic convolution, so values differ slightly. Faster: `ndimage.spline_filter` + `map_coordinates(order=3)`. |
| P9 | L | psf_vectorial.py:276 | pinhole normalization plane `int(round(nz/2))` (banker's rounding) is off by one for some grids. |
| P10 | L | psf_vectorial.py:53–59, library/zernike.py:43 | `Zr=[]`/`None` still appends 'zernike'; a list `Zr` crashes (needs an ndarray). |
| P11 | L | genkey | "vortex0.0" vs "vortex0" key mismatch → unnecessary recomputation. |
| P12 | L | misc | `meshgrid4PSF` is broken but unused; `setpinhole` `offset == list` is ambiguous for arrays; `imagestack` key handling differs; `field.py` debug `imshow(…, [min,max])` passes the range as `cmap`; complex64 in parts of the pupil maths (≈ 2e-8 relative, negligible). |

## B. Issues in **both** versions (MATLAB and Python behave the same)

These are the most relevant for theory work.

| # | sev | where | finding |
|---|---|---|---|
| B1 | **H** [verified in Py] | SimSequencefileAbberior.m:130–146 (py 183–201) | **NaN freeze of the recentering.** After any invalid localization (CFR abort), `xestabs = [NaN NaN NaN]`. Later iterations overwrite only their own dims, e.g. xy, so z stays NaN. The test `~any(isnan(xestabs))` then blocks **every later EOD and galvo recentering** for the rest of that `runSequenceintern`. Verified: after the first invalid row the EOD stays constant and the tracking error grows to 70–90 nm. This affects tracking and imaging with `ccrLimit` (examples 3, 10, 11). Fix: test `isnan(xesth)` instead, or reset `xestabs` per iteration. |
| B2 | **H** | SimSequencefile*.m:94/144, py same | **Background-abort threshold is off by 1000×.** `minphot = bgcThreshold[Hz] · patterntotaltime[ms] · 1e-6`, which should be `1e-3`. With bgcThreshold = 30 kHz and 0.5 ms, minphot is 0.015 instead of 15 photons. `abortphot` (end of a trace after bleaching or blinking off) then triggers only on zero photons, so traces run on in background. |
| B3 | M | same files | `maxOffTime = seq.maxOffTime·1e6 % to us`, but simulator time is in ms, so it should be `1e3`. The defaults (3 ms / 20 ms) apply only when the JSON says "unspecified", which all bundled JSONs do. |
| B4 | M | Simulator.m:56, getAbberiorPattern.m:9–13 | **`pinholeorbit` is stored but never used.** "phl" iterations are simulated as an ordinary EOD orbit of the excitation PSF (vortex/ring) with a *fixed* pinhole, and estimated with `est_pinholeorbit = −GaussLSQ(σ = 190/130)`. Real pinhole-orbit physics (detection moving with the pattern) is not modelled. |
| B5 | M | est_GaussLSQ1_2D.m:5 (py: `len(args)>0`) | The centre-point correction `(K+e^{L²/8σ²})/K` is dead code: the test is `nargin>5`, but the function has 5 inputs. With a centre measurement (e.g. Imaging_2D itr 0, ccrLimit 2) the Gaussian or pinhole-orbit estimate is scaled by about K/(K+e^{Ls2}), roughly 0.8. The formula itself is correct (checked analytically). Fix: `nargin>4`. |
| B6 | M | FlBleach / FlBlinkBleach `intensity` | `Io = min(I_det, remaining)` compares *detected* with remaining *emitted* photons, then subtracts `Io/phfac`, which can go negative. In MATLAB `FlBleach` the check is `==0`, so a negative budget yields negative intensities. Python uses `<=0`. Correct: `Io = min(I_det, remaining·phfac)`. |
| B7 | M | FlBlinkBleach `measure` | after `extendblinkingtrace` the local `trace` is not refreshed, so after a large time jump (dead times, a new localization) the while-loops can run past the old trace end → index error. |
| B8 | M | SimSequencefile*.m:153 (`efo`) | `out.loc.efo = out.loc.eco/(…)` recomputes the **whole column** each time with the current iteration's dwell times and repetitions, so earlier rows get the wrong normalization when iterations differ. |
| B9 | L | Simulator.m:249 ("background" component) | passes `scanout.par.patternpos`, the default [0 0 0], not the generated orbit (the estimator branch uses `par.pattern.pos`). Not used by current estimators. |
| B10 | L | PsfDonut2D.m:18 | `io=io*phfac` is a **matrix** product (should be `.*`), so it errors with ≥ 2 fluorophores and a z-pinhole (`sigmaz>0`). Python is correct. |
| B11 | L | makeNPC | `rotation` truncates the angle range (fewer copies) instead of rotating the structure. |
| B12 | L | est_donutLSQ1_2D | `background` is subtracted in counts from `photrate` (counts/ms); this is only consistent for dwell = 1 ms. Unused in the examples (bg = 0/false). |
| B13 | L | comments | dwell times are in ms (comments say "us"), `makediffusion dt` is in ms, and `switchpar.tonsmlm/toffsmlm` are in ms (comment: µs). |
| B14 | L | PsfVectorial (both) | detection/pinhole PSF computed at λ_exc (`sys.lo`), while the pinhole diameter uses `loem` (possibly intended). The pinhole kernel uses `opt.pixSize` while the PSF grid uses `addpar.dr`. `beadsize` uses meshgrid order. The AU-based pinhole is not resized after `setpar(NA/loem)`. |
| B16 | **H** (physics) | library `field.m:55`, `field.py` | **E_z of the vectorial focal field is too small by n_imm.** The code writes `E_z = tp·sinθ_imm/ns`, but the correct value is `tp·sinθ_s = tp·nm·sinθ_imm/ns`, so \|E_z\|² is low by 1.98 (silicone) or 2.3 (oil). Found and unit-tested by SMAPpy's uiPSF oracle tests (`tests/uipsf_tests/test_excitation.py`); confirmed here by reading the code. It affects donut and top-hat zero shapes. Fix: multiply by `sys.nm`. See [`COMPARISON_uiPSF_vs_SimuFLUX_PSF.md`](COMPARISON_uiPSF_vs_SimuFLUX_PSF.md). |
| B17 | M | PsfVectorial (both) | `calculatePSFs` overwrites `sys.Ei`, so the yaml's Gaussian fill (`gauss`, `wa`) is never applied: every vectorial PSF has a flat pupil. `beadsize` convolves only the excitation PSF, before the pinhole factor; physically the product should be convolved. |
| B15 | L | MATLAB only | `est_abberior_debiased.m` is unfinished (calls `asdf`); `PsfVectorial.savePSF/loadPSF/plotprofile/showpsf` reference nonexistent properties; `phasepattern+L` with a char pattern adds numerically. |

## C. Examples and notebooks

See section C2 below (added after the notebook comparison).

## Suggested order of fixes (Python)

1. Pin `numpy<2.4` now (E1), then make `photrate` 1-D and remove the scalar
   conversions.
2. P1 (Interpolator), A1–A3 (localization bookkeeping), A14 (int xest), A4
   (z handling), A5 (zscan), A22.
3. Shared-logic bugs in both languages: B1 (NaN freeze), B2/B3 (units), B5,
   B6.
4. The rest.
