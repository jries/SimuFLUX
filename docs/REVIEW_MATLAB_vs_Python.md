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

MATLAB `examples/*.m` compared with `python/examples/*.ipynb`, cell by cell.
The notebooks were run headless on a copy of the repo.

### C0. Running the notebooks

- With numpy ≥ 2.4 every notebook fails at its first estimator or PSF call
  (E1). With numpy 2.2/2.3, ex1, 2, 2b, 2c, 2d, 3, 5, 5b, 6, 7, 8 and 10 run
  through. Most print RuntimeWarnings when estimators diverge.
- ex4 (grid search, 3×3×3×25 runs) and ex11 take longer than 25 min; their
  first cells run.
- All notebooks except 2c, 2d and 6 declare the kernel `expansion` in their
  metadata. Headless `nbconvert` needs
  `--ExecutePreprocessor.kernel_name=python3`.

### C1. Python core bugs that the examples expose

The examples confirm A1 (last localization dropped: per-channel means divide by
999 for 1000 locs), A5 (zscan: ex2 "3D tophat" at z=+20 nm gives a −20 nm z
bias, z is never localized), A8 (`k == 1`) and P11 (the PSF cache key mismatch
recomputes the vectorial PSF on every `imagestack` call in ex2, 2b, 2c). New:

| # | sev | where | finding | fix |
|---|---|---|---|---|
| C1 | L | `psf_vectorial.py` `setpinhole(lambda_nm, AU, …)` | `lambda_nm` is ignored. Calls like `setpinhole("AU", 1)` (ex2) pass `lambda_nm="AU"` and only work by accident. | keyword-only args |

### C2. Notebook bugs (Python only)

| # | sev | notebook | finding |
|---|---|---|---|
| C2 | M | ex11 `getmsd` | Lags run 0..maxd−1 (MATLAB 1..maxd). Lag 0 becomes 0 via `except ValueError`, so the MSD is shifted by one dt. D survives, but the offset `sqrt(fp[1])` is NaN. |
| C3 | M | ex11 | 1-based ports: `filter[indlost:]=False` should be `[indlost+1:]`; `indlosta > locLimit-10` is off by one; the lost-track window `jump[indlost-lenwin+3:indlost+3]` is one localization early (MATLAB `indlost-lenwin+4:indlost+3`). `ax.set_title('laserpower')` targets the wrong axes. |
| C4 | M | ex7 Gauss section | Runs `seq=["donut","estimatorGauss"]` (MATLAB `{"gauss",…}`): the Gauss estimator gets donut data. |
| C5 | M | ex4 Eilers cell | `brightness = photonse[q]*((t_on+t_off)/t_on)` uses the leftover grid-loop `t_on/t_off` (0.1/0.1) instead of `t_one/t_offe`: brightness ×2 instead of ×1.1. Also magic factors (`100/411*100/41`). |
| C6 | L | ex2b | `midp=int(np.ceil(n/2))` copies MATLAB's 1-based index: one slice past focus for odd n (use `n//2`). |
| C7 | L | ex5, ex10 | ex5 `set_title("stepping")` lands on the previous axes. ex10 legend order does not match plot order; scale bar says "50 µm" instead of 50 nm. |
| C8 | L | ex5b | `rmsec=rmse` aliases instead of copying. |
| C9 | L | `python/examples/Imaging_2D.json` | `Mode.dim` was converted to 1 as if it were an index; it is the Abberior "2D" flag and should be 2. Nothing reads it. |

### C3. Example bugs in both versions

| # | finding |
|---|---|
| C10 | ex2 "Zero offset": sets `psf_vec.zerooffset`, but the sequence uses `psf_vec2` (`donut_misaligned`), so the offset has no effect. The output is identical to "misaligned phase plate". |
| C11 | ex11 "better estimator": the estimator is edited and then `makepatterns()` rebuilds `sim.estimators` from the sequence, so the standard estimator runs again. In MATLAB, after `par(1)=[]` the arguments become `{L,false,probecenter}`, so `iter=probecenter`. |
| C12 | `scan_fov` restores the fluorophore position only when `display=True`. |
| C13 | ex5 vibrations: `sin(f*t)` with t in ms is an angular frequency but is labelled kHz. |

### C4. MATLAB-only example bugs

| # | finding |
|---|---|
| C14 | ex11: `savepath` is commented out, but `savefig/saveas([savepath filesep …])` remain, which calls the built-in `savepath` (writes `pathdef.m`). |
| C15 | ex11 MSD check tests `isnan(msdfl)` (the accumulator) instead of `msdhf`. |
| C16 | ex2d: `if ~exist("psf_vecpp","var") psf_vecph=PsfVectorial;` checks the wrong name; fails if ex2c ran first in the same workspace. |

### C5. Parameter differences between MATLAB and Python examples

These change the numbers, so MATLAB and Python figures are not directly
comparable:

- **ex1:** fluorophore `[10 5 0]` (M) vs `[10 0 0]` (P); `orbitpoints` 6 vs 4.
- **ex2:** misaligned pinhole `AU=0.8, offset=[360,0]` (M) vs `AU=1, [150,0]`
  (P); 3D-tophat fluorophore z = −20 (M) vs +20 (P).
- **ex2b:** Python adds coma and oblique astigmatism; Python `scan_fov` drops
  `maxlocs` (1000 instead of 5000 locs); Python writes PDFs to the cwd.
- **ex3:** `Imaging_2D.json` (M) vs `Imaging_3D.json` (P). Summary filter: M
  uses the last |headstart| iterations, P only `itr==max(itr)`. The Python
  summary prints an sCRB of about 1.7e10 nm for the Abberior simulator (to
  check).
- **ex4:** laser power 30 (M) vs 100 (P). M's "std vs repetitions" loops over
  three laser powers and plots std with CRB; P uses one and plots std/sCRB.
  Python adds a t_on/t_off grid and an Eilers et al. 2018 comparison.
- **ex5:** photon budget 100000/25000 (M) vs 25000/5000 (P) for
  diffusion/stepping. Vibrations: M sets `beadradius=60e-9`, P does not;
  amplitude 10 vs 5 nm; repetitions 1 vs 10.
- **ex7:** plotted quantity bias (M) vs pos (P); background `brightness/50` vs
  `/20`; P omits the "bg, conventional" curve.
- **ex10:** imager D = 50 (M) vs 30 (P) µm²/s; toff scan 12 values 0.1–500 s
  vs 9 values 0.5–200 s.
- **ex11:** Python uses linear instead of nearest interpolation for `xfl/yfl`
  (commented) and saves no figures.
- **ex2c, ex2d, ex6, ex8:** match.
- **Python only:** ex5b (trackable D range for a modified Tracking_2D, an
  early version of ex11). **MATLAB only:** `test1_sampling_PSF.m` (PSF pixel
  size vs accuracy; needs cwd=`MATLAB/` and `donut2nmpixelprofile.mat`).

### C6. Settings and sequence files

- `settings/PSFvectorial2D.json`, `settings/defaultestimators.json`: only
  `dim [1,2]` → `[0,1]`, which is correct.
- `default_microscope.yaml`: Python adds `addpar: {dr: 1e-8, dz: 1e-8}`,
  equivalent to MATLAB's fallback to `opt.pixSize`.
- `Imaging_3D.json`, `Tracking_2D.json`, `Tracking_3D.json` are identical.
  The root `Tracking_2D.yaml` duplicates `Tracking_2D.json` with comments and
  is not referenced.

## Suggested order of fixes (Python)

1. Pin `numpy<2.4` now (E1), then make `photrate` 1-D and remove the scalar
   conversions.
2. P1 (Interpolator), A1–A3 (localization bookkeeping), A14 (int xest), A4
   (z handling), A5 (zscan), A22.
3. Shared-logic bugs in both languages: B1 (NaN freeze), B2/B3 (units), B5,
   B6.
4. Notebook fixes: C2–C5, C10, C11; restore the comparable parameters in C5
   where the difference was not intended.
5. The rest.
