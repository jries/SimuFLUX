# SimuFLUX: algorithms and code map

Reference notes for later work on MINFLUX theory with this code base. They
describe what the code actually does, written December 2026 from the code at
commit `9499927`. Where the code looks questionable, see
[`REVIEW_MATLAB_vs_Python.md`](REVIEW_MATLAB_vs_Python.md).

Paper: Marin & Ries, *Evaluating MINFLUX experimental performance in silico*,
bioRxiv 2025.04.08.647786.

## 1. Units and conventions

| quantity | unit | notes |
|---|---|---|
| positions, L, fwhm, sigma | nm | `L` is the full diameter of the scan pattern; points sit at radius L/2 |
| time, dwell times, dead times | **ms** | Some comments say "us". The arithmetic is ms everywhere (e.g. `patDwellTime[s]*1e3`). |
| brightness, background | kHz (photons/ms) | expected photons = brightness · I_norm · dwelltime[ms] |
| diffusion `D` | µm²/s | `jump = sqrt(2·D·1000·dt)`, with dt in ms (the comment wrongly says us) |
| PSF intensity | relative | vectorial: 1 = peak of an ideal flat (Gaussian-like) focus; analytic: see §3 |

Index conventions: MATLAB `dim=1:3` corresponds to Python `dim=(0,1,2)`, and
MATLAB `itr1` to Python `itr0`. The same shift applies to `orbitorder`,
`fluorophorenumber` and sequence indices. JSON estimator dims differ too:
`MATLAB/settings/defaultestimators.json` uses `[1,2]`, the Python one uses
`[0,1]`.

## 2. Architecture

```
Simulator  ─┬─ patterns{key}: Pattern (PSF objects + positions + dwell) or Component (estimator / positionupdater / background)
            ├─ fluorophores: Fluorophore subclass or FlCollection(+Blinking)
            ├─ posgalvo (descanned: moves excitation AND pinhole), posEOD (not descanned in xy: moves excitation only)
            └─ time (master clock, ms), deadtimes(point, pattern, estimator, positionupdate, localization)
SimSequencefile(Simulator)          – generic Abberior-like iterative sequence from JSON; PSFs from JSON "PSF" section or Gauss/Donut2D default
SimSequencefileAbberior(Simulator)  – real Abberior sequence JSON (Itr list); vectorial PSF; supports hexagon/square/triangle/zline/zline2/octahedron
```

Files:

| | MATLAB | Python |
|---|---|---|
| core | `MATLAB/simulators/Simulator.m` | `python/simulators/simulator.py` |
| sequence | `SimSequencefile.m`, `SimSequencefileAbberior.m` | `sim_sequencefile.py`, `sim_sequencefile_abberior.py` |
| PSFs | `MATLAB/psfs/{Psf,PsfGauss2D,PsfDonut2D,PsfVectorial}.m`, `PSF_simulation/library/*.m` | `python/psfs/{psf,psf_gauss_2d,psf_donut_2d,psf_vectorial}.py`, `psfs/library/*.py` |
| fluorophores | `MATLAB/fluorophores/*.m` | `python/fluorophores/*.py` |
| estimators | `MATLAB/estimators/*.m` | `python/estimators/*.py` |
| tools | `MATLAB/tools/*.m` | `python/tools/*.py` |
| settings | `*/settings/default_microscope.yaml`, `PSFvectorial2D.json`, `defaultestimators.json` | same |
| examples | `MATLAB/examples/example*.m` | `python/examples/example*.ipynb` |

## 3. Forward model (one pattern scan)

`Simulator.patternscan(key)`: this is the heart of the simulator.

```
for r in 1..repetitions:
  for k in 1..numpoints:                       # pattern exposure k
     flpos, isactive = fluorophores.position(time)
     flposrel  = flpos - posgalvo              # galvo is descanned
     flposrel_z -= pattern.pos[k,z] + posEOD_z # z-"EOD" (deformable mirror) is descanned
     patternpos = pattern.pos[k] + posEOD; patternpos_z = 0      # xy EOD: excitation only
     I, phfac  = psf[k].intensity(flposrel[active], patternpos, phasemask[k], zeropos[k])
     I        *= laserpower[k]
     flint     = fluorophores.intensity(I, dwell[k], time, phfac)  # brightness·I·dwell, × blinking fraction, capped by bleaching budget
     intall[k]+= sum(flint) + background·dwell[k]·laserpower[k]
     time     += dwell[k] + deadtime.point
  time += deadtime.pattern; fluorophores.updateonoff(time)        # SMLM switching (FlCollectionBlinking)
phot = Poisson(intall)                         # one Poisson draw per pattern point, summed over repetitions
photrate = phot / dwell                        # what the estimators receive
```

Key modelling choices (relevant for theory):
- **Photon statistics:** pure Poisson on the summed expectation. The model has
  no detector dead time and no afterpulsing. Background is additive and
  constant, scales with laser power, and does not count against the photon
  budget.
- **Pinhole:** detected = excitation(flpos − patternpos) × pinhole(flpos).
  The pinhole is fixed relative to the galvo position, so EOD (xy) moves only
  the excitation.
  - Analytic PSFs use `pinholezfac`: a Gaussian in z with
    `sigmaz = sqrt((0.88λ/(n−sqrt(n²−NA²)))² + (√2·n·d/NA)²)/2.35`
    (`setpinholesimple`).
  - The vectorial PSF uses a 3-D collection-efficiency map
    (`setpinhole`, §4).
- **Static fluorophore positions** are averaged over the scan (`flpos`) and
  used as ground truth (`xfl1`, …).
- **Analytic PSFs** (`r` = lateral distance to the pattern centre):
  - Gaussian: `exp(−r²/2σ²)`, σ = 310/2.35 nm, peak 1.
  - Donut: `I = 2.7726·(r/fwhm)²·exp(−2.7726·(r/fwhm)²) + zerooffset`, with
    2.7726 = 4·ln2 and fwhm = 310 nm. Its peak value is e⁻¹ ≈ 0.37, which is
    the normalization "by Gauss".
  - `zerooffset` models a non-perfect zero. In the vectorial PSF it is added
    after interpolation and clipped at ≥ 0.

### Fluorophore models (`fluorophores/`)
- `Fluorophore`/`FlStatic`: constant brightness (kHz) at `pos`.
- `FlBleach`: bleaching budget. On `reset`, `remainingphotons` is drawn from
  `Exp(photonbudget)`. Each exposure decrements it by `Io/phfac`, i.e. emitted
  rather than detected photons.
- `FlBlinkBleach`: fast blinking on top of bleaching.
  - The on/off trace is built from exponential on/off times
    (`fast_ton`, `fast_toff`, ms).
  - `measure(dwell, t)` returns the on-fraction in [t, t+dwell].
  - The trace is extended as needed.
  - `starton=false` starts at a random phase.
- `FlMoving`: position given by a trace `[t, x, y(, z)]` or by a function.
  - `makediffusion(D, dt, dim, startpos, numpoints, boundarybox)`: Gaussian
    jumps; periodic box optional.
  - `makesteps(stepsize, dwelltime, dt, angle)`: exponential dwell times,
    i.e. a motor protein.
  - The position at time t is the next trace sample at or after t (no
    interpolation). The trace is extended automatically.
- `FlMoveBleach`: `FlMoving` + `FlBleach`.
- `FlCollection`: a list of fluorophores; all are always active.
- `FlCollectionBlinking`: SMLM switching (DNA-PAINT / dSTORM).
  - `addstatic(poslist)` adds `FlBleach` emitters; `add(fl)` adds moving ones
    that are always on.
  - Switching has exponential on/off times, `switchpar.tonsmlm` and
    `switchpar.toffsmlm`. These are in ms; the comment says µs.
  - Further parameters: `photonbudget` per activation, `activations` drawn
    from Poisson(`activations`), and `starton` (−1 means random according to
    the duty cycle).
  - Switching is updated once per pattern repetition (`updateonoff`).

## 4. Vectorial PSF (`PsfVectorial`)

This is a full vectorial Debye-integral PSF (Leutenegger-style chirp-z
implementation, `PSF_simulation/library`).

- **Parameters** come from `default_microscope.yaml`:
  - NA 1.35, immersion nm = sample ns = 1.406 (silicone);
  - λ_exc 635 nm, λ_em 700 nm;
  - uniformly filled pupil;
  - grid ±700 nm lateral, ±800 nm axial, dr = dz = 10 nm.
- **Pupil field:** a soft aperture edge times the Jones vector, multiplied by
  the phase-mask modifiers in `sys.Ei`:
  - `flat`: circular polarization.
  - `vortex`: `exp(iφ)` with circular polarization, i.e. a 2-D donut.
  - `tophat`: π step inside r ≤ 1/√2 with circular polarization, i.e. a 3-D/z
    donut. `L` shifts the zero axially by `delshift = L/(−3.6)` degrees.
  - `halfmoonx`/`halfmoony`: π step across a line with linear polarization
    (PhaseFLUX). `delshift = L/1.4` degrees shifts the zero laterally.
  - Optional Zernike aberrations: `Zr = [n m amp_waves; …]`, via
    `setpar(Zr=…)`.
  - `maskshift` models phase-plate misalignment.
  - `beadradius` convolves with a sphere (bead measurements).
- **Propagation:** Fresnel transmission at the immersion/sample interface
  (refractive-index mismatch, layers `eff`/`ref`), followed by the Debye
  integral via separable chirp-z per z-plane, giving E(3, x, y, z) and
  I ∝ n|E|².
- **Normalization:** divided by `normfactgauss`, the peak of the aberration-free
  flat focus. The donut peak is then about 0.4–0.5 and the Gaussian peak 1.
- **Pinhole** (`setpinhole(AU, diameter, offset)`):
  - The detection PSF is the flat circular PSF, at λ_exc in the code (see
    review).
  - It is normalized so the focal-plane sum is 1, then 2-D convolved per
    z-plane with a disk of the pinhole diameter.
  - The result is a collection-efficiency map `phfac(x,y,z) ≤ 1`, stored under
    key `PSFph`.
- **Lookup:** PSFs are cached in `PSFs[phasemask+L]` as a cubic
  `griddedInterpolant` (MATLAB) or scipy `RegularGridInterpolator` (Python),
  with nearest-neighbour extrapolation outside the grid.
- **`calculatePSFs`** is triggered by `definePattern` for each
  (phasemask, zeropos) pair.

## 5. Patterns and components (`definePattern`, `defineComponent`)

`definePattern(key, psf, phasemask, zeropos, patternpos, makepattern, orbitpoints, orbitL, probecenter, orbitorder, pointdwelltime, laserpower, repetitions, dim)`

- `makepattern="orbitscan"`: `orbitpoints` points on a circle of diameter
  `orbitL`, plus an optional centre point (always last).
- `makepattern="zscan"`: z = ∓L/2 (+0).
- `patternpos`: an explicit N×3 list.
- `zeropos`: a list of zero positions, for PSF engineering in which the PSF
  itself is computed with a shifted zero (PhaseFLUX) instead of being moved.
- `pointdwelltime`:
  - a scalar applies to every point;
  - a vector of length numpoints gives one value per point;
  - a vector of length 2 means `[rim, centre]`.

`defineComponent(key, type, fhandle, parameters, dim)` takes one of these
types:

- `estimator`: called as `f(photrate, parameters…)`.
  - Placeholder strings in `parameters` are replaced:
    `'patternpos', 'L', 'probecenter', 'bg_photons_gt', 'background_estimated', 'iteration'`.
  - The result is written into `xest(dim)`.
- `positionupdater`: `[posgalvo,posEOD] = f(xest, posgalvo, posEOD, …)`. Only
  `simple_recenter` exists, and it is used only in old tests.
- `background`: `scanout = f(scanout, …)`. `backgroundsubtractor` subtracts
  `bg·repetitions` from `photrate`.

`runSequence(seq, maxlocs, repetitions)` works like this:

- `seq` is a list of keys.
- Each "pattern" entry creates one localization row, as in Abberior files.
- `xnm` is the absolute estimate: `xest + posgalvo` at the start of that
  sequence pass.
- The output has the fields
  `out.loc.{xnm,ynm,znm,xfl1..,phot,photrate,time,seq,xgalvo..,xeod..,abortcondition,rep}`,
  `out.raw` (photons per point), `out.fluorophores.{pos,int}` and
  `out.bg_photons_gt`.

## 6. Abberior iterative sequence (`SimSequencefileAbberior.runSequenceintern`)

`getAbberiorPattern(itr, seq)` translates each JSON iteration into a pattern
and an estimator.

**Translation of each iteration:**
- `epsf`: `focFldVortex` → `vortex`, `focFldRing` → `tophat`.
- `L = patGeoFactor·360` nm.
- `probecenter = (ccrLimit ≠ −1)`.
- `pointdwell = patDwellTime/patRepeat·1e3/npoints` ms. The centre point gets
  `npoints·ctrDwellFactor` times that.
- `laserpower = pwrFactor`, `repetitions = patRepeat`.
- Pattern types:
  - hexagon (6), square (4) and triangle (3) are lateral orbits; dim xy.
  - `zline`: z = ±L1/2, ±L2/2; dim z; estimator `est_zline`.
  - `zline2`: z = ±L/2; dim z; estimator `est_qLSQiter1D`.
  - `octahedron`: ±x, ±y, ±z at L/2; dim xyz; estimator `est_octahedron`.
- Lateral estimators:
  - `est_donutLSQ1_2D(…, L, fwhm=310, bg=0)`;
  - if `modulated` contains `phl` ("pinhole orbit", iteration 0):
    `est_pinholeorbit`, which is −GaussLSQ with σ = 190 (vortex) or 130
    (ring). The flag `pinholeorbit` itself is not used by the simulator (see
    review).

**Loop:**

```
xestabs = posgalvo+posEOD
while numitr<locLimit and stickiness not exceeded and not abortphot:
   repeat patternscan until Σphot ≥ phtLimit (sumstruct accumulates scans; counter = #scans)
       cfr = phot_centre/ctrDwellFactor / Σphot_rim   ;  abortccr = cfr > ccrLimit  → stickiness counter
       abortphot if photons < bgcThreshold·time for longer than maxOffTime
   if photsum>0: write a localization row
       if valid: xest = estimator(photrate); xestabs(dim) = xest + posgalvo + posEOD
                 EOD += xest (all dims of this iteration)
                 for the last (headstart) iterations: galvo ← (1−2^−damping)·galvo + 2^−damping·xestabs (xy only), EOD compensates
   itr += 1; after the last iteration jump back by `headstart` (negative)
```

The output adds Abberior-like fields: `efo` and `efc` (kHz), `eco`, `ecc`,
`cfr`, `vld`, `itr`, `numitr`, `patternrepeat`, `measuretime`.
`scoutingSequence` repeats `runSequence` over a hexagonal grid of galvo
positions (`makescoutingpattern`) for imaging with `FlCollectionBlinking`.
`SimSequencefile` (non-Abberior) differs in three ways:

- only lateral 2-D patterns;
- the EOD is recentred every iteration and the galvo only in the last one;
- PSFs and estimators come from the JSON `PSF` section or from
  `defaultestimators.json`.

## 7. Estimators (`estimators/`)

Notation: `p_i = n_i/Σn` are the normalized counts, `r_i` the pattern
positions, and K the number of rim points (radius L/2).

| function | model | formula |
|---|---|---|
| `est_qLSQ1_2D(n, pos)` | quadratic zero, small-x | `x = −Σ p_i r_i` |
| `est_donutLSQ1_2D(n, pos, L, fwhm, bg)` | donut `r²e^{−4ln2 r²/fwhm²}`, linearized (Balzarotti 2017) | `x = −Σ p_i r_i / (1 − L² ln2/fwhm²)`. `bg` (counts) is subtracted equally per point. Result is clipped above at L. |
| `est_GaussLSQ1_2D(n, pos, L, σ, iscenter)` | Gaussian, linearized | `x = Σ p_i r_i / (L²/8σ²)`. With a centre point: `·(K+e^{L²/8σ²})/K`. That branch is dead code, see review. |
| `est_pinholeorbit` | | `−est_GaussLSQ1_2D` |
| `est_qLSQiter1D(n, L, iter, eps, x0)` | quadratic PSF `I∝x²`, 2 points (±L/2) or 3 (with centre) | iterative LSQ, Eilers thesis eq. 2.64 (k=1), closed-form update; NaN if \|x−x0\| > 1.3L |
| `est_qLSQiter2D(n, L, probecenter)` | quadratic PSF, 3/4/6 points ± centre (`it3o, it3c, it4o, it4c, it6o, it6c`) | iterative LSQ (Eilers 2.64); NaN if \|x\| > 1.2L |
| `est_qMLE1D(n, L)` | quadratic, 1D, points at index (3,1,5) for > 3 points or (1,2,3) | closed-form MLE roots `x = −L/2 + L/(1 ± sqrt(n2/n1))`, chooses the higher log-likelihood |
| `est_qDirectFitBg1D(n, L)` | quadratic + background, 3 points | `x = L(p2−p1)/(8p0 − 4(p1+p2))`; the 2-point branch is broken in both versions |
| `est_zline(n, L=[L1,L2])` | Abberior zline | cubic polynomial in `n4/(n3+n4)` (coarse, large L2), then `est_qLSQiter1D` on the L1 pair when inside 0.75·L1/2 |
| `est_octahedron(n, pos, L, fwhm, bg)` | xy from points 1–4 via donutLSQ, z from points 5–6 via qLSQiter1D | |
| `est_abberior_debiased` (MATLAB only) | unfinished: it prints and calls undefined `asdf` | |

The quadratic model `I(x) ∝ x²` around the zero gives
`p(x0) = [1/2 + 2Lx0/(L²+4x0²), 1/2 − 2Lx0/(L²+4x0²), 2x0²/(L²+4x0²)]`
(`pnorm` in `est_qMLE1D`) for points at −L/2, +L/2 and 0.

## 8. Precision metrics

- **`locprec(phot, L) = L/sqrt(8N)`:** the simple MINFLUX scaling.
- **`calculateCRBpattern`:**
  - Computes the Fisher information of the multinomial point fractions:
    `F_ab = Σ_k ∂_a p_k ∂_b p_k / (p_k + 1e−4)`.
  - Derivatives are central differences with ε = 1 nm, from noiseless
    `patternscan` intensities. Background and laser power are included, as is
    everything else in the forward model.
  - `sCRB1 = sqrt(diag(F⁻¹))` is the per-photon CRB; `sCRB = sCRB1/sqrt(mean phot)`.
  - For blinking or moving fluorophores it falls back to `calculateCRBdirect`,
    which evaluates the PSFs directly, with background divided by the
    brightness of fluorophore 1.
- **`summarize_results(out, filter)`:**
  - photons per point, mean photons, background;
  - pos, bias, std, rmse against `xfl1`;
  - `locp`, `sCRB`, `sCRB1`, duration.
- **`scan_fov(seq, xcoords, dimscan, dimplot, fluorophorenumber, ax1)`:** moves
  one fluorophore along a line and plots std/bias/rmse/sCRB. The FoV dependence
  of bias and precision comes out of this.

## 9. Examples (both languages)

| example | topic |
|---|---|
| 1 simple MINFLUX | static fluorophore, donut orbit + iterative estimator, CRB vs std, FoV scan |
| 2 vectorial PSF | vectorial vortex PSF, zero offset, background, beads, PhaseFLUX (halfmoon) |
| 2b compare PSFs | donut vs tophat vs halfmoon vs Gaussian; second fluorophore nearby |
| 2c phase-plate misalignment | `maskshift`, Zernike aberrations → bias |
| 2d pinhole misalignment | pinhole `offset` → bias |
| 3 Abberior sequence 3D | `SimSequencefileAbberior` with `Tracking_3D.json` / `Imaging_3D.json` |
| 4 blinking | `FlBlinkBleach`, effect of fast blinking on precision and bias |
| 5 moving | diffusion and steps, vibrations (`posfunction`) |
| 5b / 11 max diffusion | tracking diffusing fluorophores; RMSE vs D, parameter optimization |
| 6 collections | `FlCollection`, NPC (`makeNPC`) |
| 7 estimators | comparison of the estimators in §7 |
| 8 background | constant background, autofluorescence, neighbouring fluorophores, `backgroundsubtractor` |
| 10 imaging | DNA-PAINT / dSTORM imaging via scouting, label density |
