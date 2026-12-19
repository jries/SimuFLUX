# MINFLUX/confocal beam model: SMAPpy's uiPSF vs SimuFLUX's `PsfVectorial`

This compares uiPSF v2's scanned-beam model with SimuFLUX's vectorial PSF.

**Sources:**
- uiPSF v2 lives in `ries-lab/SMAPpy`, under `src/uipsf/`. Its design notes are
  `docs/uipsf/scanned-psfs.md` and `docs/uipsf/architecture.md`, sections "The
  excitation beam", "A beam scanned over an emitter" and "A confocal raster
  scan".
- The relevant model files are `src/uipsf/model/excitation.py`, `mask.py`,
  `scanned.py`, `confocal.py` and `iris.py`, with the workflow in
  `workflows/scan_beads.py`. The GUI is the *Scanned beam calibration* plugin.
  The model-file export for SimuFLUX is `src/uipsf/export/scanned_model.py`.
- SimuFLUX: `MATLAB/psfs/PsfVectorial.m`, `python/psfs/psf_vectorial.py`, and
  Leutenegger's library in `*/psfs/PSF_simulation/library` and
  `python/psfs/library`.

Written December 2026 against SMAPpy commit `a956102`. The comparison is from
reading both code bases and SMAPpy's own oracle tests against SimuFLUX
(`scripts/uipsf/make_oracles_focus.py`, `tests/uipsf_tests/test_excitation.py`).
No new numerical comparison was run.

Note: `src/smappy/simulate/minflux.py` is **not** a physical MINFLUX model. It
generates synthetic Imspector m2410 records for testing the sequence QC and
models no beams. The physical model is uiPSF's.

## 1. Purpose

| | SimuFLUX `PsfVectorial` | uiPSF scanned beam |
|---|---|---|
| goal | forward simulation of MINFLUX experiments (precision, bias, CRB) | **fitting**: learn the beam (aberrations, mask placement, polarisation, fill, pinhole) from bead or molecule raster scans, maximum likelihood with CRLBs |
| how the PSF is evaluated | precomputed 3-D grid (141×141×161, 10 nm) per (mask, L), cubic interpolation | computed on demand at the scan positions (matrix DFT), differentiable in PyTorch |
| implementation | Leutenegger's chirp-z Debye library (LGPL) plus the lab's masks | written from the equations (Richards–Wolf, Török) on uipsf's grid. Leutenegger's library is used **only as an oracle**. |

## 2. Physics, item by item

| item | SimuFLUX | uiPSF | consequence |
|---|---|---|---|
| **E_z of the focal field** | `field.m:55` / `field.py`: `E_z = t_p·sinθ_imm/n_s`, but the p-wave's z component is `t_p·sinθ_s = t_p·n_imm sinθ_imm/n_s`. So **\|E_z\|² is too small by n_imm²**: 1.98 for SimuFLUX's silicone (1.406), 2.3 in oil. This holds in MATLAB and Python, and in MINFLUXexcitation. | correct; a test documents the library's factor | Affects the donut's shape near the zero, the top-hat's zero, and wrong-handedness or polarization-impurity filling. **Relevant for MINFLUX theory (curvature of the zero, CFR).** |
| apodization / objective transmission | `1/cosθ_imm` times an air–lens–air–immersion transmission (`transmission.m`) | aplanatic `√cosθ_imm/cosθ_med` (reciprocity); the objective transmission (γ, Zernike magnitude) is learnt | about 1% of the Gaussian peak; fills a top-hat zero to 0.12 vs 0.06 (SMAPpy's measurement) |
| Fresnel at the interface | immersion→sample, layers `eff`/`ref` (strat not usable in Python) | forward Fresnel coefficients, the layered model; tilted coverslip possible | same physics |
| pupil x orientation | library x = uipsf −u: transform with `exp(−ik·r)` | `exp(+ik·r)` | a SimuFLUX `maskshift +s` corresponds to uipsf centre −s. The export notes this: SimuFLUX should read the map at u = −x. |
| `maskshift` axes | `phaseramp` uses `maskshift(2)` for x; `pishift`/`halfmoon` use `maskshift(1)` (inconsistent) | one centre (u, v) per mask, plus rotation and scale | take care when transferring a fitted decentration to SimuFLUX |
| input beam fill | yaml has a Gaussian (`wa`=7 mm on `Da`=6.5 mm), but `PsfVectorial` **overwrites `sys.Ei`**, so the pupil is **flat**. Python `gauss`/`phaseramp` cannot even be combined. | Gaussian fill (1/e field radius, default 2.15 aperture radii, "SimuFLUX's" fill) with a free decentration; a flat beam is an option. Real Abberior data preferred flat. | uiPSF's "SimuFLUX fill" default is not what SimuFLUX actually computes; the difference is small. |
| polarization | `circular` (fixed handedness) or `linear` (`pl`) | general ellipse (ψ, χ), radial/azimuthal, vortex retarder (q-plate) with retardance error, half-wave plate | ε from an imperfect λ/4 or a retarder leak is modelled physically in uiPSF; in SimuFLUX only as an incoherent `zerooffset` |
| vortex | `exp(iφ)`, charge 1, hard-sampled | charge ℓ, centre, α; soft edges by supersampling | — |
| top-hat | π step at r = 1/√2 + 0.03, plus `delshift = L/(−3.6°/nm)` for z-zero shift | same radius (taken from SimuFLUX); radius, centre, scale, α learnable | — |
| half-moon (PhaseFLUX) | π step across y=0, `delshift = L/1.4°/nm`, linear x polarization | same design, δ learnable; centre across the line | same 1.4 nm/° calibration (Deguchi & Ries 2024) |
| other masks | — | double helix, tetrapod (Zernike), Jones pupils (SLM single-axis modulation, zero order) planned | — |
| iris / truncation | hard aperture edge only (tanh soft edge) | iris as a hard disc, or a Fresnel shadow (`FresnelIris`) at a distance before the SLM | the PhaseFLUX data needed the Fresnel iris |
| aberrations | Zernike `Zr=[n m amp]` in **waves**, unnormalized `zernfun` (edge = 1). One set for the excitation; the pinhole PSF gets the same set. | Zernikes (Noll) in **nm of OPD shared** by excitation and detection, converted to rad at each λ; path-specific terms optional | SimuFLUX's aberrations are effectively the same phase at λ_exc and λ_em (the detection is computed at λ_exc anyway) |
| absorption | rotating dye `\|E\|²` only | rotating dye, fixed dipole `\|μ·E\|²` (Stallinga 2026: up to 25% of L bias), fluorescent bead `Σ w_d\|E_d\|²` (w_z 0.85), gold (coherent) | fixed-dipole MINFLUX bias cannot be simulated in SimuFLUX |
| **detection / pinhole** | `setpinhole`: **excitation-wavelength** circular-light PSF (`sys.lo`), normalized, 2-D disk convolution with kernel spacing `opt.pixSize`, diameter `1.22·λ_em/NA·AU`. 3-D map `phfac(x,y,z)` evaluated at the fluorophore position relative to the galvo (EOD not descanned). | `ConfocalPSF`: emission PSF at **λ_em** (dipole emission, the widefield `VectorPSF`), convolved with a jinc-OTF disc, same AU definition, learnable pinhole offset; descanned raster | SimuFLUX underestimates the Stokes-shift broadening of D. In MINFLUX, D is nearly constant over L ≤ 150 nm (about 1%), but it matters for scout and phl patterns and for the z sectioning. |
| EOD vs galvo | explicit: EOD moves only the excitation in xy; z (DM) is descanned | raster scans are descanned; the doc notes that MINFLUX's EOD must evaluate D at r_e − r_galvo | uiPSF has no EOD concept yet |
| z refocus | z patterns implemented as a rigid shift of the PSF (`flposrel_z −= pos_z`), or the top-hat zero shifted by `delshift` | distinguishes *stage moved* (emitter depth changes) from *beam refocused* (pupil phase `k_z,imm·Δz`, depth unchanged) | with index mismatch, SimuFLUX's rigid shift is an approximation for deformable-mirror z scans |
| bead size | `beadsize` convolves the **excitation** PSF with the sphere, before the pinhole factor | convolution applied **after** the product I_exc·D, per plane or in 3-D | for confocal bead scans, SimuFLUX's order is approximate |
| normalization | divide by the peak of the aberration-free flat focus: Gaussian = 1, donut crest about 0.4–0.5 | power through the aperture: a flat x beam integrates to 1 over the focal plane; donut crest 0.285 of the Gaussian peak (2.15 fill, NA 1.4). Patterns sharing a laser keep their relative heights. | both keep relative pattern heights; scales differ. Brightness in SimuFLUX (kHz at a Gaussian peak) maps to N in uiPSF via this factor. |
| zero offset ε | `zerooffset` added after interpolation (incoherent, relative to the Gaussian peak; 0.005 is typical) | fit the physical causes; an incoherent floor ε only as a nuisance (not yet built) | uiPSF quantifies ε contributions: λ/4 off by 5° gives 0.0069; a 40 nm bead 0.012; astigmatism 0.1 rad 0.0047; mask off by 0.05 R 0.0086 |
| detector | Poisson | Poisson; dead time and afterpulsing planned | — |
| sampling / interpolation | 10 nm grid, cubic. Python: scipy spline, slow to build (≈45 s per PSF), and it **falls back to nearest-neighbour for all points if one is outside the grid** (see the review, P1). | exact evaluation at the sample points | — |

## 3. What this means for MINFLUX theory work

1. **E_z factor.** SimuFLUX's vectorial donuts and top-hats have too little
   E_z. Before drawing conclusions about the shape of the zero (quadratic
   coefficient, ε from polarization or aberrations, the 3-D top-hat), fix
   `field.m:55` / `field.py` to `tp.*st*sys.nm/sys.ns`, or use uiPSF's
   focusing. Consider re-checking the published SimuFLUX numbers that depend on
   the donut curvature, though the change is probably small for in-plane
   circular-polarization donuts.
2. **Detection at λ_em.** SimuFLUX computes the pinhole PSF at λ_exc. A
   one-line fix (`sys.lo = sys.loem` in the pinhole branch) would bring it in
   line with uiPSF's `ConfocalPSF`.
3. **Measured beams.** uiPSF already exports fitted beams
   (`export/scanned_model.py`, model file v8, `modality = "scanned beam"`). The
   export contains the back-aperture input field (Ex, Ey) on a grid in NA units
   plus the 3-D focal intensity. **SimuFLUX has no reader yet.**
   - The planned route is a Leutenegger modifier that interpolates the exported
     pupil field (mind u = −x).
   - Simpler: a `PsfVectorial.loadexperimental`-like path (it exists in MATLAB
     but not in Python) that reads the exported focal intensity directly into
     `PSFs[key]`.
   - This would let SimuFLUX simulate MINFLUX with the *measured* beam of a
     given microscope.
4. **Physical ε.** SimuFLUX's `zerooffset` lumps everything. uiPSF's
   decomposition gives the physically motivated values: polarization, bead
   size, aberrations, mask decentration. A theory session could replace ε by
   these causes, using uiPSF's beam model or SimuFLUX with a corrected E_z and
   added polarization ellipticity.
5. **Fixed dipoles.** If dipole-orientation effects in MINFLUX are of interest
   (Stallinga et al. 2026), uiPSF's `intensity(..., dipole=…)` already has
   them; SimuFLUX does not.
6. **Shared conventions** to keep straight when moving parameters between the
   two:
   - mask centre sign (u = −x) and SimuFLUX's maskshift axis swap for the
     vortex;
   - Zernikes in waves and unnormalized (SimuFLUX) vs nm OPD and Noll
     (uiPSF);
   - intensity normalization (peak vs power);
   - Airy unit `1.22·λ_em/NA` (the same in both).
