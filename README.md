<p align="center">
  <img src="doc/logo/radcorpp_logo.png" alt="radcor++" width="440">
</p>

<h3 align="center">Radiative corrections for inclusive electron scattering</h3>

<p align="center">
  <a href="doc/radcor_manual.pdf"><b>Manual (PDF)</b></a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="examples/recipe">Correcting real data</a> ·
  <a href="#credits">Credits</a>
</p>

---

**radcor++** (executable `radcor`) removes radiative effects from measured inclusive electron-scattering
spectra. You give it measured cross sections d²σ/dΩdE′ at one scattering angle, and it returns the Born
(non-radiative) cross section at the same points, with errors and every term of the calculation. It can
also do the reverse: radiate a Born model ("folding").

The method is the iterative unfolding of Mo and Tsai (1969), Sec. IV, with the radiating formula of
Stein *et al.* (1975), Eq. A82. It covers internal bremsstrahlung, external bremsstrahlung in the
target and windows, and ionisation loss.

radcor++ started as a C++17 translation of **nradcor**, the Fortran program of L. Whitney and K. Slifer.
**The physics and the algorithm are theirs** (see [Credits](#credits)). radcor++ fixes the defects
found in the original, adds a procedure for real data that do not cover all the kinematics the correction
needs, and documents and validates everything. The original Fortran is kept in `fortran/` as the
reference, and `radcor --fortran` reproduces it byte for byte.

---

## What radcor++ provides

- **Sound defaults.** Double precision, every known defect of the original that affects normal input fixed,
  no experiment-specific corrections. Each change from the original is documented and measured in the manual.
- **Correcting real data, step by step.** Real spectra never cover all the kinematics the correction needs.
  `python/radcor_recipe.py` fills the rest with a model tuned to your data, unfolds, and returns the Born
  cross section with statistical and systematic errors ([`examples/recipe/`](examples/recipe)).
- **Transparent output.** For every point: the two radiative-tail integrals, the soft+virtual factor, the
  radiated model, the Born result, RC = σ_meas/σ_Born and the errors, as a text table (`--details`) and/or a
  ROOT tree (`--root`), together with the full run settings.
- **Flexible input.** A CSV table with named columns, a ROOT tree, numpy arrays from Python, or the original
  Fortran input files. `radcor convert` translates between them without loss; `radcor check` validates an
  input before it is used.
- **Verifiable.** `radcor --fortran` reproduces the original Fortran byte for byte on the E94-010 inputs
  (unpolarized and polarized). `ctest` checks this on every build, together with physics properties the
  result must have: closure (unfolding a folded Born returns it), converged integrals, and the size and form
  of the dependence on the soft-photon cut Δ.
- **A manual** ([`doc/radcor_manual.pdf`](doc/radcor_manual.pdf)): a step-by-step guide for correcting real
  data, the input and output, every option, the physics with equations cited from the papers, the
  validation, every known limitation with its measured size, and the original Fortran. Its LaTeX sources and
  the scripts that regenerate every run, figure and quoted number are in [`doc/manual/`](doc/manual).

## Quick start

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release     # -DRADCOR_WITH_ROOT=OFF to build without ROOT
cmake --build build -j8
ctest --test-dir build                              # parity with the original, physics tests (about 1 min)

build/radcor unpol --input mydata.csv --details details.txt --root details.root
build/radcor check   unpol --input mydata.csv                   # validate an input
build/radcor convert unpol --input ele-input --to mydata.csv    # original Fortran input -> CSV (or .root)
build/radcor -h                                                 # all options

# reproduce the original Fortran on the E94-010 input (byte-identical to data/e94010/unpol/expected/)
build/radcor unpol --fortran --dir data/e94010/unpol --out e94010.dat
```

From Python (no compiled bindings needed; it runs the executable):

```python
import sys; sys.path.insert(0, "python"); import radcor
spectra = [dict(E0=862.0,  nu=nu1, xs=xs1, stat=st1, t_before=7.184e-3, t_after=4.166e-2),
           dict(E0=1716.9, nu=nu2, xs=xs2, stat=st2, t_before=7.922e-3, t_after=7.492e-2)]
r = radcor.unfold(spectra, Z=2, A=3, theta=15.5)
r["xs_born"], r["rc"], r["tail_Es"], r["stat"]       # numpy arrays, one entry per point
```

For real data, which never cover all the kinematics the correction needs, `python/radcor_recipe.py` does the
whole procedure from **your data** (a CSV file of measured spectra) and **your model** (a Python function
`born(E0, nu)`): it tunes the model to the data, fills the missing kinematics, unfolds, and returns the Born
cross section with statistical and systematic errors. See [`examples/recipe/`](examples/recipe) and the manual
chapter "Correcting your data: a step-by-step guide".

**Requirements:**
- a C++17 compiler (tested with g++ 16.2) and CMake ≥ 3.16;
- optional: ROOT (Tree, RIO; tested with 6.40), Python 3 with numpy, and gfortran to rebuild the original Fortran.

## The input, in one table

Whatever the format, a run needs the following:

| Level | Quantities |
|---|---|
| run | target Z and A, scattering angle θ [deg], number of passes |
| spectrum | beam energy E₀ (spectra in increasing E₀), material before and after the vertex [radiation lengths], normalisation, RC uncertainty fraction |
| point | ν = E₀ − E′ [MeV] (increasing), radiated cross section (any unit), statistical and systematic errors |

**Before you use it on new data:**
- Subtract the elastic radiative tail first, computed from elastic form factors. radcor++ does not compute it.
- The integrals need the Born cross section over a whole triangle of kinematics (lower beam energies, lower ν),
  at the same angle. Real data rarely cover it. The manual chapter "Correcting your data: a step-by-step guide"
  says what comes from the data and what from a model, with a worked example and plots
  ([`examples/recipe/`](examples/recipe)), and how large the model dependence is.

## Layout

```
apps/radcor.cpp            command-line front end (run, check, convert)
include/radcor/Engine.h    the unfolding engine: radiating formula, Born model, iteration
include/radcor/Input.h     the input, independent of format; formats; validation
include/radcor/Run.h       drivers: input -> engine -> outputs
include/radcor/Options.h   every switch and parameter, with its default
include/radcor/Interp.h    spline and polynomial interpolation of the output stage
src/                       formats, drivers, option parsing, ROOT input/output
python/radcor.py           Python interface
python/radcor_recipe.py    correcting real data with incomplete coverage (model tuning, filling, errors)
fortran/                   the original Fortran sources (see Credits), Makefile, Slifer's note on his changes
data/e94010/               E94-010 inputs and the Fortran reference outputs
examples/                  worked examples, see examples/README (recipe/: real-data workflow; mini/: file formats)
tests/                     ctest: parity with the original, input formats, Python, Fortran rebuild, physics
doc/radcor_manual.pdf      the manual
doc/manual/                its LaTeX sources and the scripts that regenerate its runs, figures and numbers
doc/logo/                  the radcor++ logo
```

## Validation status

radcor++ is a **beta**. What is established: fidelity to the original Fortran (byte for byte), numerical
soundness (converged iteration and integrals, exact closure), and correct statistical errors (Monte Carlo
replicas). The physics has been checked against one independent code (`rc-externals`) on one data set
(E94-010: ³He, 15.5°, 0.86–5.06 GeV): internal radiation within 0.5 %, with target material within a few per
cent. Other targets, angles and heavy nuclei have not been tested, and the polarized version is checked for
fidelity only. The manual opens with a table of what has and has not been validated (section "How far
radcor++ is validated").

## Known limitations of the method

The manual (chapter "Known limitations and defects") gives the full list, with measured sizes. In short:

- **No elastic radiative tail.** It must be computed from elastic form factors and subtracted from the
  input beforehand.
- **Peaking approximation, Stein form.** It differs from Miller's form, used by the original SLAC code, by 15–35 % at the high-ν end of the
  E94-010 spectra (Slifer's note, Figs. 5–9). Compared
  with the independent Hall C code `rc-externals` on the same model, internal radiation agrees within 0.5 %;
  with target material radcor++ is 0.6–3.4 % higher. The difference is traced to four effects: a
  pion-threshold cut inside `rc-externals`, the beam-energy interpolation (now done as Mo and Tsai prescribe),
  a second-order straggling term not yet checked against Tsai's paper, and the neglect, as in Mo and Tsai, of
  events in which the electron emits a hard photon both before and after the scattering (about 1–2 % for
  E94-010, growing with t_before × t_after).
- **Soft-photon cut Δ.** Below Δ the formula takes the Born cross section as constant, so the result depends
  on Δ, linearly: median 0.5 %, up to several per cent on steep slopes, between Δ = 5 and 20 MeV on E94-010.
  Quote the spread as a systematic error.
- **Kinematic coverage.** The correction needs the Born cross section at lower beam energies and lower ν than
  measured. Between beam energies radcor++ interpolates at fixed W (Mo & Tsai p. 216; `es_interp=nufrac` gives
  the original fixed ν/E); with beam energies 0.85 GeV apart this costs about 1 % typically and a few per cent
  at the ends of the spectra. It takes zero below the first point of a spectrum and constant above the last;
  `radcor_recipe` fills these regions with a model instead.
- **Not included:** Coulomb corrections and two-photon exchange.
- **Polarized version.** It applies the unpolarized kernels to cross-section differences.

## Credits

The radiative-correction method, the original program, and its modifications are the work of:

- **L. W. Mo and Y. S. Tsai.** The theory and the iterative unfolding method:
  *Radiative corrections to elastic and inelastic ep and μp scattering*,
  Rev. Mod. Phys. **41**, 205 (1969).
- **S. Stein *et al.*** (SLAC). The radiating formula used by the code (Eq. A82):
  *Electron scattering at 4° with energies of 4.5–20 GeV*, Phys. Rev. D **12**, 1884 (1975).
- **G. Miller.** The basis of the original program: *Inelastic Electron Scattering at Large Angles*,
  Ph.D. thesis, SLAC-R-129 (1971), Eq. A.V.5.
- **L. Whitney (SLAC).** Author of the original unfolding program `radcor`. The version distributed with
  nradcor is an adaptation made at Saclay ("PROGRAMME WHITNEY ADAPTE AU SUN"); the person who made it
  is not named in the source. It is kept unchanged in
  [`fortran/whitney/`](fortran/whitney).
- **K. Slifer (Temple University, 2003–2005).** Author of **nradcor**, the modified program translated
  here, written for JLab experiment E94-010:
  - cleaned code and a new input format;
  - the Stein et al. formalism for the soft factor and the integrands;
  - the collisional-loss shift and the finite-acceptance correction;
  - the polarized version.

  His sources are in [`fortran/unpolarized/`](fortran/unpolarized) and
  [`fortran/polarized/`](fortran/polarized). His description of the changes is in
  [`fortran/slifer_newcodes.pdf`](fortran/slifer_newcodes.pdf).
- **Seonho Choi.** The interpolation routine `INTERP` ("Interpol_1dim") used in the output stage.
- **W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P. Flannery.** The cubic-spline routines
  `SPLINE`/`SPLINT`, from *Numerical Recipes* (Cambridge University Press).
- **The JLab E94-010 collaboration** (Hall A). The ³He spectra and finite-acceptance tables in
  [`data/e94010/`](data/e94010).
  - The acceptance tables were generated with **QFS**, the quasi-free scattering code of
    J. W. Lightbody Jr. and J. S. O'Connell.
  - The polarized example comes from a Hall C kinematics (5.775 GeV, 13.07°). Its first seven spectra are
    model input from MAID2003 plus a Hall C model.

**The translation:** C. Ayerbe (JLab). The C++ translation, its validation and the manual were written with the help of
Claude (Anthropic).

If you use this code, please cite Mo and Tsai and Stein *et al.*, and acknowledge Whitney's and Slifer's
programs.

## Licence

No licence has been chosen yet for the C++ code. The Fortran programs in `fortran/` remain the work of
their authors and are included unchanged for reference and validation.
