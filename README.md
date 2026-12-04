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
spectra. You give it measured cross sections d²σ/dΩdE′ at one scattering angle; it returns the Born cross
section at the same points, with statistical and systematic errors and every term of the calculation. It
can also radiate a Born model ("folding").

The method is the iterative unfolding of Mo and Tsai (1969) with the radiating formula of Stein *et al.*
(1975): internal and external bremsstrahlung and ionisation loss. radcor++ started as a C++17 translation of
**nradcor**, the Fortran program of L. Whitney and K. Slifer, and **the physics and the algorithm are
theirs** ([Credits](#credits)). It fixes the defects found in the original, adds a procedure for data that
do not cover all the kinematics the correction needs, and documents and validates everything;
`radcor --fortran` still reproduces the original byte for byte.

**Status: beta.** Fidelity to the original and the numerics are established and tested on every build. The
physics has been checked against one independent code on one data set (³He, 15.5°, 0.86–5.06 GeV). The
manual opens with a table of what has and has not been validated.

## Quick start

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release     # -DRADCOR_WITH_ROOT=OFF to build without ROOT
cmake --build build -j8
ctest --test-dir build                              # parity, input safety, physics tests (about 1 min)

build/radcor check unpol --input mydata.csv         # validate an input
build/radcor unpol --input mydata.csv --details details.txt --root details.root
build/radcor -h                                     # all options
```

From Python (no compiled bindings; it runs the executable):

```python
import sys; sys.path.insert(0, "python"); import radcor
r = radcor.unfold(spectra, Z=2, A=3, theta=15.5)    # spectra: list of dicts with E0, nu, xs, stat, t_before, t_after
r["xs_born"], r["rc"], r["stat"]                     # numpy arrays, one entry per point
```

Requirements: a C++17 compiler and CMake ≥ 3.16; optionally ROOT, Python 3 with numpy, and gfortran.

## Before you use it on your data

- **Subtract the elastic radiative tail** first; radcor++ does not compute it.
- **Real spectra never cover all the kinematics the correction needs** (lower beam energies, lower ν, same
  angle). `python/radcor_recipe.py` fills them with a model tuned to your data and gives the model
  dependence as a systematic error; see [`examples/recipe/`](examples/recipe) and the manual chapter
  "Correcting your data: a step-by-step guide".
- **Quote the method's own systematics**, listed with their measured sizes in the manual chapter "Known
  limitations and defects": the dependence on the soft-photon cut Δ, the interpolation between beam
  energies, and the neglect of hard photons emitted both before and after the scattering.

## Documentation

The [manual](doc/radcor_manual.pdf) covers the input and output files, every option, the physics with the
equations cited from the papers, the validation, every known limitation and defect, and the original Fortran.
Its LaTeX sources and the scripts that regenerate every run, figure and quoted number are in
[`doc/manual/`](doc/manual).

```
apps/, include/, src/   the program and the library      python/    Python interface and recipe
examples/               worked examples                  tests/     ctest tests
fortran/                the original Fortran programs    data/      E94-010 inputs and reference outputs
```

## Credits

Built on the work of **L. W. Mo and Y. S. Tsai** (Rev. Mod. Phys. **41**, 205 (1969)), **S. Stein *et al.***
(Phys. Rev. D **12**, 1884 (1975)), **G. Miller** (SLAC-R-129, 1971), **L. Whitney** (the original program
`radcor`) and **K. Slifer** (`nradcor`, for JLab E94-010), with routines by S. Choi and from *Numerical
Recipes*, and data from the JLab E94-010 collaboration. The full credits are in the manual, section "Credits,
citation and licence". If you use this code, please cite Mo and Tsai and Stein *et al.*, and acknowledge
Whitney's and Slifer's programs.

The C++ translation, its validation and the manual: C. Ayerbe (JLab), with the help of Claude (Anthropic).

**Licence:** none chosen yet for the C++ code. The Fortran programs in `fortran/` remain the work of their
authors and are included unchanged.
