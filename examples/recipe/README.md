# Correcting your data: the recipe example

This directory shows the complete radiative correction of measured spectra that do not cover everything the
calculation needs, which is the normal situation. The manual explains it step by step in the chapter
"Correcting your data: a step-by-step guide".

## What you provide

| From | What | File in this example |
|---|---|---|
| your data | measured **radiated** cross sections at one angle, per beam energy and ν bin, with errors, elastic radiative tail already subtracted; material before/after the vertex [radiation lengths]; target Z, A and angle | `data_one_energy.csv`, `data_three_energies.csv` |
| a model | `born(E0, nu)`: Born cross section at the same angle (quasi-elastic + inelastic), and `born_alt` for the systematic error | `my_model.py` |

Everything else (radiating the model, tuning it to the data, filling the missing kinematics, unfolding, errors) is
done by `python/radcor_recipe.py`.

## Run it

```sh
# from the top directory, after building radcor
python3 examples/recipe/recipe.py examples/recipe/data_one_energy.csv    out_one     # ~4 min on 8 cores
python3 examples/recipe/recipe.py examples/recipe/data_three_energies.csv out_three
```

Each run prints what comes from the data and what from the model at each step, and writes `result.csv`
(Born cross section, statistical error, radiative-correction systematic error, model-ratio result, per measured
point) and one figure per step (`step1_coverage`, `step4_tuning`, `step6_input`, `step7_result`,
`step8_systematics`).

To use it on your data: write your spectra in the same CSV format and replace `my_model.py` with your model.

## Files that exist only because this is a test

| File | What |
|---|---|
| `truth_born.csv` | the "true" Born cross section: Bosted–Mamyan F1F209 for ³He at 15.5°, tabulated every 25 MeV in beam energy and 5 MeV in ν |
| `make_pseudodata.py` | makes the data files: the true cross section radiated by radcor, with 1 % noise |
| `my_model.py` | here the model is the truth distorted on purpose (−20 %, wrong shape, wrong beam-energy dependence), so that the recipe has something to correct |
| `compare_truth.py` | compares the results with the truth: `python3 examples/recipe/compare_truth.py out_one out_three out_check` |
