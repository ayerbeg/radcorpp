#!/usr/bin/env python3
"""Check the recipe example against the true answer. Only possible here, because the data were made from a
known Born cross section (make_pseudodata.py); a real analysis has no such check.

usage: python3 examples/recipe/compare_truth.py OUT_ONE OUT_THREE OUTPUT_DIR
  OUT_ONE, OUT_THREE: output directories of recipe.py run on data_one_energy.csv and data_three_energies.csv
Also shows what happens if steps are skipped (unfolding the data alone; no model outside the measured range).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))
sys.path.insert(0, HERE)
import radcor_recipe as rr  # noqa: E402
import my_model  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

if len(sys.argv) != 4:
    sys.exit(__doc__)
OUT_ONE, OUT_THREE, OUT = sys.argv[1:]
os.makedirs(OUT, exist_ok=True)
E = 3381.8


def load(d):
    """Columns of result.csv (written by recipe.py) at beam energy E, as a dict of arrays."""
    with open(os.path.join(d, "result.csv")) as f:
        lines = [l for l in f if not l.startswith("#")]
    names = lines[0].strip().split(",")
    t = np.array([[float(x) for x in l.split(",")] for l in lines[1:]])
    t = t[t[:, names.index("E0")] == E]
    return {n: t[:, i] for i, n in enumerate(names)}


one, three = load(OUT_ONE), load(OUT_THREE)
nu = one["nu"]
true = my_model.truth(E, nu)

# What happens if steps are skipped (one beam energy)
target, data = rr.read_csv(os.path.join(HERE, "data_one_energy.csv"))
Z, A, TH = target["Z"], target["A"], target["theta"]
alone = rr.unfold_data([dict(s, is_data=np.ones(len(s["nu"]), bool)) for s in data], Z, A, TH)[0]["born"]
scales, _ = rr.tune(data, my_model.born, Z, A, TH)
no_ext = rr.unfold_data(rr.build_input(data, my_model.born, scales, Z, A, TH, extend=False)[0], Z, A, TH)[0]["born"]

dev = lambda b: 100 * (b / true - 1)  # noqa: E731
qe = nu < 700
rows = [("one beam energy: unfolding", one["born"]), ("one beam energy: model ratio", one["born_ratio"]),
        ("three beam energies: unfolding", three["born"]), ("three beam energies: model ratio", three["born_ratio"]),
        ("skipped: data alone, no model", alone), ("skipped: no model outside measured range", no_ext)]
lines = [f"Born / true - 1 [%] at the {len(nu)} measured points of E0 = {E} MeV",
         f"{'':42s} {'median':>7s} {'max|.|':>7s} {'max|.| nu<700':>14s}"]
for name, b in rows:
    d = dev(b)
    lines.append(f"{name:42s} {np.median(d):+7.2f} {np.abs(d).max():7.2f} {np.abs(d[qe]).max():14.2f}")
pull = (one["born"] - true) / np.sqrt(one["stat"] ** 2 + one["syst_rc"] ** 2)
lines.append(f"one beam energy: |born - true| < stat (+) syst_rc at {100 * np.mean(np.abs(pull) < 1):.0f} % of the points, "
             f"< 2 sigma at {100 * np.mean(np.abs(pull) < 2):.0f} %")
pull3 = (three["born"] - true) / np.sqrt(three["stat"] ** 2 + three["syst_rc"] ** 2)
lines.append(f"three beam energies: |born - true| < 1 sigma at {100 * np.mean(np.abs(pull3) < 1):.0f} %, "
             f"< 2 sigma at {100 * np.mean(np.abs(pull3) < 2):.0f} %")
sc = np.std(np.diff(one["born"] / true)) / np.sqrt(2)
lines.append(f"statistical error: median stat/born {100 * np.median(one['stat'] / one['born']):.2f} %, "
             f"observed point-to-point scatter {100 * sc:.2f} %")
report = "\n".join(lines)
print(report)
open(os.path.join(OUT, "truth_check.txt"), "w").write(report + "\n")

C_DATA, C_MODEL, C_GREY, C_INK, C_ALT = "#1f5fa8", "#d9822b", "#9a9a9a", "#2a2a2a", "#7a4fa3"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "legend.frameon": False})
fig, axs = plt.subplots(3, 1, figsize=(6.4, 9.0), sharex=True)
for ax, r, title in ((axs[0], one, "one measured beam energy"), (axs[1], three, "three measured beam energies")):
    rel_s = 100 * r["syst_rc"] / true
    ax.fill_between(nu, -rel_s, rel_s, color=C_DATA, alpha=0.15, lw=0, label="RC systematic (step 8)")
    ax.errorbar(nu, dev(r["born"]), 100 * r["stat"] / true, fmt="o", ms=2.5, lw=0.8, color=C_DATA,
                label="unfolding, statistical error")
    ax.plot(nu, dev(r["born_ratio"]), color=C_MODEL, lw=1.3, label="model ratio")
    ax.axhline(0, color=C_INK, lw=0.8)
    ax.set_ylim(-20, 20)
    ax.set_ylabel("Born / true − 1 [%]")
    ax.set_title(f"{title}: result at E0 = {E} MeV vs the true Born", loc="left", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left")
ax = axs[2]
ax.plot(nu, dev(alone), color=C_GREY, lw=1.2, label="data alone, no model")
ax.plot(nu, dev(no_ext), color=C_ALT, lw=1.2, label="model spectra, but no model outside the measured range")
ax.plot(nu, dev(one["born"]), color=C_DATA, lw=1.2, label="full recipe")
ax.axhline(0, color=C_INK, lw=0.8)
ax.set_ylim(-30, 30)
ax.set_ylabel("Born / true − 1 [%]")
ax.set_xlabel(r"$\nu$ [MeV]")
ax.set_title("what happens if steps are skipped (one beam energy)", loc="left", fontsize=10)
ax.legend(fontsize=7.5, loc="lower left")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"truth_check.{ext}"), dpi=150)
print(f"wrote {OUT}/truth_check.txt and truth_check.png/.pdf")
