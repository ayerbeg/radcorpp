#!/usr/bin/env python3
"""Radiative correction of measured spectra that do not cover all the kinematics the calculation needs.
This is the script an analysis would run; it uses only

  1. YOUR DATA   a radcor CSV file with the measured (radiated) spectra at one angle, elastic tail
                 already subtracted: per point E0, nu, xs, stat, syst; per spectrum the material
                 t_before, t_after [radiation lengths]; in the header the target Z, A and the angle.
  2. YOUR MODEL  a Python function born(E0, nu) giving the Born cross section at that angle
                 (my_model.py), and an alternative one for the systematic error.

and writes, for every measured point, the Born cross section with its statistical and systematic errors,
plus figures for each step.

usage: python3 examples/recipe/recipe.py DATA.csv OUTPUT_DIR
       e.g. python3 examples/recipe/recipe.py examples/recipe/data_one_energy.csv out_one
Needs numpy and matplotlib, and the radcor executable (build/radcor).
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))
sys.path.insert(0, HERE)
import radcor_recipe as rr  # noqa: E402

import my_model  # noqa: E402   <- replace with your own model module

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

if len(sys.argv) != 3:
    sys.exit(__doc__)
DATA_FILE, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

FILL_STEP = 25.0   # MeV between model spectra (checked by doubling it in step 8)
DNU = 5.0          # MeV between points of the model spectra
POOL = ThreadPoolExecutor(max_workers=os.cpu_count() or 4)


def say(tag, text):
    print(f"  [{tag:5s}] {text}")


# -----------------------------------------------------------------------------------------------
print("Step 1  read the data and map the kinematics the integrals need")
target, data = rr.read_csv(DATA_FILE)
Z, A, THETA = target["Z"], target["A"], target["theta"]
say("DATA", f"{len(data)} measured spectra, target Z={Z:g} A={A:g}, angle {THETA:g} deg")
for c, s in zip(rr.coverage(data, THETA, A), data):
    say("DATA", f"E0 = {c['E0']:7.1f} MeV: nu = {c['nu_first']:.0f}-{c['nu_last']:.0f} MeV, {len(s['nu'])} points, "
                f"t_before = {s['t_before']:.4f}, t_after = {s['t_after']:.4f}")
    say("NEED", f"  Born cross section for beam energies {c['es_min']:.0f}-{c['E0']:.0f} MeV, "
                f"E' from {c['ep_min']:.0f} MeV up to the elastic threshold")
fill = rr.fill_energies(data, THETA, A, FILL_STEP)
say("MODEL", f"will supply {len(fill)} spectra ({fill[0]:.0f}-{fill[-1]:.0f} MeV, every {FILL_STEP:g} MeV) "
             f"and the parts of the measured spectra outside the measured nu range")

# -----------------------------------------------------------------------------------------------
print("Step 2  (done before this script) the data are radiated cross sections with the elastic tail subtracted")
print("Step 3  the Born model: my_model.born(E0, nu), alternative my_model.born_alt(E0, nu)")

# -----------------------------------------------------------------------------------------------
print("Step 4  tune the model to the data: radiate it with radcor and compare with the measured spectra")
f_nom = POOL.submit(rr.tune, data, my_model.born, Z, A, THETA, FILL_STEP, DNU)
f_alt = POOL.submit(rr.tune, data, my_model.born_alt, Z, A, THETA, FILL_STEP, DNU)
(scales, rad_before), (scales_alt, _) = f_nom.result(), f_alt.result()
for e0 in scales:
    say("TUNE", f"E0 = {e0:7.1f} MeV: model x {scales[e0]:.4f} (alternative model x {scales_alt[e0]:.4f})")
if len(scales) > 1:
    say("TUNE", "between measured energies the factor is interpolated; outside, the nearest one is used")

# -----------------------------------------------------------------------------------------------
print("Steps 5-7  fill with radiated model spectra, merge the data, unfold (nominal and the step-8 variations)")


def run(model, sc, fill_step=FILL_STEP, options=None, material=1.0, extend=True):
    d = [dict(s, t_after=material * s["t_after"]) for s in data]
    spectra, source, born_rad = rr.build_input(d, model, sc, Z, A, THETA, fill_step, DNU, options, extend)
    return rr.unfold_data(spectra, Z, A, THETA, options), spectra, source, born_rad


jobs = {
    "nominal": (my_model.born, scales, {}),
    "other model": (my_model.born_alt, scales_alt, {}),
    f"model spectra every {2 * FILL_STEP:g} MeV": (my_model.born, scales, {"fill_step": 2 * FILL_STEP}),
    "Delta = 5 MeV": (my_model.born, scales, {"options": {"delta": 5}}),
    "Delta = 20 MeV": (my_model.born, scales, {"options": {"delta": 20}}),
    "t_after +10 %": (my_model.born, scales, {"material": 1.1}),
}
futures = {k: POOL.submit(run, m, sc, **kw) for k, (m, sc, kw) in jobs.items()}
res = {k: f.result() for k, f in futures.items()}
nominal, spectra, source, (born_m, rad_m) = res["nominal"]
say("INPUT", f"radcor input: {source.count('model')} model spectra + {source.count('data')} measured spectra, "
             f"{sum(len(s['nu']) for s in spectra)} points")
for s, src in zip(spectra, source):
    if src == "data":
        n_data = int(s["is_data"].sum())
        say("INPUT", f"E0 = {s['E0']:7.1f} MeV: {n_data} measured points + {len(s['nu']) - n_data} model points "
                     f"outside the measured range")
say("UNFLD", f"converged: largest change in the last pass {100 * max(r['converged'] for r in nominal):.4f} %")

# The model-ratio method, on the same tuned model
ratio = rr.ratio_correction(data, born_m, rad_m)

# -----------------------------------------------------------------------------------------------
print("Step 8  systematic errors: change one thing at a time")
syst2 = [np.zeros(len(s["nu"])) for s in data]
variations = {}
for k in list(jobs)[1:]:
    rel = [v["born"] / n["born"] - 1 for v, n in zip(res[k][0], nominal)]
    variations[k] = rel
    for i, r in enumerate(rel):
        syst2[i] += r ** 2
    say("SYST", f"{k:30s} median {100 * np.median(np.concatenate(rel)):+6.2f} %   "
                f"max {100 * np.max(np.abs(np.concatenate(rel))):6.2f} %")
for i, n in enumerate(nominal):
    rel_ratio = ratio[i]["born"] / n["born"] - 1
    say("SYST", f"E0 = {n['E0']:7.1f}: ratio method vs unfolding: median {100 * np.median(rel_ratio):+6.2f} %   "
                f"max {100 * np.max(np.abs(rel_ratio)):6.2f} %")

# -----------------------------------------------------------------------------------------------
# Output
for n, r, s2, d in zip(nominal, ratio, syst2, data):
    n["syst_rc"] = np.sqrt(s2) * n["born"]          # systematic error of the radiative correction
    n["syst_data"] = d["syst"] * n["born"] / n["xs"]  # experimental systematic error, scaled
    n["born_ratio"] = r["born"]
rr.write_result(os.path.join(OUT, "result.csv"), nominal,
                header=f"radcor++ recipe: data {os.path.basename(DATA_FILE)}, model my_model.born\n"
                       "born: unfolded Born cross section; stat: its statistical error (stat_in / C);\n"
                       "syst_rc: radiative-correction systematic (step 8); born_ratio: model-ratio method")
print(f"wrote {OUT}/result.csv and figures")

# -----------------------------------------------------------------------------------------------
# Figures
C_DATA, C_MODEL, C_GREY, C_INK, C_ALT = "#1f5fa8", "#d9822b", "#9a9a9a", "#2a2a2a", "#7a4fa3"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "legend.frameon": False})


def save(fig, name):
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=150)
    plt.close(fig)


# Step 1: coverage
cov = rr.coverage(data, THETA, A)
fig, ax = plt.subplots(figsize=(6.4, 4.6))
es_lo, es_hi = min(c["es_min"] for c in cov), max(c["E0"] for c in cov)
ep_lo = min(c["ep_min"] for c in cov)
x = np.linspace(es_lo, es_hi, 300)
ax.fill_between(x, ep_lo, rr.ep_max(x, THETA, A), color=C_MODEL, alpha=0.12, lw=0, label="needed by the integrals")
xx = np.linspace(0.8 * es_lo, 1.05 * es_hi, 300)
ax.plot(xx, rr.ep_max(xx, THETA, A), color=C_GREY, lw=1, label="elastic threshold")
for i, e in enumerate(fill):
    ax.plot([e, e], [ep_lo, rr.ep_max(e, THETA, A)], color=C_MODEL, lw=0.4,
            label=f"from the model: spectra every {FILL_STEP:g} MeV" if i == 0 else None)
for i, s in enumerate(data):
    top = rr.ep_max(s["E0"], THETA, A)
    ax.plot([s["E0"]] * 2, [s["E0"] - s["nu"][0], top], color=C_MODEL, lw=3,
            label="from the model: outside the measured range" if i == 0 else None)
    ax.plot([s["E0"]] * 2, [ep_lo, s["E0"] - s["nu"][-1]], color=C_MODEL, lw=3)
    ax.plot([s["E0"]] * 2, [s["E0"] - s["nu"][-1], s["E0"] - s["nu"][0]], color=C_DATA, lw=3.5, zorder=6,
            label="from the data: measured spectra" if i == 0 else None)
# Numbers on the plot: the highest measured spectrum, its E' range (= E0 - nu), the threshold, the lowest E0
s_top, c_top = data[-1], cov[-1]
e_hi, e_lo = s_top["E0"] - s_top["nu"][0], s_top["E0"] - s_top["nu"][-1]
thr = rr.ep_max(s_top["E0"], THETA, A)
box = dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9)
ax.text(s_top["E0"] - 0.03 * (s_top["E0"] - es_lo), 0.5 * (e_lo + e_hi),
        f"measured at E0 = {s_top['E0']:g} MeV:\nE' = {e_lo:.0f}-{e_hi:.0f} MeV\n"
        f"(nu = E0 - E' = {s_top['nu'][0]:.0f}-{s_top['nu'][-1]:.0f} MeV)",
        ha="right", va="center", fontsize=8, color=C_DATA, bbox=box, zorder=5)
ax.text(s_top["E0"] - 0.03 * (s_top["E0"] - es_lo), thr, f"threshold E' = {thr:.0f} MeV",
        ha="right", va="center", fontsize=8, color=C_INK, bbox=box)
ax.annotate(f"lowest beam energy needed: {es_lo:.0f} MeV\n(lowest E' = {ep_lo:.0f} MeV)",
            xy=(es_lo, ep_lo), xytext=(es_lo + 0.25 * (s_top["E0"] - es_lo), ep_lo + 0.2 * (thr - ep_lo)),
            fontsize=8, color=C_INK, bbox=box, zorder=5, arrowprops=dict(arrowstyle="->", color=C_INK, lw=0.8))
ax.plot([es_lo], [ep_lo], "o", ms=4, color=C_INK)
# Guide lines from the vertical axis to the ends of the measured range and to the threshold, with their values
x_left = 0.8 * es_lo
for y, txt, col in ((e_lo, f"E' = {e_lo:.0f}", C_DATA), (e_hi, f"E' = {e_hi:.0f}", C_DATA), (thr, None, C_GREY)):
    ax.plot([x_left, s_top["E0"]], [y, y], color=col, lw=0.7, ls=(0, (4, 3)), zorder=2)
    if txt:
        ax.text(s_top["E0"] + 0.02 * (s_top["E0"] - es_lo), y, txt, ha="left", va="center", fontsize=8, color=col)
ax.set_xlim(x_left, s_top["E0"] + 0.2 * (s_top["E0"] - es_lo))
ax.set_ylim(ep_lo - 0.12 * (thr - ep_lo), None)
ax.set_xlabel("beam energy E0 [MeV]")
ax.set_ylabel("scattered energy E' = E0 - nu [MeV]")
ax.set_title(f"Step 1: what the correction needs, and who provides it ({THETA:g}°)", loc="left", fontsize=10)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.82), fontsize=8)
save(fig, "step1_coverage")

# Step 4: tuning (one panel per measured spectrum)
fig, axs = plt.subplots(len(data), 1, figsize=(6.4, 2.6 * len(data) + 0.6), squeeze=False)
for ax, s in zip(axs[:, 0], data):
    ax.errorbar(s["nu"], s["xs"], s["stat"], fmt="o", ms=2.5, color=C_DATA, lw=0.8, label="data (radiated)")
    ax.plot(s["nu"], rad_before[s["E0"]], color=C_MODEL, ls=":", lw=1.5, label="model, radiated")
    ax.plot(s["nu"], scales[s["E0"]] * rad_before[s["E0"]], color=C_MODEL, lw=1.6,
            label=f"model, radiated, x {scales[s['E0']]:.3f}")
    ax.set_title(f"Step 4: tune the model, E0 = {s['E0']:g} MeV", loc="left", fontsize=10)
    ax.set_ylabel("cross section")
    ax.legend(fontsize=7.5)
axs[-1, 0].set_xlabel(r"$\nu$ [MeV]")
save(fig, "step4_tuning")

# Steps 5-6: what radcor receives at each measured energy
fig, axs = plt.subplots(len(data), 1, figsize=(6.4, 2.6 * len(data) + 0.6), squeeze=False)
for ax, s in zip(axs[:, 0], [s for s, src in zip(spectra, source) if src == "data"]):
    m = s["is_data"]
    below, above = ~m & (s["nu"] < s["nu"][m][0]), ~m & (s["nu"] > s["nu"][m][-1])
    ax.plot(s["nu"][below], s["xs"][below], color=C_MODEL, lw=1.8, label="from the model (radiated, tuned)")
    ax.plot(s["nu"][above], s["xs"][above], color=C_MODEL, lw=1.8)
    ax.errorbar(s["nu"][m], s["xs"][m], s["stat"][m], fmt="o", ms=2.5, color=C_DATA, lw=0.8, label="from the data")
    ax.set_title(f"Steps 5-6: spectrum given to radcor, E0 = {s['E0']:g} MeV", loc="left", fontsize=10)
    ax.set_ylabel("radiated cross section")
    ax.legend(fontsize=7.5)
axs[-1, 0].set_xlabel(r"$\nu$ [MeV]")
save(fig, "step6_input")

# Step 7: result at each measured energy: Born with errors, and RC
fig, axs = plt.subplots(len(data), 2, figsize=(9.6, 2.8 * len(data) + 0.6), squeeze=False)
for (ax, ax2), n in zip(axs, nominal):
    ax.plot(n["nu"], n["xs"], "o", ms=2, color=C_GREY, label="measured (radiated)")
    ax.fill_between(n["nu"], n["born"] - n["syst_rc"], n["born"] + n["syst_rc"], color=C_DATA, alpha=0.2, lw=0,
                    label="Born, RC systematic")
    ax.errorbar(n["nu"], n["born"], n["stat"], fmt="o", ms=2.5, color=C_DATA, lw=0.8, label="Born (unfolded)")
    ax.set_title(f"Step 7: result, E0 = {n['E0']:g} MeV", loc="left", fontsize=10)
    ax.set_ylabel("cross section")
    ax.legend(fontsize=7.5)
    ax2.plot(n["nu"], n["rc"], color=C_DATA, lw=1.5, label="unfolding")
    ax2.plot(n["nu"], n["xs"] / n["born_ratio"], color=C_MODEL, lw=1.2, ls="--", label="model ratio")
    ax2.set_ylabel(r"RC = $\sigma_{meas}/\sigma_{Born}$")
    ax2.set_title("radiative-correction factor", loc="left", fontsize=10)
    ax2.legend(fontsize=7.5)
axs[-1, 0].set_xlabel(r"$\nu$ [MeV]")
axs[-1, 1].set_xlabel(r"$\nu$ [MeV]")
save(fig, "step7_result")

# Step 8: systematic variations (last measured spectrum = highest energy)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
colors = [C_MODEL, C_ALT, C_DATA, C_DATA, C_GREY]
styles = ["-", "-", "-", "--", "-"]
nu_top = nominal[-1]["nu"]
for (k, rel), c, ls in zip(variations.items(), colors, styles):
    ax.plot(nu_top, 100 * rel[-1], color=c, ls=ls, lw=1.4, label=k)
ax.plot(nu_top, 100 * (ratio[-1]["born"] / nominal[-1]["born"] - 1), color=C_INK, lw=1.0, ls=":",
        label="ratio method instead of unfolding")
ax.axhline(0, color=C_INK, lw=0.8)
ax.set_xlabel(r"$\nu$ [MeV]")
ax.set_ylabel("change of the Born result [%]")
ax.set_title(f"Step 8: systematic variations, E0 = {nominal[-1]['E0']:g} MeV", loc="left", fontsize=10)
ax.legend(fontsize=8)
save(fig, "step8_systematics")
