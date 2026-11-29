"""Unfolding real data with incomplete kinematic coverage (manual, chapter "Correcting your data").

To correct one measured point, the radiating integrals need the Born cross section at every lower beam
energy (same E') and every higher E' (same beam energy), down to the elastic threshold, all at the same
angle: a triangle in the (E_s, E') plane. Measured spectra cover only part of it. This module fills the rest
with a Born model tuned to the data, unfolds, and returns the measured points only.

What you provide
  data   : the measured spectra, i.e. radiated cross sections at one angle, with the elastic radiative tail
           already subtracted, as a radcor CSV file (read_csv) or a list of dicts
           {E0, nu, xs, stat, syst, t_before, t_after} (energies in MeV, thicknesses in radiation lengths)
  model  : a function born(E0, nu) -> Born cross section (same units as the data) at the same angle, for
           arrays of nu at one beam energy E0 [MeV]; quasi-elastic + inelastic, no elastic peak
  target : Z, A, theta [deg]

What it does (one function per step of the manual)
  coverage(...)        step 1   the triangle each measured spectrum needs
  tune(...)            step 4   scale factor(s) of the model: radiated model vs data, at each measured E0
  build_input(...)     steps 5-6  dense radiated model spectra + the measured spectra extended by the model
  unfold_data(...)     step 7   unfold, keep the measured points, statistical errors divided by C
  ratio_correction(...)         the alternative: data * Born_model / radiated_model

    import radcor_recipe as rr
    target, data = rr.read_csv("my_data.csv")
    res = rr.correct(data, my_model, **target)          # steps 4-7 in one call
    res["born"], res["stat"], res["rc"], res["born_ratio"]

All radcor runs use double precision and the clean settings (radcor.CLEAN) unless options say otherwise.
"""
import csv
import os

import numpy as np

import radcor

AMU = 931.494  # MeV; the target mass is A * AMU, as in the radcor engine


# ------------------------------------------------------------------------------------------------
# Kinematics
# ------------------------------------------------------------------------------------------------
def ep_max(es, theta, A):
    """Highest scattered energy reachable at beam energy es: elastic scattering on the whole nucleus."""
    s2 = np.sin(np.radians(theta) / 2) ** 2
    return es / (1 + 2 * es * s2 / (A * AMU))


def es_min(ep, theta, A):
    """Lowest beam energy that can produce scattered energy ep (inverse of ep_max)."""
    s2 = np.sin(np.radians(theta) / 2) ** 2
    return ep / (1 - 2 * ep * s2 / (A * AMU))


def coverage(data, theta, A):
    """Step 1. For each measured spectrum: the beam-energy range and the lowest E' the integrals need.
    Returns a list of dicts {E0, ep_min, es_min, nu_first, nu_last}."""
    out = []
    for s in data:
        ep_low = s["E0"] - np.max(s["nu"])
        out.append(dict(E0=s["E0"], ep_min=ep_low, es_min=float(es_min(ep_low, theta, A)),
                        nu_first=float(np.min(s["nu"])), nu_last=float(np.max(s["nu"]))))
    return out


# ------------------------------------------------------------------------------------------------
# Input
# ------------------------------------------------------------------------------------------------
def read_csv(path):
    """Read a radcor CSV input file (unpolarized). Returns (target, spectra): target = {Z, A, theta},
    spectra = list of dicts with E0, nu, xs, stat, syst (arrays) and t_before, t_after."""
    target, rows = {}, []
    with open(path) as f:
        lines = []
        for line in f:
            if line.startswith("#!"):
                for kv in line[2:].split():
                    k, v = kv.split("=", 1)
                    if k in ("Z", "A", "theta"):
                        target[k] = float(v)
            elif not line.startswith("#") and line.strip():
                lines.append(line)
    for r in csv.DictReader(lines):
        rows.append(r)
    spectra = {}
    for r in rows:
        e0 = float(r["E0"])
        s = spectra.setdefault(e0, dict(E0=e0, nu=[], xs=[], stat=[], syst=[],
                                         t_before=float(r.get("t_before") or 0) + 0.5 * float(r.get("t_target") or 0),
                                         t_after=float(r.get("t_after") or 0) + 0.5 * float(r.get("t_target") or 0)))
        s["nu"].append(float(r["nu"]))
        s["xs"].append(float(r["xs"]))
        s["stat"].append(float(r.get("stat") or 0))
        s["syst"].append(float(r.get("syst") or 0))
    out = [dict(s, **{k: np.array(s[k]) for k in ("nu", "xs", "stat", "syst")}) for s in spectra.values()]
    return target, sorted(out, key=lambda s: s["E0"])


# ------------------------------------------------------------------------------------------------
# Model spectra
# ------------------------------------------------------------------------------------------------
def nu_grid(e0, ep_low, theta, A, dnu):
    """nu values for a model spectrum at beam energy e0: from the elastic threshold to e0 - ep_low."""
    nu0 = e0 - ep_max(e0, theta, A)
    first = dnu * (np.floor(nu0 / dnu) + 1)
    last = max(e0 - ep_low, first + 3 * dnu)  # at least a few points, also for spectra right at threshold
    return np.arange(first, last + 0.5 * dnu, dnu)


def fill_energies(data, theta, A, step):
    """Beam energies of the model spectra: from below the lowest es_min needed by any measured spectrum up
    to the highest measured beam energy, every `step` MeV, and four times denser in the first 30 % above
    es_min, where the quasi-elastic peaks of the lowest beam energies are narrow and the lowest-E' points
    are most sensitive to the spacing. The measured energies themselves are excluded."""
    cov = coverage(data, theta, A)
    e_min = min(c["es_min"] for c in cov)
    lo = step * np.floor(e_min / step)
    hi = max(s["E0"] for s in data)
    dense = np.arange(lo, min(1.3 * e_min, hi), step / 4)
    coarse = np.arange(dense[-1] + step / 4 if len(dense) else lo, hi, step)
    measured = [s["E0"] for s in data]
    return [float(e) for e in np.r_[dense, coarse] if min(abs(e - m) for m in measured) > 0.5 * step]


def _material(e0, data):
    """Thicknesses for a model spectrum at e0: those of the nearest measured spectrum."""
    s = min(data, key=lambda s: abs(s["E0"] - e0))
    return s["t_before"], s["t_after"]


def _scale_of(e0, scales):
    """Model scale factor at beam energy e0: interpolated between the measured energies, constant outside."""
    es = sorted(scales)
    return float(np.interp(e0, es, [scales[e] for e in es]))


def model_born_spectra(model, data, theta, A, fill_step=25.0, dnu=5.0, scales=None, extra=()):
    """Born model spectra at the fill energies and at the measured energies (sorted by E0).
    scales: {E0_measured: factor} (None = 1). Returns a list of spectrum dicts."""
    ep_low = min(c["ep_min"] for c in coverage(data, theta, A))
    energies = sorted(set(fill_energies(data, theta, A, fill_step)) | {s["E0"] for s in data} | set(extra))
    out = []
    for e0 in energies:
        nu = nu_grid(e0, ep_low, theta, A, dnu)
        k = 1.0 if scales is None else _scale_of(e0, scales)
        tb, ta = _material(e0, data)
        out.append(dict(E0=e0, nu=nu, xs=k * np.asarray(model(e0, nu), dtype=float), stat=np.zeros(len(nu)),
                        t_before=tb, t_after=ta))
    return out


def radiate_spectra(spectra, Z, A, theta, options=None):
    """Radiate Born spectra with radcor; returns one array of radiated values per spectrum."""
    opts = dict(radcor.CLEAN)
    opts.update(options or {})
    r = radcor.radiate(spectra, Z=Z, A=A, theta=theta, options=opts)
    out, k = [], 0
    for s in spectra:
        out.append(np.asarray(r["rad_model"][k:k + len(s["nu"])]))
        k += len(s["nu"])
    return out


# ------------------------------------------------------------------------------------------------
# Steps 4-7
# ------------------------------------------------------------------------------------------------
def tune(data, model, Z, A, theta, fill_step=25.0, dnu=5.0, options=None):
    """Step 4. Radiate the model and compare it with each measured spectrum (radiated vs radiated).
    Returns ({E0: scale factor}, {E0: radiated model at the measured nu, before scaling})."""
    born = model_born_spectra(model, data, theta, A, fill_step, dnu)
    rad = radiate_spectra(born, Z, A, theta, options)
    scales, rad_at = {}, {}
    for s in data:
        i = [b["E0"] for b in born].index(s["E0"])
        r = np.interp(s["nu"], born[i]["nu"], rad[i])
        w = 1 / np.where(s["stat"] > 0, s["stat"], np.abs(s["xs"]) * 0.01 + 1e-300) ** 2
        scales[s["E0"]] = float(np.sum(w * s["xs"] * r) / np.sum(w * r ** 2))
        rad_at[s["E0"]] = r
    return scales, rad_at


def build_input(data, model, scales, Z, A, theta, fill_step=25.0, dnu=5.0, options=None, extend=True):
    """Steps 5-6. Dense radiated model spectra (scaled by the tuning) with the measured spectra in place.
    Each measured spectrum is extended with the radiated model below its first point and above its last one
    (extend=False keeps the measured points only). Returns (spectra, source), where source[i] is "data" or
    "model" for spectrum i, and the radiated model spectra (for the ratio method)."""
    born = model_born_spectra(model, data, theta, A, fill_step, dnu, scales)
    rad = radiate_spectra(born, Z, A, theta, options)
    meas = {s["E0"]: s for s in data}
    spectra, source = [], []
    for b, r in zip(born, rad):
        if b["E0"] in meas:
            m = meas[b["E0"]]
            lo, hi = (b["nu"] < m["nu"][0], b["nu"] > m["nu"][-1]) if extend else (b["nu"] < -1, b["nu"] < -1)
            z = lambda n: np.zeros(int(n))  # noqa: E731
            spectra.append(dict(E0=b["E0"], t_before=m["t_before"], t_after=m["t_after"],
                                nu=np.r_[b["nu"][lo], m["nu"], b["nu"][hi]],
                                xs=np.r_[r[lo], m["xs"], r[hi]],
                                stat=np.r_[z(lo.sum()), m["stat"], z(hi.sum())],
                                syst=np.r_[z(lo.sum()), m["syst"], z(hi.sum())],
                                is_data=np.r_[z(lo.sum()), np.ones(len(m["nu"])), z(hi.sum())].astype(bool)))
            source.append("data")
        else:
            spectra.append(dict(E0=b["E0"], t_before=b["t_before"], t_after=b["t_after"], nu=b["nu"], xs=r,
                                stat=np.zeros(len(r)), syst=np.zeros(len(r)), is_data=np.zeros(len(r), bool)))
            source.append("model")
    return spectra, source, (born, rad)


def unfold_data(spectra, Z, A, theta, options=None):
    """Step 7. Unfold the merged input and return the measured points only, per measured spectrum:
    list of dicts {E0, nu, xs, born, stat, stat_radcor, rc, tail_Es, tail_Ep, soft, converged}.
    stat is the statistical error of the unfolded point, stat_in / C (manual, Eq. for the statistical
    error); stat_radcor is the column written by radcor, which keeps the relative error of the input."""
    opts = dict(radcor.CLEAN)
    opts.update(options or {})
    clean = [{k: v for k, v in s.items() if k != "is_data"} for s in spectra]
    r = radcor.unfold(clean, Z=Z, A=A, theta=theta, options=opts)
    out, k = [], 0
    for s in spectra:
        n = len(s["nu"])
        m = s["is_data"]
        if m.any():
            sl = {key: np.asarray(r[key][k:k + n])[m] for key in
                  ("xs_in", "xs_born", "stat", "soft", "tail_Es", "tail_Ep", "prev")}
            stat_in = s["stat"][m]
            out.append(dict(E0=s["E0"], nu=s["nu"][m], xs=sl["xs_in"], born=sl["xs_born"],
                            stat=stat_in / sl["soft"], stat_radcor=sl["stat"],
                            rc=sl["xs_in"] / sl["xs_born"], tail_Es=sl["tail_Es"], tail_Ep=sl["tail_Ep"],
                            soft=sl["soft"],
                            converged=float(np.max(np.abs(sl["xs_born"] / np.where(sl["prev"] != 0, sl["prev"], 1) - 1)))))
        k += n
    return out


def ratio_correction(data, born_spectra, rad_spectra):
    """The model-ratio method: born = data * Born_model / radiated_model at each measured point.
    born_spectra, rad_spectra: the third value returned by build_input."""
    out = []
    for s in data:
        i = [b["E0"] for b in born_spectra].index(s["E0"])
        b = np.interp(s["nu"], born_spectra[i]["nu"], born_spectra[i]["xs"])
        r = np.interp(s["nu"], born_spectra[i]["nu"], rad_spectra[i])
        out.append(dict(E0=s["E0"], nu=s["nu"], born=s["xs"] * b / r, stat=s["stat"] * b / r))
    return out


def correct(data, model, Z, A, theta, fill_step=25.0, dnu=5.0, options=None):
    """Steps 4-7 in one call. Returns a dict per measured spectrum with the unfolded result (born, stat,
    rc, tails), the ratio-method result (born_ratio), and the tuning factor (scale)."""
    scales, _ = tune(data, model, Z, A, theta, fill_step, dnu, options)
    spectra, _, (born_m, rad_m) = build_input(data, model, scales, Z, A, theta, fill_step, dnu, options)
    res = unfold_data(spectra, Z, A, theta, options)
    ratio = ratio_correction(data, born_m, rad_m)
    for r, q in zip(res, ratio):
        r["born_ratio"], r["stat_ratio"], r["scale"] = q["born"], q["stat"], scales[r["E0"]]
    return res


def write_result(path, results, header=""):
    """Write the corrected points as CSV: E0, nu, xs (measured, radiated), stat, born, stat_born, rc,
    born_ratio, and any extra arrays present (e.g. syst)."""
    cols = ["E0", "nu", "xs", "born", "stat", "rc", "born_ratio"]
    extra = [k for k in results[0] if k.startswith("syst")]
    with open(path, "w") as f:
        if header:
            f.write("".join(f"# {l}\n" for l in header.splitlines()))
        f.write(",".join(cols + extra) + "\n")
        for r in results:
            for j in range(len(r["nu"])):
                row = [r["E0"]] + [r[c][j] for c in cols[1:] + extra]
                f.write(",".join(f"{v:.6g}" for v in row) + "\n")
