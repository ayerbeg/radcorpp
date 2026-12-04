#!/usr/bin/env python3
"""Physics tests with the radcor++ defaults (no E94-010-specific collisional loss or acceptance
factor). They do not compare with the Fortran; they check properties the result must have.

  closure     E94-010 data. unfold(radiate(B)) == B, where B is the unfolded Born of the data.
              Tests the unfolding iteration and the interpolation, not the kernel (same kernel
              both ways). Strict, and on every point including the spectrum edges (the
              1e-5 TERP offset, B-12, breaks it there by 0.85%).
  simpson     E94-010 data. Simpson integrals converged: simpson_min=400, simpson_step=0.25
              against the defaults (80, 1 MeV).
  delta_data  E94-010 data. Born result for Delta = 5 and 20 MeV against 10 MeV. The result is
              NOT Delta-independent (manual, "Dependence on the soft-photon cut"); this is a
              regression guard at the documented level, not a proof of correctness.
  delta_toy   Smooth toy 3He Born (doc/manual/scripts/esinterp.py), radiated with Delta = 1.25,
              5, 10, 20 MeV (fine Simpson). The deviation from Delta = 1.25 must grow linearly
              with Delta (first-order soft-photon error, the behaviour the peaking formula
              predicts), i.e. p90 ratios 10/5 and 20/10 near 2, and stay below a bound at 10 MeV.

Except in closure, the first EDGE points of every spectrum are excluded: there the model is extrapolated below
the first measured point (manual, "Validation"). Tolerances were set from measured values
(test_physics.py TEST --measure) with a margin; the measured values are in the manual.

Usage: test_physics.py closure|simpson|delta_data|delta_toy [--measure]   (needs build/radcor)"""
import csv
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))
import radcor  # noqa: E402

EDGE = 3
NOCL = {"collisional_loss": 0, "finite_acc": 0}
GEO = dict(Z=2, A=3, theta=15.5)
MEASURE = "--measure" in sys.argv
failed = []


def load_spectra():
    exe = radcor.find_executable()
    data = os.path.join(HERE, "..", "data", "e94010", "unpol", "ele-input")
    with tempfile.TemporaryDirectory() as tmp:
        table = os.path.join(tmp, "u.csv")
        subprocess.run([exe, "convert", "unpol", "--input", data, "--to", table, "-q"], check=True)
        rows = list(csv.DictReader(l for l in open(table) if not l.startswith("#")))
    spectra = {}
    for r in rows:
        s = spectra.setdefault(r["E0"], dict(E0=float(r["E0"]), nu=[], xs=[], stat=[], syst=[],
                                             t_before=float(r["t_before"]), t_after=float(r["t_after"]),
                                             rc_sys=float(r["rc_sys"]), title=r["title"]))
        for k in ("nu", "xs", "stat", "syst"):
            s[k].append(float(r[k]))
    return list(spectra.values())


def with_xs(spectra, xs):
    out, k = [], 0
    for s in spectra:
        n = len(s["nu"])
        out.append(dict(s, xs=list(xs[k:k + n])))
        k += n
    return out


def rel(a, b, pt, edge=None):
    r = 100 * np.abs(np.array(a) / np.array(b) - 1)
    return r[np.array(pt) > (EDGE if edge is None else edge)]


def check(name, value, limit, what):
    ok = value <= limit
    if not ok:
        failed.append(name)
    tag = "" if MEASURE else ("PASS" if ok else "FAIL")
    print(f"{tag:4s} {name:12s} {what:34s} {value:9.4f}   (limit {limit})")


def check_range(name, value, lo, hi, what):
    ok = lo <= value <= hi
    if not ok:
        failed.append(name)
    tag = "" if MEASURE else ("PASS" if ok else "FAIL")
    print(f"{tag:4s} {name:12s} {what:34s} {value:9.4f}   (range {lo}-{hi})")


def test_closure():
    sp = load_spectra()
    base = radcor.unfold(sp, **GEO, options=NOCL)
    rad = radcor.radiate(with_xs(sp, base["xs_born"]), **GEO, options=NOCL)["rad_model"]
    r = rel(radcor.unfold(with_xs(sp, rad), **GEO, options=NOCL)["xs_born"], base["xs_born"], base["pt"], edge=0)
    check("closure", np.median(r), 0.01, "median |unfold(radiate(B))/B-1| %")
    check("closure", r.max(), 0.05, "max    |unfold(radiate(B))/B-1| %")


def test_simpson():
    sp = load_spectra()
    base = radcor.unfold(sp, **GEO, options=NOCL)
    fine = radcor.unfold(sp, **GEO, options=dict(NOCL, simpson_min=400, simpson_step=0.25))
    r = rel(fine["xs_born"], base["xs_born"], base["pt"])
    check("simpson", np.median(r), 0.03, "median |fine/default-1| %")
    check("simpson", r.max(), 0.6, "max    |fine/default-1| %")


def test_delta_data():
    sp = load_spectra()
    base = radcor.unfold(sp, **GEO, options=NOCL)
    for d in (5, 20):
        r = rel(radcor.unfold(sp, **GEO, options=dict(NOCL, delta=d))["xs_born"], base["xs_born"], base["pt"])
        check("delta_data", np.median(r), 0.8, f"median |B(D={d})/B(D=10)-1| %")
        check("delta_data", np.percentile(r, 95), 10.0, f"p95    |B(D={d})/B(D=10)-1| %")


def test_delta_toy():
    sys.path.insert(0, os.path.join(HERE, "..", "doc", "manual", "scripts"))
    import esinterp as toy
    sp = []
    for k, E in enumerate(toy.E6[:4], 1):
        nu = np.arange(2.0, E - toy.E_LOW + 1e-9, 2.5)
        xs = toy.born(E, E - nu)
        sp.append(dict(E0=E, nu=nu, xs=xs, stat=0.01 * xs + 1e-300, t_before=toy.TB[k][0], t_after=toy.TB[k][1]))
    fine = {"simpson_step": 0.25, "simpson_min": 200}
    rad, pt = {}, None
    for d in (1.25, 5, 10, 20):
        out = radcor.radiate(sp, **GEO, options=dict(fine, delta=d))
        rad[d], pt = np.array(out["rad_model"]), out["pt"]
    p90 = {d: np.percentile(rel(rad[d], rad[1.25], pt), 90) for d in (5, 10, 20)}
    check("delta_toy", p90[10], 3.0, "p90 |R(D=10)/R(D=1.25)-1| %")
    check_range("delta_toy", p90[10] / p90[5], 1.6, 2.4, "p90 ratio D=10 / D=5")
    check_range("delta_toy", p90[20] / p90[10], 1.6, 2.4, "p90 ratio D=20 / D=10")


TESTS = {"closure": test_closure, "simpson": test_simpson, "delta_data": test_delta_data, "delta_toy": test_delta_toy}

if __name__ == "__main__":
    names = [a for a in sys.argv[1:] if not a.startswith("--")] or list(TESTS)
    for n in names:
        TESTS[n]()
    sys.exit(0 if (MEASURE or not failed) else 1)
