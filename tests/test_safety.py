#!/usr/bin/env python3
"""Input-safety tests: behaviours of the original program that radcor++ replaces by a stop or a
warning (manual, chapter "Known limitations and defects"):

  B-13  an interior point with xs <= 0 stops the run (and fails `radcor check`); with
        fill_nonpositive=1 it is replaced by the mean of its neighbours, as in the original;
  B-8   a zero input point at a spectrum edge runs, with a warning and finite error columns;
  B-6   finite_acc=1 with an acceptance table that does not cover the data stops the run unless
        acc_extrapolate=1 (checked on the E94-010 input, where the 5058 MeV table is too short).

Uses examples/mini/mini.csv and data/e94010/unpol. Needs build/radcor."""
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.join(HERE, "..")
EXE = os.path.join(TOP, "build", "radcor")
fails = []


def run(args):
    return subprocess.run([EXE] + args, capture_output=True, text=True)


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail and not ok else ""))
    if not ok:
        fails.append(name)


def mini_with(tmp, changes):
    """mini.csv with xs of (row index among data rows -> new value) changed; returns the path."""
    lines = open(os.path.join(TOP, "examples", "mini", "mini.csv")).read().splitlines()
    out, k = [], -1
    for l in lines:
        if l.startswith("#") or l.startswith("E0,"):
            out.append(l)
            continue
        k += 1
        f = l.split(",")
        if k in changes:
            f[2] = repr(changes[k])
        out.append(",".join(f))
    p = os.path.join(tmp, f"in{len(os.listdir(tmp))}.csv")
    open(p, "w").write("\n".join(out) + "\n")
    return p


def details(path):
    names, rows = None, []
    for l in open(path):
        if l.startswith("#spec"):
            names = l[1:].split()
        elif l.strip() and not l.startswith("#"):
            rows.append([float(x) for x in l.split()])
    return [dict(zip(names, r)) for r in rows]


with tempfile.TemporaryDirectory() as tmp:
    # --- B-13: row 13 is spectrum 2, point 3 (nu=230); neighbours 28077.1 and 7354.06
    bad = mini_with(tmp, {13: -5.0})
    r = run(["unpol", "--input", bad, "--out", f"{tmp}/o.dat", "-q"])
    check("B-13 default run stops on an interior xs <= 0", r.returncode != 0 and "B-13" in r.stderr, r.stderr[-300:])
    r = run(["check", "unpol", "--input", bad])
    check("B-13 radcor check reports it (exit 3)", r.returncode == 3 and "B-13" in r.stdout, r.stdout[-300:])
    r = run(["unpol", "--input", bad, "--out", f"{tmp}/o.dat", "--details", f"{tmp}/d.txt", "-q",
             "--set", "fill_nonpositive=1"])
    ok = r.returncode == 0
    if ok:
        d = [x for x in details(f"{tmp}/d.txt") if x["spec"] == 2 and x["pt"] == 3][0]
        ok = abs(d["xs_in"] - (28077.1 + 7354.06) / 2) < 1e-3 * d["xs_in"]
    check("B-13 fill_nonpositive=1 replaces it by the neighbours' mean", ok, r.stderr[-300:])
    r = run(["unpol", "--input", bad, "--out", f"{tmp}/o.dat", "-q", "--fortran", "--set", "finite_acc=0"])
    check("B-13 --fortran keeps the original behaviour", r.returncode == 0, r.stderr[-300:])

    # --- B-8: first point of spectrum 2 (row 11) set to 0: an edge point, not replaced
    zero = mini_with(tmp, {11: 0.0})
    r = run(["unpol", "--input", zero, "--out", f"{tmp}/z.dat", "-q"])
    vals = [float(x) for l in open(f"{tmp}/z.dat") if not l.startswith("#") for x in l.split()] if r.returncode == 0 else []
    check("B-8 zero input point runs, warns, error columns finite",
          r.returncode == 0 and "B-8" in r.stderr and vals and all(math.isfinite(v) for v in vals), r.stderr[-300:])

    # --- B-6: E94-010 with the acceptance factor; the 5058 MeV table does not cover the data
    data = os.path.join(TOP, "data", "e94010", "unpol")
    r = run(["unpol", "--fortran", "--dir", data, "--out", f"{tmp}/a.dat", "-q", "--set", "acc_extrapolate=0"])
    check("B-6 acceptance table too short stops the run", r.returncode != 0 and "B-6" in r.stderr, r.stderr[-300:])
    r = run(["unpol", "--fortran", "--dir", data, "--out", f"{tmp}/a.dat", "-q"])
    check("B-6 --fortran extrapolates as the original", r.returncode == 0, r.stderr[-300:])

sys.exit(1 if fails else 0)
