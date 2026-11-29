#!/usr/bin/env python3
"""Make the "measured" spectra of the recipe example. Not part of a real analysis: there the spectra come
from your experiment.

The true Born cross section (truth_born.csv: Bosted-Mamyan F1F209 for 3He at 15.5 deg, quasi-elastic plus
inelastic) is radiated with radcor on a dense grid of beam energies, then sampled in 20 MeV bins with 1 %
Gaussian noise. No elastic tail is added, which is what a real spectrum looks like after step 2 of the
recipe (elastic tail subtracted).

Writes data_one_energy.csv (3381.8 MeV) and data_three_energies.csv (1725, 2575, 3381.8 MeV) in radcor's
CSV input format. All spectra cover the same range of scattered energy (E' >= 961.8 MeV), as one spectrometer
setting would; truth_born.csv is tabulated for E' >= 900 MeV.
usage: python3 examples/recipe/make_pseudodata.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "python"))
import radcor  # noqa: E402

THETA, Z, A = 15.5, 2, 3
TB, TA = 0.007922, 0.07492        # material before / after the vertex [radiation lengths]
STAT = 0.01
E = 3381.8
NU_E = np.arange(260.0, 2420.1, 20.0)   # measured bins at E; other energies: same fractions of E0

t = np.loadtxt(os.path.join(HERE, "truth_born.csv"), delimiter=",", comments=("#", "E0"))
energies = np.unique(t[:, 0])
grid = []
for e in energies:
    m = t[t[:, 0] == e]
    first = max(np.nonzero(m[:, 2])[0][0] - 1, 0)
    grid.append(dict(E0=e, nu=m[first:, 1], xs=m[first:, 2], t_before=TB, t_after=TA))
r = radcor.radiate(grid, Z=Z, A=A, theta=THETA, options=radcor.CLEAN)
rad, k = {}, 0
for s in grid:
    rad[s["E0"]] = (s["nu"], np.asarray(r["rad_model"][k:k + len(s["nu"])]))
    k += len(s["nu"])

rng = np.random.default_rng(12345)


def measured(e0):
    """Spectrum at beam energy e0: same spectrometer range in E' as at E (E' >= E - 2420 MeV), starting at the
    same fraction of e0 in nu, 20 MeV bins."""
    nu = NU_E if e0 == E else np.arange(5 * round(e0 * NU_E[0] / E / 5), e0 - (E - NU_E[-1]) + 0.1, 20.0)
    true_rad = np.interp(nu, *rad[e0])
    return dict(E0=e0, nu=nu, xs=true_rad * (1 + STAT * rng.standard_normal(len(nu))), stat=STAT * true_rad,
                t_before=TB, t_after=TA, title=f"pseudo-data {e0:g} MeV")


def write(path, spectra):
    """Write the spectra with only the columns a user has to provide (radcor CSV input format)."""
    with open(path, "w") as f:
        f.write("# Measured inclusive cross sections, 3He, one row per point (pseudo-data of the recipe example).\n"
                "# E0 beam energy [MeV]; nu = E0 - E' [MeV]; xs radiated cross section d2sigma/dOmega dE' with the\n"
                "# elastic radiative tail subtracted [nb/(sr GeV)]; stat, syst its errors; t_before, t_after the\n"
                "# material before / after the scattering vertex [radiation lengths], including half the target.\n")
        f.write(f"#! Z={Z} A={A} theta={THETA}\n")
        f.write("E0,nu,xs,stat,syst,t_before,t_after\n")
        for s in spectra:
            for j in range(len(s["nu"])):
                f.write(f"{s['E0']:g},{s['nu'][j]:g},{s['xs'][j]:.6g},{s['stat'][j]:.4g},0,"
                        f"{s['t_before']:g},{s['t_after']:g}\n")


spec = {e: measured(e) for e in (1725.0, 2575.0, E)}
write(os.path.join(HERE, "data_one_energy.csv"), [spec[E]])
write(os.path.join(HERE, "data_three_energies.csv"), [spec[e] for e in (1725.0, 2575.0, E)])
print("wrote data_one_energy.csv, data_three_energies.csv")
