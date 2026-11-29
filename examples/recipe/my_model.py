"""The Born model used by the recipe example.

In your analysis this file is YOUR model: a function born(E0, nu) that returns the Born cross section at
the scattering angle of your data, for one beam energy E0 [MeV] and an array of energy transfers nu [MeV],
in the same units as your measured cross sections. Quasi-elastic plus inelastic; no elastic peak. Typical
choices: Bosted-Mamyan F1F2-09/F1F2-21 for nuclei, Christy-Bosted for the proton.

In this example the model is deliberately imperfect, so that the recipe has something to correct: it is the
"true" cross section of the example (truth_born.csv, which a real analysis does not have) distorted by
  - a wrong normalisation (x0.8),
  - a wrong shape in nu (+-6 %),
  - a wrong beam-energy dependence (up to +18 % at the lowest beam energies; born_alt: the opposite sign).
born_alt is the second model used for the systematic error.
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
THETA, Z, A = 15.5, 2, 3          # the angle and target the model is for
E_REF = 3381.8                    # beam energy at which the distortion vanishes (the measured one)

_t = np.loadtxt(os.path.join(HERE, "truth_born.csv"), delimiter=",", comments=("#", "E0"))
_rows = {e: (_t[_t[:, 0] == e, 1], _t[_t[:, 0] == e, 2]) for e in np.unique(_t[:, 0])}
_E = np.array(sorted(_rows))


def _truth(e0, nu):
    """True Born cross section, interpolated linearly in nu and in beam energy (25 MeV grid)."""
    nu = np.asarray(nu, dtype=float)
    i = int(np.clip(np.searchsorted(_E, e0), 1, len(_E) - 1))
    e_lo, e_hi = _E[i - 1], _E[i]
    lo = np.interp(nu, *_rows[e_lo], left=0.0, right=0.0)
    hi = np.interp(nu, *_rows[e_hi], left=0.0, right=0.0)
    w = (e0 - e_lo) / (e_hi - e_lo)
    return (1 - w) * lo + w * hi


def _distorted(e0, nu, tilt):
    nu = np.asarray(nu, dtype=float)
    return 0.8 * (1 + 0.15 * (nu / e0 - 0.4)) * (1 + tilt * (1 - e0 / E_REF)) * _truth(e0, nu)


def born(e0, nu):
    """Nominal model."""
    return _distorted(e0, nu, +0.25)


def born_alt(e0, nu):
    """Alternative model, for the systematic error."""
    return _distorted(e0, nu, -0.25)


def truth(e0, nu):
    """Only for checking the example: the true Born cross section."""
    return _truth(e0, nu)
