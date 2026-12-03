"""Beam-energy interpolation of the Born model (B-11): es_interp=nufrac (Whitney, fixed nu/E_s) against
es_interp=w (fixed nucleon invariant mass W, Mo & Tsai pp. 216-217), tested with radcor++ alone.

A Born model sigma(E, E') is tabulated on a common nu grid (2.5 MeV) at
  6E    : the six E94-010 beam energies, each only over the E' range measured in E94-010;
  dense : a beam energy every 25 MeV from 300 MeV up to the spectrum under test (and every 50 MeV,
          to show that the reference is converged).
radcor++ radiates each set (radiate mode). On the dense grid the two interpolation variables agree
(the interpolation no longer matters), so the dense result is the reference for the 6E runs.
Test points: the measured E' of the E94-010 spectra 1-4 (862, 1717, 2580, 3382 MeV; 15.5 deg),
at the real thicknesses.

The Born model is an analytic 3He toy (quasi-elastic Gaussian with Fermi width, three resonance regions
and a continuum above the pion threshold, dipole Q^2 fall-off). It is not meant to be accurate, only to
have peaks where the physics puts them. The same study with the Bosted-Mamyan Born of rc-externals is in
validation/einterp/ of the project area (same conclusion).

esinterp.py OUTDIR      -> OUTDIR/esinterp.npz, a summary table on stdout and OUTDIR/esinterp.pdf
esinterp.py OUTDIR plot -> only the figure, from OUTDIR/esinterp.npz (~5 min for the full run)
"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "python"))
import radcor

E6 = [862.0, 1716.9, 2580.5, 3381.8, 4238.6, 5058.2]
EPRANGE = {1: (442.5, 852.3), 2: (751.9, 1678.9), 3: (685.5, 2495.6), 4: (961.8, 3237.4)}  # measured E' [MeV]
TB = {1: (0.007184, 0.04166), 2: (0.007922, 0.07492), 3: (0.007269, 0.03739), 4: (0.007922, 0.07492)}
THETA, MN, E_LOW, DNU = 15.5, 938.919, 300.0, 2.5
S2 = np.sin(np.radians(THETA) / 2) ** 2


def born(E, Ep):
    """Toy 3He Born cross section (arbitrary units) at beam energy E, scattered energy Ep [MeV]."""
    E, Ep = np.broadcast_arrays(np.asarray(E, float), np.asarray(Ep, float))
    nu = E - Ep
    Q2 = 4 * E * Ep * S2
    q = np.sqrt(Q2 + nu ** 2)
    W2 = MN ** 2 + 2 * MN * nu - Q2
    W = np.sqrt(np.maximum(W2, 1.0))
    GD2 = (1 + Q2 / 0.71e6) ** -4
    tau = Q2 / (4 * MN ** 2)
    t2 = np.tan(np.radians(THETA) / 2) ** 2
    # quasi-elastic: peak at Q^2/2M + 10 MeV, Fermi width ~ q kF / M / sqrt(5)
    s = 0.11 * q
    qe = GD2 * (2 + 1.0 * tau * (1 + 2 * (1 + tau) * t2) * 3 * 2.79 ** 2) \
        * np.exp(-0.5 * ((nu - Q2 / (2 * MN) - 10) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    qe = qe * np.clip((nu - 5.5) / 10, 0, 1)
    # resonances (Delta(1232), second and third regions), Fermi-smeared Breit-Wigners in W,
    # above the pion threshold W > M + m_pi; continuum W2 ~ F2/nu with a slow Q^2 dependence
    thr = 1 / (1 + np.exp(-(W - 1090) / 25))
    smear = 2.35 * q * 230 / (np.sqrt(3) * 1300)
    res = 0.0
    for m, g, a in ((1232, 120, 1.0e-3), (1520, 110, 0.45e-3), (1680, 120, 0.35e-3)):
        gam = np.sqrt(g ** 2 + smear ** 2)
        res = res + 1.5 * a * Q2 / (Q2 + 0.15e6) * (1 + Q2 / 0.71e6) ** -3 * gam * m ** 3 / ((W2 - m ** 2) ** 2 + (m * gam) ** 2)
    delta = res * thr
    cont = 0.6e-3 * thr * (1 - np.exp(-(W - 1078) / 400).clip(max=1)) * MN / np.maximum(nu, 1) \
        * (Q2 / (Q2 + 0.3e6)) / (1 + Q2 / 4.0e6)
    sig = (qe + delta + cont) / (E ** 2)    # rough 1/E^2 of the Mott factor; radcor divides it out anyway
    sig = np.where((nu > 0) & (Ep > 0) & np.isfinite(sig), sig, 0.0)
    return np.maximum(sig, 0.0)


def spectrum(E, top, measured, tb=0.0, ta=0.0, test_ep=None):
    nu = np.arange(2.0, E - E_LOW + 1e-9, DNU)
    k = E6.index(E) + 1 if E in E6 else None
    if measured and k in EPRANGE:
        lo, hi = EPRANGE[k]
        nu = nu[(nu >= E - hi - 1e-9) & (nu <= E - lo + 1e-9)]
    if test_ep is not None:
        nu = np.unique(np.round(np.r_[nu, E - test_ep], 6))
    xs = born(E, E - nu)
    return dict(E0=E, nu=nu, xs=xs, stat=0.01 * xs + 1e-300, t_before=tb, t_after=ta)


def test_points(top):
    lo, hi = EPRANGE[top]
    return np.linspace(hi, lo, 21)


def run(energies, top, measured, interp):
    Etop = E6[top - 1]
    ep = test_points(top)
    sp = [spectrum(E, top, measured, *(TB[top] if E == Etop else (0, 0)), test_ep=ep if E == Etop else None)
          for E in energies]
    r = radcor.radiate(sp, Z=2, A=3, theta=THETA, options={"es_interp": interp})
    nu = sp[-1]["nu"]; k = len(r["rad_model"]) - len(nu)
    idx = [k + int(np.argmin(abs(nu - (Etop - e)))) for e in ep]
    return np.array(r["rad_model"])[idx], np.array(r["xs_in"])[idx]


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    res = {}
    for top in (1, 2, 3, 4):
        Etop = E6[top - 1]
        dense = lambda de: list(np.arange(E_LOW, Etop - 1e-6, de)) + [Etop]
        ref, born_pts = run(dense(25.0), top, False, "w")
        res[f"nu{top}"] = Etop - test_points(top)
        res[f"rc{top}"] = ref / born_pts
        res[f"dense_nufrac{top}"] = 100 * (run(dense(25.0), top, False, "nufrac")[0] / ref - 1)
        res[f"dense50_w{top}"] = 100 * (run(dense(50.0), top, False, "w")[0] / ref - 1)
        for m in ("nufrac", "w"):
            res[f"6E_{m}{top}"] = 100 * (run(E6[:top], top, True, m)[0] / ref - 1)
        print(f"spectrum {top} ({Etop:.0f} MeV): deviation from the dense reference [%], points 2..21 "
              f"(point 1 is the spectrum's own low-nu edge)")
        for lab in ("dense_nufrac", "dense50_w", "6E_nufrac", "6E_w"):
            x = res[f"{lab}{top}"][1:]
            print(f"   {lab:13s} median |dev| {np.median(abs(x)):5.2f}   max |dev| {abs(x).max():5.2f}")
    np.savez(f"{out}/esinterp.npz", **res)
    plot(res, f"{out}/esinterp.pdf")


def plot(res, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(12, 3.2), sharey=True)
    for k, a in enumerate(ax, start=1):
        nu = res[f"nu{k}"][1:]          # point 1: the spectrum's own low-nu edge, the same in all runs
        a.axhline(0, color="0.6", lw=0.8)
        a.plot(nu, res[f"6E_nufrac{k}"][1:], "o-", ms=3, label=r"6 energies, fixed $\nu/E$ (Fortran)")
        a.plot(nu, res[f"6E_w{k}"][1:], "s-", ms=3, label=r"6 energies, fixed $W$ (default)")
        a.plot(nu, res[f"dense_nufrac{k}"][1:], ":", color="k", label=r"dense grid, fixed $\nu/E$")
        a.set_title(f"{E6[k-1]:.0f} MeV", fontsize=10)
        a.set_xlabel(r"$\nu$ [MeV]")
        a.set_ylim(-8, 8)
    ax[0].set_ylabel("radiated / reference $-1$ [%]")
    ax[0].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(path)


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "plot":
        plot(dict(np.load(f"{sys.argv[1]}/esinterp.npz")), f"{sys.argv[1]}/esinterp.pdf")
    else:
        main()
