#!/usr/bin/env python3
"""Figures of the radcor manual. Reads the runs made by make_runs.sh; writes PDFs to ../figures.
Also writes figures/numbers.tex with the numbers quoted in the text (so text and plots agree)."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))   # suite root
D = os.path.join(TOP, "doc", "manual", "data")
FIG = os.path.join(TOP, "doc", "manual", "figures")
U = os.path.join(D, "u", "output")
OFFICIAL = os.path.join(TOP, "data", "e94010", "unpol", "expected", "E94010_xs_unfolded.dat_official2004")

# categorical slots in fixed order (reference palette, light mode); one per spectrum, by beam energy
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#d9d8d4"
plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.labelsize": 9,
    "axes.titlesize": 9, "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
    "lines.linewidth": 1.4, "legend.frameon": False, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "axes.spines.top": False, "axes.spines.right": False,
})
W1, W2 = 6.3, 3.05  # full / half text width (in)
NUMS = {}


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    plt.close(fig)
    print("wrote", name)


def det(name, d=U):
    names, rows = None, []
    for line in open(os.path.join(d, name + ".det")):
        if line.startswith("#spec"):
            names = line[1:].split()
        elif line.strip() and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return {n: a[:, k] for k, n in enumerate(names)}


def dat(path):
    """Fortran-style output: E0 nu XSi XSf [XSfc] STAT SYST"""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    a = np.array([[float(x) for x in r] for r in rows])
    out = {"e0": a[:, 0], "nu": a[:, 1], "xsi": a[:, 2], "xsf": a[:, 3]}
    if a.shape[1] == 7:
        out.update(xsfc=a[:, 4], stat=a[:, 5], syst=a[:, 6])
    else:
        out.update(stat=a[:, 4], syst=a[:, 5])
    return out


def ud(name):
    return dat(os.path.join(U, name + ".dat"))


E0S = None


def spectra_of(e0):
    return sorted(set(np.round(e0, 1)))


def label(e):
    return f"{e:.0f} MeV"


def pct(x):
    return 100.0 * x



# ----------------------------------------------------------------------------------------------
# Small multiples: one panel per spectrum, so that each panel carries one to three lines.
GRID_H = 4.6  # height (in) of the 2x3 grids


def grid6(height=GRID_H, sharey=False):
    fig, axs = plt.subplots(2, 3, figsize=(W1, height), sharey=sharey)
    return fig, axs


def finish6(fig, axs, ylabel, xlabel=r"$\nu$ [MeV]", suptitle=None):
    for k, ax in enumerate(axs.flat):
        if k >= 3: ax.set_xlabel(xlabel)
        if k % 3 == 0: ax.set_ylabel(ylabel)
    if suptitle:
        fig.suptitle(suptitle, x=0.01, ha="left", fontsize=9)
    fig.tight_layout(h_pad=0.8, w_pad=0.6)


def clipped(ax, x, y, lo, hi, color, **kw):
    """Plot y, but draw points outside [lo,hi] as triangles on the frame and note the extreme value."""
    yc = np.clip(y, lo, hi)
    ax.plot(x, yc, color=color, **kw)
    over, under = y > hi, y < lo
    if over.any():
        ax.plot(x[over], np.full(over.sum(), hi), "^", color=color, ms=4, clip_on=False, zorder=6)
    if under.any():
        ax.plot(x[under], np.full(under.sum(), lo), "v", color=color, ms=4, clip_on=False, zorder=6)
    return y[over | under]


def offscale_note(ax, vals):
    if len(vals):
        v = vals[np.argmax(abs(vals))]
        ax.text(0.98, 0.04, f"off scale (triangles): up to {v:+.0f}%", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=6.5, color=INK2)


# ----------------------------------------------------------------------------------------------
def fig_spectra():
    d = det("clean_cute10")
    fig, ax = plt.subplots(figsize=(W1, 2.9))
    for s in range(1, 7):
        m = d["spec"] == s
        ax.plot(d["nu"][m], d["xs_in"][m], color=C[s - 1], label=label(d["E0"][m][0]))
    ax.set_yscale("log")
    ax.set_xlabel(r"$\nu = E_s - E_p$ [MeV] (true kinematics)")
    ax.set_ylabel(r"$d^2\sigma/d\Omega\,dE'$  [input units, pb/(MeV sr)]")
    ax.legend(ncol=3, loc="lower center")
    ax.set_title(r"E94-010 input: $^3$He, $\theta=15.5^\circ$, six beam energies (ele-input)", loc="left")
    save(fig, "spectra")


def elastic_ep(es, th, mt):
    s2 = np.sin(np.radians(th) / 2) ** 2
    return es / (1 + 2 * es * s2 / mt)


def elastic_esmin(ep, th, mt):
    s2 = np.sin(np.radians(th) / 2) ** 2
    return ep / (1 - 2 * ep * s2 / mt)


def fig_kinematics():
    d = det("clean_cute10")
    th, mt = 15.5, 3 * 931.494
    fig, ax = plt.subplots(figsize=(W1, 4.0))
    es = np.linspace(0, 5300, 400)
    ax.plot(es, elastic_ep(es, th, mt), color=INK2, lw=1.0, ls="--")
    ax.text(4300, elastic_ep(4300, th, mt) + 120, r"elastic line $E_p=E_{p,\max}(E_s)$", color=INK2, rotation=33,
            fontsize=7.5)
    for s in range(1, 7):
        m = d["spec"] == s
        ax.plot(d["Es"][m], d["Ep"][m], color=C[s - 1], lw=3.2, solid_capstyle="butt", label=label(d["E0"][m][0]))
    # strips for one point
    s, nu0 = 4, 1000.0
    m = d["spec"] == s
    j = np.argmin(abs(d["nu"][m] - nu0))
    Es, Ep = d["Es"][m][j], d["Ep"][m][j]
    s2 = np.sin(np.radians(th) / 2) ** 2
    R = (mt + 2 * Es * s2) / (mt - 2 * Ep * s2)
    Dl = 10.0
    esmin = elastic_esmin(Ep, th, mt)
    epmax = elastic_ep(Es, th, mt)
    ax.annotate("", xy=(esmin, Ep), xytext=(Es - R * Dl, Ep),
                arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1))
    ax.annotate("", xy=(Es, epmax), xytext=(Es, Ep + Dl),
                arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1))
    ax.plot([Es], [Ep], "o", color=INK, ms=6, mec="white", mew=1.5, zorder=5)
    ax.text(esmin - 40, Ep, "tail_Es", ha="right", va="center", fontsize=8, color=INK, fontweight="bold")
    ax.text(Es, epmax + 60, "tail_Ep", ha="center", va="bottom", fontsize=8, color=INK, fontweight="bold")
    ax.text(80, 3900, "point $(E_s,E_p)$ = 3382 MeV, $\\nu\\approx$1000 MeV (black dot)\n"
            r"tail_Es: $\int dE_s'$ at fixed $E_p$, from $E_{s,\min}(E_p)$ to $E_s-R\Delta$" "\n"
            r"tail_Ep: $\int dE_p'$ at fixed $E_s$, from $E_p+\Delta$ to $E_{p,\max}(E_s)$",
            fontsize=7, color=INK, ha="left", va="bottom",
            bbox=dict(facecolor="white", edgecolor=GRID, boxstyle="round,pad=0.3"))
    # lines of constant nu/E through the point (interpolation path of FTCS)
    x = np.linspace(400, 5300, 10)
    ax.plot(x, x * (Ep / Es), color=INK2, lw=0.7, ls=":")
    ax.text(950, 950 * Ep / Es + 50, r"fixed $\nu/E_s$ (Fortran)", fontsize=7, color=INK2, rotation=27)
    # line of constant nucleon invariant mass W through the same point (radcor++ default, Mo-Tsai p. 216)
    MN = 938.919
    w2 = MN ** 2 + 2 * MN * (Es - Ep) - 4 * Es * Ep * s2
    x = np.linspace(1500, 5300, 50)
    ax.plot(x, (x + (MN ** 2 - w2) / (2 * MN)) / (1 + 2 * x * s2 / MN), color=INK, lw=0.9, ls="-.")
    ax.text(4400, (4400 + (MN ** 2 - w2) / (2 * MN)) / (1 + 2 * 4400 * s2 / MN) - 330, r"fixed $W$ (default)",
            fontsize=7, color=INK, rotation=22)
    ax.set_xlim(0, 5400); ax.set_ylim(0, 5100)
    ax.set_xlabel(r"incident energy at the vertex $E_s'$ [MeV]")
    ax.set_ylabel(r"scattered energy at the vertex $E_p'$ [MeV]")
    ax.legend(loc="lower right", ncol=2, title="measured spectra (thick bars)", title_fontsize=7.5, frameon=True, facecolor="white", edgecolor=GRID, framealpha=1)
    save(fig, "kinematics")
    NUMS["stripEs"] = f"{Es:.1f}"; NUMS["stripEp"] = f"{Ep:.1f}"; NUMS["stripR"] = f"{R:.4f}"


def fig_born_rc():
    d = det("clean_cute10")
    fig, axs = plt.subplots(2, 3, figsize=(W1, 4.3), sharex=False)
    for s in range(1, 7):
        ax = axs.flat[s - 1]
        m = d["spec"] == s
        ax.plot(d["nu"][m], d["xs_in"][m], color=INK2, lw=1.0, label="measured (radiated)")
        ax.plot(d["nu"][m], d["xs_born"][m], color=C[s - 1], lw=1.4, label="unfolded Born")
        ax.set_title(label(d["E0"][m][0]), loc="left")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.yaxis.get_offset_text().set_fontsize(7)
        if s > 3: ax.set_xlabel(r"$\nu$ [MeV]")
        if s in (1, 4): ax.set_ylabel(r"$d^2\sigma/d\Omega dE'$")
    axs.flat[0].legend(loc="upper right", fontsize=6.5)
    fig.tight_layout(h_pad=0.6, w_pad=0.6)
    save(fig, "born")

    fig, axs = plt.subplots(2, 3, figsize=(W1, 3.9))
    for s in range(1, 7):
        ax = axs.flat[s - 1]
        m = d["spec"] == s
        ax.axhline(1, color=INK2, lw=0.6)
        ax.plot(d["nu"][m], d["RC"][m], color=C[s - 1])
        ax.set_title(label(d["E0"][m][0]), loc="left")
        ax.set_ylim(bottom=0)
        if s > 3: ax.set_xlabel(r"$\nu$ [MeV]")
        if s in (1, 4): ax.set_ylabel(r"$\sigma_{\rm meas}/\sigma_{\rm Born}$")
    fig.tight_layout(h_pad=0.6, w_pad=0.6)
    save(fig, "rcfactor")


def fig_decomp():
    d = det("clean_cute10")
    fig, axs = plt.subplots(1, 2, figsize=(W1, 2.6), sharey=True)
    for ax, s in zip(axs, (1, 4)):
        m = d["spec"] == s
        nu, meas = d["nu"][m], d["xs_in"][m]
        soft = d["rad_model"][m] - d["tail_Es"][m] - d["tail_Ep"][m]
        ax.axhline(0, color=INK2, lw=0.6)
        ax.plot(nu, soft / meas, color=C[0], label=r"soft$\cdot\tilde\sigma$ (soft+virtual)")
        ax.plot(nu, d["tail_Es"][m] / meas, color=C[1], label=r"tail_Es ($E_s'$ tail)")
        ax.plot(nu, d["tail_Ep"][m] / meas, color=C[2], label=r"tail_Ep ($E_p'$ tail)")
        ax.set_title(label(d["E0"][m][0]), loc="left")
        ax.set_xlabel(r"$\nu$ [MeV]")
    axs[0].set_ylabel(r"fraction of $\sigma_{\rm meas}$")
    axs[1].legend(loc="center right")
    fig.tight_layout(w_pad=0.6)
    save(fig, "decomposition")
    m = d["spec"] == 4
    NUMS["cfactmed"] = f"{np.median(d['soft'][m]):.3f}"



def fig_cute():
    ref = det("clean_cute10")
    lims = {1: (-10, 10), 2: (-10, 10), 3: (-6, 6), 4: (-4, 4), 5: (-4, 4), 6: (-4, 4)}
    fig, axs = grid6(height=4.8)
    for s in range(1, 7):
        ax = axs.flat[s - 1]
        m = ref["spec"] == s
        ax.axhline(0, color=INK2, lw=0.6)
        off = []
        for k, c in enumerate((5, 15, 20)):
            d = det(f"clean_cute{c}")
            r = pct(d["xs_born"][m] / ref["xs_born"][m] - 1)
            off.append(clipped(ax, ref["nu"][m], r, *lims[s], C[k], lw=1.0, label=rf"$\Delta={c}$ MeV"))
        off = np.concatenate(off)
        ax.set_ylim(*lims[s])
        note = f"  (max {off[np.argmax(abs(off))]:+.0f}%)" if len(off) else ""
        ax.set_title(label(ref["E0"][m][0]) + note, loc="left", fontsize=8)
    h, l = axs.flat[0].get_legend_handles_labels()
    finish6(fig, axs, r"$\sigma_{\rm B}(\Delta)/\sigma_{\rm B}(10\,{\rm MeV})-1$ [%]")
    fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.05), fontsize=8)
    save(fig, "cute")

    # composition of one mid-spectrum point vs Delta
    fig, ax = plt.subplots(figsize=(4.2, 2.9))
    s, nu0 = 4, 1000.0
    m = ref["spec"] == s
    j = np.argmin(abs(ref["nu"][m] - nu0))
    cs = [5, 10, 15, 20]
    soft, bb, cc, tot = [], [], [], []
    for c in cs:
        d = det(f"clean_cute{c}")
        mm = d["spec"] == s
        meas = d["xs_in"][mm][j]
        bb.append(d["tail_Es"][mm][j] / meas); cc.append(d["tail_Ep"][mm][j] / meas)
        soft.append((d["rad_model"][mm][j] - d["tail_Es"][mm][j] - d["tail_Ep"][mm][j]) / meas)
        tot.append(d["xs_born"][mm][j] / ref["xs_born"][m][j])
    ax.plot(cs, soft, "o-", color=C[0], ms=5, label=r"soft+virtual, soft$\cdot\tilde\sigma$")
    ax.plot(cs, bb, "s-", color=C[1], ms=5, label="tail_Es")
    ax.plot(cs, cc, "^-", color=C[2], ms=5, label="tail_Ep")
    ax.plot(cs, tot, "D-", color=INK, ms=5, label=r"Born / Born($\Delta$=10 MeV)")
    ax.set_xlabel(r"$\Delta$ = CUTE [MeV]"); ax.set_ylabel(r"fraction of $\sigma_{\rm meas}$")
    ax.set_ylim(0, 1.1)
    ax.set_title(rf"{ref['E0'][m][0]:.0f} MeV, $\nu$={ref['nu'][m][j]:.0f} MeV", loc="left")
    ax.legend(fontsize=7, loc="center right", bbox_to_anchor=(1.0, 0.62))
    save(fig, "cute_point")
    # numbers
    for c in (5, 15, 20):
        d = det(f"clean_cute{c}")
        r = abs(d["xs_born"] / ref["xs_born"] - 1)
        first = np.zeros_like(r, bool)
        for s in range(1, 7):
            idx = np.where(ref["spec"] == s)[0]
            first[idx[:3]] = True
        NUMS[f"cute{c}med"] = f"{pct(np.median(r)):.2f}"
        NUMS[f"cute{c}first"] = f"{pct(r[first].max()):.0f}"
        NUMS[f"cute{c}rest"] = f"{pct(np.percentile(r[~first], 95)):.1f}"
    NUMS["cutepoint"] = f"{pct(max(abs(np.array(tot) - 1))):.2f}"



def fig_numerics():
    ref = det("clean_nitt20")
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    ns = [1, 2, 3, 4, 5, 6, 8, 10, 15]
    mk = ["o", "s", "^", "D", "v", "P"]
    for s in range(1, 7):
        m = ref["spec"] == s
        mx = []
        for n in ns:
            d = det(f"clean_nitt{n}")
            mx.append(max(abs(d["xs_born"][m] / ref["xs_born"][m] - 1).max(), 1e-9))
        ax.plot(ns, mx, marker=mk[s - 1], ms=4.5, color=C[s - 1], label=label(ref["E0"][m][0]))
    ax.set_yscale("log"); ax.set_ylim(5e-8, 2); ax.set_xlim(0.5, 15.5)
    ax.set_xlabel("number of passes NITT"); ax.set_ylabel(r"max $|\sigma^{(n)}_{\rm B}/\sigma^{(20)}_{\rm B}-1|$")
    ax.legend(fontsize=7, ncol=1, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    save(fig, "numerics")

    a, b = det("clean_cute10"), det("clean_num400")
    fig, axs = grid6()
    for s in range(1, 7):
        ax = axs.flat[s - 1]
        m = a["spec"] == s
        ax.axhline(0, color=INK2, lw=0.6)
        ax.plot(a["nu"][m], pct(b["xs_born"][m] / a["xs_born"][m] - 1), color=C[s - 1], lw=1.0)
        ax.set_title(label(a["E0"][m][0]), loc="left")
    finish6(fig, axs, "change [%]")
    save(fig, "simpson")
    r = abs(b["xs_born"] / a["xs_born"] - 1)
    NUMS["simpsonmax"] = f"{pct(r.max()):.2f}"
    for n in (3, 5, 10):
        d = det(f"clean_nitt{n}")
        NUMS[f"it{n}"] = f"{pct(abs(d['xs_born'] / ref['xs_born'] - 1).max()):.2g}"


SWITCHES = [
    ("sw_spence_legacy_0", r"B-1 \texttt{spence\_legacy=0}", r"B-1: spence_legacy=0"),
    ("sw_del_overwrite_0", "", r"B-2: del_overwrite=0"),
    ("sw_spline_bug_0", "", r"B-3: spline_bug=0"),
    ("sw_tbta_lag_0", "", r"B-9: tbta_lag=0"),
    ("sw_es_interp_w", "", r"B-11: es_interp=w"),
    ("sw_terp_offset_0", "", r"B-12: terp_offset=0"),
    ("sw_ejsz_cap_1", "", r"ejsz_cap=1"),
    ("sw_b_1.357", "", r"b=1.357 (Stein A45)"),
    ("sw_legacy_0", "", r"legacy=0 (all fixes)"),
]


def match(a, b):
    ka = {(round(e, 1), round(n, 1)): k for k, (e, n) in enumerate(zip(a["e0"], a["nu"]))}
    ia, ib = [], []
    for k, (e, n) in enumerate(zip(b["e0"], b["nu"])):
        key = (round(e, 1), round(n, 1))
        if key in ka:
            ia.append(ka[key]); ib.append(k)
    return np.array(ia), np.array(ib)



def fig_switches():
    base = ud("legacy_double")
    E = spectra_of(base["e0"])
    nr = len(SWITCHES)
    fig, axs = plt.subplots(nr, 6, figsize=(W1, 8.0), sharey="row", sharex="col")
    rows = []
    for k, (name, _, title) in enumerate(SWITCHES):
        d = ud(name)
        allr = []
        for i, e in enumerate(E):
            ax = axs[k, i]
            m = np.isclose(base["e0"], e)
            r = d["xsf"][m] / base["xsf"][m] - 1
            allr.append(r)
            ax.axhline(0, color=INK2, lw=0.6)
            ax.plot(base["nu"][m], pct(r), color=C[i], lw=0.9)
            ax.tick_params(labelsize=6.5)
            if k == 0: ax.set_title(label(e), fontsize=8)
            if k == nr - 1:
                ax.set_xlabel(r"$\nu$ [MeV]", fontsize=7.5)
                ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2))
        tag, _, sw = title.partition(": ")
        axs[k, 0].set_ylabel((tag + "\n" + sw if sw else tag) + "\n[%]", fontsize=7)
        allr = np.concatenate(allr)
        rows.append((title, pct(np.mean(allr)), pct(abs(allr).max())))
    fig.tight_layout(h_pad=0.5, w_pad=0.3)
    save(fig, "switches")
    with open(os.path.join(FIG, "switch_table.tex"), "w") as f:
        for t, mean, mx in rows:
            f.write(f"\\texttt{{{t.split(': ')[-1].replace('_', chr(92) + '_')}}} & {mean:+.2f} & {mx:.2f} \\\\\n")



def esinterp_numbers():
    """B-11 on the clean E94-010 unfolding: Born with fixed W (default) vs fixed nu/E (Fortran)."""
    a, b = det("clean_nocl"), det("clean_nocl_nufrac")
    m = (a["xs_born"] > 0) & (b["xs_born"] > 0)
    r = pct(abs(a["xs_born"][m] / b["xs_born"][m] - 1))
    NUMS["esimed"] = f"{np.median(r):.1f}"
    NUMS["esimax"] = f"{r.max():.0f}"
    NUMS["esifrac"] = f"{100 * np.mean(r > 2):.0f}"


def fig_precision():
    a, b = ud("legacy_float"), ud("legacy_double")
    E = spectra_of(a["e0"])
    fig, axs = grid6(height=4.2, sharey=True)
    for i, e in enumerate(E):
        ax = axs.flat[i]
        m = np.isclose(a["e0"], e)
        ax.axhline(0, color=INK2, lw=0.6)
        ax.plot(a["nu"][m], pct(a["xsf"][m] / b["xsf"][m] - 1), color=C[i], lw=0.9)
        ax.set_title(label(e), loc="left")
    finish6(fig, axs, r"float/double $-1$ [%]")
    save(fig, "precision")
    NUMS["precmax"] = f"{pct(abs(a['xsf'] / b['xsf'] - 1).max()):.2f}"



def fig_official():
    a, o = ud("legacy_float"), dat(OFFICIAL)
    ia, io = match(a, o)
    E = spectra_of(o["e0"])
    fig, axs = grid6(height=4.2, sharey=True)
    for i, e in enumerate(E):
        ax = axs.flat[i]
        m = np.isclose(o["e0"][io], e)
        ax.axhline(0, color=INK2, lw=0.6)
        ax.plot(o["nu"][io][m], pct(a["xsf"][ia][m] / o["xsf"][io][m] - 1), "o", ms=2.0, color=C[i])
        ax.set_title(label(e), loc="left")
    finish6(fig, axs, r"shipped / official $-1$ [%]")
    save(fig, "official")
    r = abs(a["xsf"][ia] / o["xsf"][io] - 1)
    NUMS["offn"] = str(len(ia)); NUMS["offmax"] = f"{pct(r.max()):.1f}"
    NUMS["offfrac"] = f"{100 * np.mean(r < 6e-4):.0f}"


def fig_pairing():
    o = ud("legacy_float")
    d = det("legacy_float")
    m = np.isclose(o["e0"], 862.0) & (o["nu"] < 60)
    md = (d["spec"] == 1) & (d["nu"] < 60)
    fig, axs = plt.subplots(1, 2, figsize=(W1, 2.5))
    ax = axs[0]
    ax.plot(o["nu"][m], o["xsi"][m], "o", ms=2.5, color=INK2, label=r"XSi, plotted at nominal $\nu_0$")
    ax.plot(d["nu"][md], d["xs_in"][md], "o", ms=2.5, color=C[1], label=r"same data at true $\nu=\nu_0-\Delta_S-\Delta_P$")
    ax.plot(o["nu"][m], o["xsf"][m], "-", color=C[0], label=r"XSf (Born, at true $\nu=\nu_0$)")
    ax.set_xlabel(r"$\nu$ [MeV]"); ax.set_ylabel(r"$d^2\sigma/d\Omega dE'$")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    ax.set_title("862 MeV, low-$\\nu$ edge", loc="left")
    ax.legend(fontsize=6.3, loc="lower right")
    ax = axs[1]
    ax.plot(o["nu"][m], o["xsi"][m] / o["xsf"][m], "-", color=INK2, label="XSi/XSf from the output file")
    ax.plot(d["nu"][md], d["RC"][md], "-", color=C[0], label="true RC (details, same kinematics)")
    ax.set_xlabel(r"$\nu$ [MeV]"); ax.set_ylabel(r"$\sigma_{\rm meas}/\sigma_{\rm Born}$")
    ax.set_ylim(0, 1.3)
    ax.legend(fontsize=6.3, loc="lower right")
    fig.tight_layout(w_pad=0.8)
    save(fig, "pairing")
    NUMS["pairfile"] = f"{o['xsf'][m][0] / o['xsi'][m][0]:.1f}"
    NUMS["pairtrue"] = f"{d['RC'][md][0]:.3f}"



def fig_finiteacc():
    o = dat(OFFICIAL)
    E = spectra_of(o["e0"])
    rng = {}
    cells = ["8_SY", "1_AR", "2_JN", "3_AR", "4_2T", "5_JN"]
    for c in cells:
        a = np.loadtxt(os.path.join(D, "u", "input", f"{c}_qfs_finite_acceptance.out"), comments="#", usecols=(0,))
        rng[c] = (a.min(), a.max())
    fig, axs = grid6(height=4.4)
    for i, e in enumerate(E):
        ax = axs.flat[i]
        m = np.isclose(o["e0"], e)
        lo, hi = rng[cells[i]]
        ax.axvspan(lo, hi, color=GRID, alpha=0.6, lw=0)
        ax.axhline(1, color=INK2, lw=0.6)
        ax.plot(o["nu"][m], o["xsfc"][m] / o["xsf"][m], color=C[i], lw=1.0)
        ax.set_title(f"{label(e)}  ({cells[i]})", loc="left")
        if i == 5: ax.set_yscale("log")
    axs.flat[5].text(0.5, 0.9, "log scale", transform=axs.flat[5].transAxes, ha="center", fontsize=7, color=INK2)
    finish6(fig, axs, "XSfc / XSf", suptitle="grey band: $\\nu$ range covered by the acceptance table (official 2004 file)")
    save(fig, "finiteacc")
    m = np.isclose(o["e0"], E[5])
    lo, hi = rng["5_JN"]
    NUMS["accmax"] = f"{(o['xsfc'][m] / o['xsf'][m]).max():.1f}"
    NUMS["acclo"] = f"{lo:.0f}"; NUMS["acchi"] = f"{hi:.0f}"
    with open(os.path.join(FIG, "acc_table.tex"), "w") as f:
        for i, c in enumerate(cells):
            mm = np.isclose(o["e0"], E[i])
            f.write(f"\\texttt{{{c.replace('_', chr(92) + '_')}}} & {E[i]:.1f} & {rng[c][0]:.0f}--{rng[c][1]:.0f} & "
                    f"{o['nu'][mm].min():.1f}--{o['nu'][mm].max():.1f} \\\\\n")



def fig_closure():
    a, r, u, L = det("clean_nocl"), det("closure_rad"), det("closure_unf"), det("radlegacy")
    fig, axs = grid6(height=4.2)
    for s in range(1, 7):
        ax = axs.flat[s - 1]
        m = a["spec"] == s
        ax.axhline(0, color=INK2, lw=0.6)
        ax.plot(a["nu"][m], pct(u["xs_born"][m] / a["xs_born"][m] - 1), color=C[s - 1], lw=1.0)
        ax.set_title(label(a["E0"][m][0]), loc="left")
    finish6(fig, axs, r"unfold(radiate($\sigma_{\rm B}$))/$\sigma_{\rm B}-1$ [%]")
    save(fig, "closure")
    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    m = a["spec"] == 6
    ax.axhline(0, color=INK2, lw=0.6)
    ax.plot(a["nu"][m], pct(L["rad_model"][m] / r["rad_model"][m] - 1), color=C[5])
    ax.set_xlabel(r"$\nu$ [MeV]"); ax.set_ylabel(r"$\sigma_{\rm rad}$ legacy / clean $-1$ [%]")
    ax.set_title("5058 MeV", loc="left")
    save(fig, "radbug")
    rr = abs(u["xs_born"] / a["xs_born"] - 1)
    NUMS["closmed"] = f"{pct(np.median(rr)):.4f}"; NUMS["closmax"] = f"{pct(rr.max()):.4f}"
    NUMS["bfourmax"] = f"{pct(abs(L['rad_model'][m] / r['rad_model'][m] - 1).max()):.1f}"



def fig_pol():
    d = det("pol", os.path.join(D, "p", "output"))
    fig, axs = plt.subplots(2, 4, figsize=(W1, 4.4), sharey="row")
    for row, (conf, nm) in enumerate(((1, r"$\Delta\sigma_\parallel$"), (2, r"$\Delta\sigma_\perp$"))):
        for col, s in enumerate((1, 4, 7, 8)):
            ax = axs[row, col]
            m = (d["spec"] == s) & (d["conf"] == conf)
            ax.axhline(0, color=INK2, lw=0.6)
            if s < 8:
                ax.plot(d["nu"][m], d["xs_in"][m], color=INK2, lw=1.0, ls="--", label="input")
                ax.plot(d["nu"][m], d["xs_born"][m], color=C[col], lw=1.3, label="unfolded")
                what = "MAID"
            else:
                ax.plot(d["nu"][m], d["xs_in"][m], "o", ms=3.5, mfc="white", color=INK2, label="input")
                ax.plot(d["nu"][m], d["xs_born"][m], "o", ms=3, color=C[3], label="unfolded")
                what = "data"
            ax.set_title(f"{nm}, {what} {d['E0'][m][0]:.0f} MeV", loc="left", fontsize=8)
            ax.tick_params(labelsize=7)
            ax.locator_params(axis="x", nbins=4)
            if row == 1: ax.set_xlabel(r"$\nu$ [MeV]")
        axs[row, 0].set_ylabel(r"$\Delta\sigma$ [input units]")
    axs[0, 0].legend(fontsize=6.5, loc="lower right")
    axs[0, 3].legend(fontsize=6.5, loc="upper right")
    fig.tight_layout(h_pad=0.8, w_pad=0.4)
    save(fig, "pol")


def fig_kernel():
    """Shape of the FES kernel pieces and of phi(v) for orientation (analytic, no run needed)."""
    alpha, me = 1 / 137.036, 0.511
    q2 = np.logspace(4, 7, 200)  # MeV^2
    b = 4 / 3
    tr = (alpha / np.pi) * (np.log(q2 / me ** 2) - 1) / b
    fig, axs = plt.subplots(1, 2, figsize=(W1, 2.3))
    ax = axs[0]
    ax.plot(q2 / 1e6, tr, color=C[0])
    ax.set_xscale("log"); ax.set_xlabel(r"$Q^2$ [GeV$^2$]"); ax.set_ylabel(r"$t_r$ [r.l.]")
    ax.set_title(r"equivalent radiator $t_r=\frac{\alpha}{\pi b}[\ln(Q^2/m^2)-1]$", loc="left")
    ax = axs[1]
    v = np.linspace(0, 1, 100)
    ax.plot(v, 1 - v + 0.75 * v ** 2, color=C[1], label=r"$\phi(v)=1-v+\frac{3}{4} v^2$")
    ax.set_xlabel(r"$v=k/E$ (fractional photon energy)"); ax.set_ylabel(r"$\phi(v)$")
    ax.set_title("bremsstrahlung spectrum shape", loc="left"); ax.legend()
    fig.tight_layout(w_pad=0.8)
    save(fig, "kernel")
    for e, ep in ((862.0, 500.0), (3381.8, 2381.8)):
        q = 4 * e * ep * np.sin(np.radians(15.5) / 2) ** 2
        NUMS[f"tr{int(e)}"] = f"{(alpha / np.pi) * (np.log(q / me ** 2) - 1) / b:.4f}"
        NUMS[f"qq{int(e)}"] = f"{q / 1e6:.3f}"


def fig_concept():
    """What radiation does to a spectrum: Born vs radiated, two energies."""
    d = det("clean_cute10")
    fig, axs = plt.subplots(1, 2, figsize=(W1, 2.6))
    for ax, s in zip(axs, (1, 4)):
        m = d["spec"] == s
        nu, born, meas = d["nu"][m], d["xs_born"][m], d["xs_in"][m]
        ax.fill_between(nu, meas, born, where=meas > born, color=C[1], alpha=0.25, lw=0, label="radiation adds (tails)")
        ax.fill_between(nu, meas, born, where=meas < born, color=C[0], alpha=0.25, lw=0, label="radiation removes")
        ax.plot(nu, born, color=C[0], lw=1.5, label=r"Born $\sigma_{\rm B}$ (no radiation)")
        ax.plot(nu, meas, color=C[1], lw=1.5, label=r"radiated = measured $\sigma_{\rm rad}$")
        ax.set_title(label(d["E0"][m][0]) + r", $\theta=15.5^\circ$", loc="left")
        ax.set_xlabel(r"$\nu = E - E'$ [MeV]")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axs[0].set_ylabel(r"$d^2\sigma/d\Omega\,dE'$")
    axs[1].legend(loc="upper right", fontsize=6.5)
    fig.tight_layout(w_pad=0.8)
    save(fig, "concept")


def fig_mini():
    """Sparse 11-point example vs full-resolution input, same settings (run_mini.sh)."""
    mini = det_path(os.path.join(TOP, "examples", "mini", "output", "mini_details.txt"))
    full = dat(os.path.join(D, "u", "output", "full_like_mini", "output", "b.dat"))
    fig, axs = plt.subplots(1, 2, figsize=(W1, 2.9))
    for k, (ax, e) in enumerate(zip(axs, (862.0, 1716.9))):
        mf = np.isclose(full["e0"], e)
        mm = np.isclose(mini["E0"], e)
        ax.plot(full["nu"][mf], full["xsi"][mf], color=INK2, lw=1.0, label="measured, full input")
        ax.plot(full["nu"][mf], full["xsf"][mf], color=C[k], lw=1.3, label="Born from full input")
        ax.plot(mini["nu"][mm], mini["xs_in"][mm], "o", ms=5, mfc="white", color=INK2, label="measured, mini input")
        ax.plot(mini["nu"][mm], mini["xs_born"][mm], "D", ms=4.5, color=INK, label="Born from mini input")
        ax.set_title(label(e), loc="left"); ax.set_xlabel(r"$\nu$ [MeV]")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axs[0].set_ylabel(r"$d^2\sigma/d\Omega\,dE'$ [input units]")
    axs[1].legend(fontsize=7, loc="upper right")
    fig.tight_layout(w_pad=0.8)
    save(fig, "mini")
    j = np.where(np.isclose(mini["E0"], 1716.9) & np.isclose(mini["nu"], 230.0))[0][0]
    jf = np.where(np.isclose(full["e0"], 1716.9) & np.isclose(full["nu"], 230.0))[0][0]
    NUMS["minibad"] = f"{mini['xs_born'][j]:.0f}"; NUMS["minifull"] = f"{full['xsf'][jf]:.0f}"
    NUMS["miniratio"] = f"{full['xsf'][jf] / mini['xs_born'][j]:.1f}"


def det_path(path):
    d, n = os.path.split(path)
    names, rows = None, []
    for line in open(path):
        if line.startswith("#spec"):
            names = line[1:].split()
        elif line.strip() and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return {nm: a[:, k] for k, nm in enumerate(names)}


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for f in (fig_spectra, fig_kinematics, fig_born_rc, fig_decomp, fig_cute, fig_numerics, fig_switches,
              fig_precision, fig_official, fig_pairing, fig_finiteacc, fig_closure, fig_pol, fig_kernel, fig_concept, fig_mini,
              esinterp_numbers):
        f()
    with open(os.path.join(FIG, "numbers.tex"), "w") as fo:
        for k, v in sorted(NUMS.items()):
            fo.write(f"\\newcommand{{\\num{k.replace('1','one').replace('2','two').replace('3','three').replace('4','four').replace('5','five').replace('6','six').replace('7','seven').replace('8','eight').replace('9','nine').replace('0','zero')}}}{{{v}}}\n")
    for k, v in sorted(NUMS.items()):
        print(f"{k:12s} {v}")
