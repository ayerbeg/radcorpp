#!/usr/bin/env python3
"""Build the small, complete example input examples/mini/ele-input from the E94-010 file:
two spectra (862 and 1717 MeV), every 40th / 18th point. For illustrating the file format only:
the points are far too sparse for a physics result."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "data", "u", "ele-input")
DST = os.path.join(HERE, "..", "..", "..", "examples", "mini", "ele-input")
L = open(SRC).read().splitlines()
ne = int(L[1].split()[0])
pos = 4 + ne
spectra = []
for i in range(ne):
    title = L[pos].split()[0]; hdr = L[pos + 1]
    np_ = int(hdr.split("!")[0].replace(",", " ").split()[3])
    pts = L[pos + 2: pos + 2 + np_]
    spectra.append((title, hdr, pts)); pos += 2 + np_
keep = [(0, 40), (1, 18)]
out = ["10                                ! NITT   number of unfolding passes",
       "2                                 ! NE     number of spectra (increasing beam energy)",
       "02 03 15.5                        ! Z  A  THETA[deg]   target 3He, scattering angle",
       "13 27 00.0                        ! ZW AW TTHETA       read but not used",
       "0.0 7.184E-3 4.166E-2 0.05 1.0    ! TX TIW TFW RC_SYS RNORME   spectrum 1 (radiation lengths)",
       "0.0 7.922E-3 7.492E-2 0.05 1.0    ! TX TIW TFW RC_SYS RNORME   spectrum 2"]
for k, step in keep:
    title, hdr, pts = spectra[k]
    sel = pts[::step]
    e0, emx, de, _ = hdr.split("!")[0].replace(",", " ").split()
    out.append(f"{title:34s}! title (only the first 7 characters are read)")
    out.append(f"{e0}, {emx}, {de}, {len(sel):<{30 - len(e0 + emx + de) - 6}d}! ES0 EMX DE NP   (EMX, DE unused)")
    for i, p in enumerate(sel):
        out.append(p + ("   ! nu[MeV]  xs  stat  syst" if i == 0 else ""))
open(DST, "w").write("\n".join(out) + "\n")
print("wrote", DST, "with", [len(spectra[k][2][::s]) for k, s in keep], "points")
