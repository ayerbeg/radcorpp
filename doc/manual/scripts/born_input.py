#!/usr/bin/env python3
"""Write an ele-input identical to <template> but with the cross sections replaced by a
column of a radcor details file (xs_born by default, or rad_model).
usage: born_input.py template details out [xs_born|rad_model]"""
import sys

tmpl, det, out = sys.argv[1:4]
col = sys.argv[4] if len(sys.argv) > 4 else "xs_born"
names = None
vals = {}
for line in open(det):
    if line.startswith("#spec"):
        names = line[1:].split()
        continue
    if line.startswith("#") or not line.strip():
        continue
    f = line.split()
    r = dict(zip(names, f))
    vals[(int(r["spec"]), int(r["pt"]))] = float(r[col])

lines = open(tmpl).read().splitlines()
ne = int(lines[1].split()[0])
o = lines[: 4 + ne]
k = 4 + ne
for i in range(1, ne + 1):
    o.append(lines[k]); k += 1                      # title
    hdr = lines[k]; o.append(hdr); k += 1
    np_ = int(hdr.split("!")[0].replace(",", " ").split()[3])
    for j in range(1, np_ + 1):
        f = lines[k].split(); k += 1
        o.append(f"{f[0]:>8} {vals[(i, j)]:14.6e} {f[2]:>14} {f[3]:>14}")
open(out, "w").write("\n".join(o) + "\n")
