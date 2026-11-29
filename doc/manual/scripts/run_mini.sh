#!/usr/bin/env bash
# Builds and runs the small complete example of Chapter "Input and output files" (examples/mini).
#   1. Fortran on the mini input (fortran/unpolarized/nradcor, or $FORTRAN_NRADCOR)
#      (it needs input/*_qfs_finite_acceptance.out, always read)
#   2. radcor --fortran (must be byte-identical to 1)
#   3. radcor++ default settings on the same input as CSV, with --details and --root
#   4. the same settings on the full-resolution E94-010 input, for the sampling comparison
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"; top="$(cd "$here/../.." && pwd)"   # suite root
R="$top/build/radcor"; FORT="${FORTRAN_NRADCOR:-$top/fortran/unpolarized/nradcor}"
M="$top/examples/mini"
python3 "$here/scripts/make_mini.py"
mkdir -p "$M/input" "$M/output"
cp "$here/data/u/input/"*_qfs_finite_acceptance.out "$M/input/"
"$R" unpol --fortran --dir "$M" --out output/cpp_float.dat -q > /dev/null
if [ -x "$FORT" ]; then
  ( cd "$M" && "$FORT" > output/fortran.log && mv output/E94010_xs_unfolded.dat output/fortran.dat )
  cmp "$M/output/fortran.dat" "$M/output/cpp_float.dat" && echo "mini: C++ float == Fortran"
else echo "mini: Fortran executable not found, Fortran comparison skipped"; fi
"$R" convert unpol --dir "$M" --input ele-input --to mini_full.csv -q
# keep only the columns a user writes (the others have defaults)
python3 - "$M/mini_full.csv" "$M/mini.csv" <<'PY'
import csv, sys
rows = list(csv.DictReader(l for l in open(sys.argv[1]) if not l.startswith("#")))
keep = ["E0", "nu", "xs", "stat", "syst", "t_before", "t_after", "rc_sys"]
with open(sys.argv[2], "w") as f:
    f.write("# Two spectra cut from the E94-010 input (every 40th / 18th point). Energies MeV, thicknesses r.l.\n")
    f.write("#! Z=2 A=3 theta=15.5\n" + ",".join(keep) + "\n")
    for r in rows:
        f.write(",".join(r[k] for k in keep) + "\n")
PY
rm -f "$M/mini_full.csv"
( cd "$M" && "$R" unpol --input mini.csv \
      --out output/mini_born.dat --details output/mini_details.txt --root output/mini_details.root > output/cpp.log )
F="$here/data/u/output/full_like_mini"; mkdir -p "$F/output"; cp "$here/data/u/ele-input" "$F/"
"$R" unpol --dir "$F" --precision double --set legacy=0 --set collisional_loss=0 --set finite_acc=0 \
     --out output/b.dat -q > /dev/null
echo "done: $M/output"
# two narrower views of the details file for the manual (kinematics | terms)
D="$M/output/mini_details.txt"
awk '/^#spec/{h=1} !/^#/||h{ if(/^#spec/){printf "#spec  pt       E0        Es        Ep        nu        xs_in\n"} else printf "%5s %4s %8s %9s %9s %9s %12s\n",$1,$3,$4,$5,$6,$7,$8 }' "$D" > "$M/output/details_kin.txt"
awk '/^#spec/{printf "#spec  pt      tail_Es      tail_Ep      soft    rad_model      xs_born         prev        RC\n"} !/^#/{printf "%5s %4s %12s %12s %9.6f %12s %12s %12s %9.4f\n",$1,$3,$9,$10,$11,$12,$13,$14,$15}' "$D" > "$M/output/details_terms.txt"
awk '/^#spec/{printf "#spec  pt        RC         stat         syst       acc\n"} !/^#/{printf "%5s %4s %9.4f %12s %12s %9.6f\n",$1,$3,$15,$16,$17,$18}' "$D" > "$M/output/details_err.txt"
grep '^#' "$D" > "$M/output/details_head.txt"
