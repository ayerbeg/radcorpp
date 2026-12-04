#!/usr/bin/env bash
# Regenerates every run used by the figures of the LaTeX manual.
# Usage: scripts/make_runs.sh   (needs build/radcor; inputs from data/e94010)
set -euo pipefail
top=$(cd "$(dirname "$0")/../../.." && pwd)   # suite root
man=$top/doc/manual
rc=$top/build/radcor
D=$man/data
rm -rf "$D/u" "$D/p"; mkdir -p "$D/u/output" "$D/p/output"
cp -r "$top/data/e94010/unpol/ele-input" "$top/data/e94010/unpol/input" "$D/u/"
cp -r "$top/data/e94010/pol/input" "$D/p/"

run() {  # run <name> <precision> [--set k=v ...]: starts from the original Fortran settings (--fortran)
  local name=$1 prec=$2; shift 2
  "$rc" unpol --fortran --dir "$D/u" --out "output/$name.dat" --details "output/$name.det" --precision "$prec" -q "$@"
}
S() { printf -- '--set %s ' "$@"; }

# 1. legacy (= Fortran) in float and double
run legacy_float  float
run legacy_double double
# 2. one legacy issue switched off at a time (double precision)
for kv in spence_legacy=0 del_overwrite=0 spline_bug=0 tbta_lag=0 es_interp=w terp_offset=0 ejsz_cap=1 b=1.357 legacy=0; do
  run "sw_${kv/=/_}" double --set "$kv" --set acc_extrapolate=1
done
# 3. clean configuration (all legacy bugs off) : stability tests
for c in 5 10 15 20; do run "clean_cute$c" double --set legacy=0 --set acc_extrapolate=1 --set delta=$c; done
run clean_num400 double --set legacy=0 --set acc_extrapolate=1 --set simpson_min=400 --set simpson_step=0.25
for n in 1 2 3 4 5 6 8 10 15 20; do run "clean_nitt$n" double --set legacy=0 --set acc_extrapolate=1 --set nitt=$n; done
# 4. closure test, without the E94-010-specific collisional loss and acceptance
run clean_nocl double --set legacy=0 --set collisional_loss=0 --set finite_acc=0
run clean_nocl_nufrac double --set legacy=0 --set collisional_loss=0 --set finite_acc=0 --set es_interp=nufrac   # B-11
python3 "$man/scripts/born_input.py" "$D/u/ele-input" "$D/u/output/clean_nocl.det" "$D/u/ele-born"
"$rc" unpol --dir "$D/u" --input ele-born --out output/closure_rad.dat --details output/closure_rad.det \
  --precision double -q --set legacy=0 --set collisional_loss=0 --set finite_acc=0 --set radiate=1 --set nitt=1 > "$D/u/output/closure_rad.stdout"
python3 "$man/scripts/born_input.py" "$D/u/ele-input" "$D/u/output/closure_rad.det" "$D/u/ele-rad" rad_model
"$rc" unpol --dir "$D/u" --input ele-rad --out output/closure_unf.dat --details output/closure_unf.det \
  --precision double -q --set legacy=0 --set collisional_loss=0 --set finite_acc=0
# 5. B-4: legacy RADIATE (overwrites its own input) vs clean folding, same Born input
"$rc" unpol --dir "$D/u" --input ele-born --out output/radlegacy.dat --details output/radlegacy.det \
  --precision double -q --set legacy=0 --set radiate_overwrite=1 --set collisional_loss=0 --set finite_acc=0 \
  --set radiate=1 --set nitt=1 > /dev/null
# 6. polarized example (legacy, float = Fortran)
"$rc" pol --fortran --dir "$D/p" --details output/pol.det -q
echo "runs done in $D"
# 7. example run with ROOT output (used by examples/plot_rc.C and the details excerpt)
"$rc" unpol --fortran --dir "$D/u" --out output/ex.dat --details output/ex.det --root output/ex.root --precision double -q --set legacy=0 --set acc_extrapolate=1
