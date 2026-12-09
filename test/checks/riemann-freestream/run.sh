#!/usr/bin/env bash
#===============================================================================
#  Free stream of the Riemann solvers next to extrapolation faces (400)
#
#  A box of 6^3 cubic cells whose outer faces are all 400, a uniform state,
#  one steady forward-Euler step with MUSCL (freestream.py): the 400 face
#  takes the flux of the state of its cell, F(q1), without the Riemann solver,
#  every other face the flux of the solver, so the cells next to the box faces
#  keep the state only if the solver gives F(q) for two equal states. At rest
#  and in the oblique flow (60, 40, 20) m/s (Mach 0.22), which crosses every
#  face; the corner cells add the misses of three directions. Each solver of
#  riemann-solver with riemann-options-Mco = 0.1, but:
#    HLLC-PC  needs integration-variables = prec, steady (Preconditioning);
#    exact    its energy flux takes the total enthalpy of the normal velocity
#             only: 1.6e-3 here in the oblique flow, until that is fixed.
#  Pass: every cell and conserved row within BOUND of the flux through one
#  face (freestream.py check). The low-Mach Roe solver read |u|^2 of its Roe
#  state undefined: the production ifx build (RELEASE, -ffast-math) dropped its
#  energy flux, 0.288 at the corners here; ifx -O1/-O2 gave NaN; a build in
#  which the value is finite passes here, the zero jumps of a uniform state
#  multiplying it (ifx -O0, -fp-model=strict): LMRoeFlux, the unit check of
#  that flux, sees it there too.
#  Gas: test/common/Air.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../bin/MOSE
LOCAL=./bin/MOSE
COMMON=../../common/Air
BOUND=1e-13

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

mkdir -p bin OUTPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi

SOLVERS=(HLLC HLLC+Tramel HLLC+Chen HLLE HLLE++ SLAU SLAU2 AUSM+ AUSM+M LLF LMRoe MiczekRoe)

fail=0
for st in rest oblique; do
  echo "-- $st --"
  for s in "${SOLVERS[@]}"; do
    d=OUTPUT/$st-${s//[^A-Za-z0-9]/_}
    rm -rf "$d"
    python3 -B freestream.py case "$d" "$st" "$s" || exit 1
    ln -sf "$HERE/$COMMON/phase.txt"  "$d/INPUT/phase.txt"
    ln -sf "$HERE/$COMMON/thermo.dat" "$d/INPUT/thermo.dat"
    ( cd "$d" && "$HERE/$LOCAL" > run.log 2>&1 )
    rc=$?
    if [[ $rc -ne 0 ]]; then
      echo "  [FAIL] $s: exit status $rc (see $d/run.log)"
      fail=1
      continue
    fi
    python3 -B freestream.py check "$d" "$s" "$BOUND" || fail=1
  done
done

if [[ $fail -ne 0 ]]; then
  echo "RiemannFreeStream: FAILED"
  exit 1
fi
echo "RiemannFreeStream: passed"
