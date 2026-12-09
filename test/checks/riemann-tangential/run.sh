#!/usr/bin/env bash
#===============================================================================
#  Tangential velocity across the waves of a Riemann problem
#
#  The coarse Sod tube (test/1D/Sod79/INPUT: 100 cells along x, one cell in y
#  and in z, every face 400, its faces made normal to x, y or z to the last
#  bit) up to t = 0.2, once as it is and once with a uniform velocity V = 1
#  along y (0.85 of the speed of sound of its left state), tangential to the
#  faces between its cells. V moves with the gas and
#  changes nothing else (tangential_sod.py): density, u and pressure of the two
#  runs agree within 1e-12 of their largest values, v stays V and w zero within
#  1e-12 V, for the exact Riemann solver and for HLLC (largest difference
#  measured: 1.0e-14). Each face must carry the kinetic energy of V,
#  rho u_n V^2 / 2, in its energy flux: without it density, u and pressure are
#  off by 0.14, 0.97 and 0.20 of their largest values.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../bin/MOSE
LOCAL=./bin/MOSE
SOD=../../1D/Sod79
COMMON=../../common/Air
V=1.0

# --- environment -----------------------------------------------------------
ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

# --- stage inputs (coarse Sod) ---------------------------------------------
mkdir -p bin OUTPUT INPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
ln -sf "../$COMMON/phase.txt"        INPUT/phase.txt
ln -sf "../$COMMON/thermo.dat"       INPUT/thermo.dat
ln -sf "../$SOD/INPUT/bc_x1.txt"     INPUT/bc.txt

# --- the two runs of each solver -------------------------------------------
fail=0
for s in exact HLLC; do
  cat > input.ini <<EOF
[MOSE-Parameters]
time-threshold = 0.2

[MOSE-Physics]
equations = euler

[MOSE-Numerics]
cfl = 0.5
time-accurate = true
time-scheme = RK3
integration-variables = cons
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = $s
EOF
  for run in plain shifted; do
    rm -f OUTPUT/field.tec
    python3 -B tangential_sod.py case "$([[ $run == plain ]] && echo 0.0 || echo "$V")" || { fail=1; continue 2; }
    if ! "$LOCAL" > "OUTPUT/solve_${s}_$run.log" 2>&1 || [[ ! -f OUTPUT/field.tec ]]; then
      echo "  [$s $run] FAIL: solver exited non-zero or wrote no field (OUTPUT/solve_${s}_$run.log)"
      fail=1
      continue 2
    fi
    mv OUTPUT/field.tec "OUTPUT/field-${s}-$run.tec"
  done
  echo "  [$s] the run with v = $V against the run without it"
  python3 -B tangential_sod.py compare "OUTPUT/field-${s}-plain.tec" "OUTPUT/field-${s}-shifted.tec" "$V" || fail=1
done
rm -f INPUT/ic.tec

if [[ $fail -ne 0 ]]; then
  echo "RiemannTangential: FAILED"
  exit 1
fi
echo "RiemannTangential: a tangential velocity across the Sod tube changes nothing else, exact solver and HLLC"
exit 0
