#!/usr/bin/env bash
#===============================================================================
#  The gas velocity of the face state of an inflow record (bc%u_face)
#
#  MOSE keeps, for each inflow record that builds its face from a state of its
#  own (401, 402, 403, 404 and the grain of mode 2 applied as one, 408), the
#  velocity of that face state at every flux evaluation, and 0 while the face is
#  closed (a slip wall): hydra-MI2 hands it to IGLOO as the reference velocity of
#  a 401/411 particle inlet. The driver test/unit/inlet_face_velocity.f90 (built
#  as inlet_face_velocity_check, found through MOSE_FACEVEL_BIN) sets each case
#  up and evaluates the residual once, as hydra-MI2 does before a particle sweep
#  that no gas iteration precedes, and writes bc%u_face; check.py holds it
#  against the face state computed apart (its header lists the cases):
#    404 along the normal on face 1 and on face 2, 404 with angles, 403, 408,
#    a grain 502 of mode 2 whose cell gas moves out (it enters all the same),
#    401 at total conditions, and two closed faces (404 whose cell gas moves
#    out, 401 whose reservoir cannot feed the face): exactly 0.
#  Gas: test/common/Air.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

COMMON=../../../common/Air
EXE=${MOSE_FACEVEL_BIN:-../../../../build/test/inlet_face_velocity_check}
if [[ ! -x "$EXE" ]]; then
  echo "InletFaceVelocity: no driver at $EXE (MOSE_FACEVEL_BIN)"
  exit 1
fi

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=1

mkdir -p OUTPUT INPUT
ln -sf "../$COMMON/phase.txt"  INPUT/phase.txt
ln -sf "../$COMMON/thermo.dat" INPUT/thermo.dat

cat > input.ini <<'INI'
[MOSE-Parameters]
iter-threshold = 1
newrun = true
res-threshold = 1e-300

[MOSE-Physics]
equations = euler

[MOSE-Numerics]
cfl = 0.1
time-accurate = true
time-scheme = euler
integration-variables = cons
space-reconstruction = first-order
riemann-solver = HLLC
INI

fail=0
for name in $(python3 -B check.py names); do
  echo "   $name"
  python3 -B check.py case "$name" || exit 1
  timeout 60 "$EXE" > "OUTPUT/$name.log" 2>&1
  if [[ $? -ne 0 ]]; then
    echo "  [FAIL] $name: the driver did not complete (see OUTPUT/$name.log)"
    fail=1
    continue
  fi
  if python3 -B check.py check "$name" "OUTPUT/$name.log"; then
    echo "  [ok  ] $name: u_face is the velocity of the face state"
  else
    echo "  [FAIL] $name: u_face is not the velocity of the face state"
    fail=1
  fi
done

if [[ $fail -ne 0 ]]; then
  echo "InletFaceVelocity: FAILED"
  exit 1
fi
echo "InletFaceVelocity: all checks passed"
exit 0
