#!/usr/bin/env bash
#===============================================================================
#  Subsonic inlets with the flow direction normal, on faces without an x
#  component of the normal
#
#  The inlets 401, 403, 404, 407 and 408 with alpha and beta both normal, on
#  the faces 1 and 2 of a 1-D tube along x, along (1, 1, 1)/sqrt(3) and along
#  (0, cos 30, sin 30), the gas of the tube moving in at 0.1 a along the normal
#  (inlet_normal.py). One forward Euler step with first-order reconstruction
#  and HLLC: the velocity of the inlet cell keeps no component across the
#  normal, below 1e-9 of a. The direction normal went through the angles
#  atan(n_y/n_x) and atan(n_z/n_x): with n_x = 0 both were 90 degrees, the
#  ratio of n_y to n_z was lost, and the gas entered the tube along
#  (0, 1, 1)/sqrt(2), 15 degrees off its normal.
#  Gas: test/common/Air.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=./bin/MOSE
COMMON=../../../common/Air

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

mkdir -p bin OUTPUT INPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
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
for name in $(python3 -B inlet_normal.py list); do
  python3 -B inlet_normal.py case "$name" || exit 1
  rm -f OUTPUT/field.tec "OUTPUT/$name.tec"
  timeout 60 "$LOCAL" > "OUTPUT/$name.log" 2>&1
  if [[ $? -ne 0 || ! -f OUTPUT/field.tec ]]; then
    echo "  [FAIL] $name: the run did not complete (see OUTPUT/$name.log)"
    fail=1
    continue
  fi
  cp OUTPUT/field.tec "OUTPUT/$name.tec"
done

python3 -B inlet_normal.py check || fail=1

if [[ $fail -ne 0 ]]; then
  echo "InletNormal: FAILED"
  exit 1
fi
echo "InletNormal: all checks passed"
exit 0
