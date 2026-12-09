#!/usr/bin/env bash
#===============================================================================
#  Viscous manufactured solution through a cut-overlap pair
#
#  The driver MOSE_mms (test/unit/mms.f90) holds the field periodic3d (rho, u,
#  v, w, p smooth and periodic on the unit cube, M about 0.47, viscosity 10 Pa s:
#  the table of test/2D/viscous/mms) as the steady solution of the
#  Navier-Stokes equations; on a cut-overlap mesh it takes the source of each
#  cell of the cut file at its position there times its open volume. The deck
#  A20 of test/checks/cut-overlap/decks in the periodic cube at levels 1, 2
#  and 3, started from the field, marched with local steps (RK3, cfl 0.2, vnn
#  0.1) until the residual has fallen by 5e-4. Per region of the deck and
#  variable (rho, u, v, w, p) the L1 error at the position of each cell over
#  the variable's amplitude, and the order between levels: at least 1.8 on the
#  two finest levels for every variable in every region (check_cut.py mms).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=${MOSE_MMS_BIN:-../../../../build/test/MOSE_mms}
LOCAL=$HERE/bin/MOSE_mms
DECKS=$HERE/../decks
COMMON=$HERE/../../../common/Air
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
source "$DECKS/cases.sh"

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export MOSE_MMS_FIELD=periodic3d
mkdir -p bin
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -rf OUTPUT
mkdir OUTPUT

fail=0
list=()
keys="P:res-threshold = 5.0e-4;cfl = 0.2;vnn = 0.1;Y:equations = navier-stokes;Y:prandtl = 0.72;Y:schmidt = 1.0"
for r in ${MMS_LEVELS:-1 2 3}; do
  c=OUTPUT/A20-r$r
  mkcase $c A20 $r periodic mms loc:400000 "$keys" \
    && runcase $c ${OMP_NUM_THREADS:-1} && list+=($c) || fail=1
done
python3 -B "$DECKS/check_cut.py" mms 1.8 "${list[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutMMSViscous: all checks passed"
else
  echo "CutMMSViscous: FAILED"
fi
exit $fail
