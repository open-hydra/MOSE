#!/usr/bin/env bash
#===============================================================================
#  Viscous manufactured solution: three cut-overlap pairs against the one block
#
#  The driver MOSE_mms (test/unit/mms.f90) holds the field periodic3d (rho, u,
#  v, w, p smooth and periodic on the unit cube, M about 0.47, viscosity 10 Pa s:
#  the table of test/2D/viscous/mms) as the steady solution of the
#  Navier-Stokes equations; on a cut-overlap mesh it takes the source of each
#  cell of the cut file at its position there times its open volume. The decks
#  A20 (the owner rotated), Aeq0 (equal grids, ties) and A0e1e-6 (a layer of
#  cut cells open by 1e-6) of test/checks/cut-overlap/decks and the one block
#  G1 (the cut block alone) in the periodic cube at levels 1, 2 and 3, started
#  from the field, marched with local steps (RK3, cfl 0.2, vnn 0.1) until the
#  residual has fallen by 5e-4. Over the cut layer of G (G band, G cut and
#  G grouped as one set: the one block's cells are the same) the pair's L1
#  error of u, v and w over the one block's in the same cells: at most 2.0 at
#  level 3, and the order of that ratio between levels 2 and 3 at least -0.3
#  (check_cut.py mms-ratio). Region by region the ratio's order is no
#  measure: on Aeq0 and A0e1e-6 the cells of G band, G cut and G grouped
#  change with the level, and over them the one block's own error falls at
#  orders from 0.49 to 3.46. The pair's own orders are printed per region;
#  the orders of A20 per region are Cut.MMSViscous's. Measured with the
#  quadratic fits: the ratio at level 3 at most 1.59 (Aeq0 u: the bound
#  1.26 times it), its order at least -0.21 (A0e1e-6 w); with linear
#  gradients A20 v 2.04, the orders Aeq0 u -0.74, A0e1e-6 u -0.62 and
#  w -0.35. On A0e1e-6 with the residual down by 5e-6 instead the ratios
#  move in their fourth digit and their orders by less than 0.005; repeated
#  runs (one thread) are bit-identical. MMS_DECKS and MMS_LEVELS select the
#  decks and levels of a run by hand.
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
ran=()   # "<deck> <case folder>" of every case that ran (bash 3.2, macOS: no associative arrays)
# cases_of <deck>: the folders of the deck's cases that ran, comma-separated
cases_of() {
  local e s=
  for e in ${ran[@]+"${ran[@]}"}; do [[ ${e%% *} == "$1" ]] && s+="${e#* },"; done
  printf '%s' "${s%,}"
}
keys="P:res-threshold = 5.0e-4;cfl = 0.2;vnn = 0.1;Y:equations = navier-stokes;Y:prandtl = 0.72;Y:schmidt = 1.0"
decks="${MMS_DECKS:-A20 Aeq0 A0e1e-6 G1}"
for deck in $decks; do
  for r in ${MMS_LEVELS:-1 2 3}; do
    c=OUTPUT/$deck-r$r
    mkcase $c $deck $r periodic mms loc:400000 "$keys" \
      && runcase $c ${OMP_NUM_THREADS:-1} && ran+=("$deck $c") || fail=1
  done
done
if [[ -n "$(cases_of G1)" ]]; then
  pairs=()
  for deck in A20 Aeq0 A0e1e-6; do
    [[ -n "$(cases_of $deck)" ]] && pairs+=("$(cases_of $deck)")
  done
  python3 -B "$DECKS/check_cut.py" mms-ratio 2.0 -0.3 "$(cases_of G1)" ${pairs[@]+"${pairs[@]}"} || fail=1
else
  echo "  [FAIL] no run of the one block G1"
  fail=1
fi
if [[ $fail -eq 0 ]]; then
  echo "CutMMSViscousPair: all checks passed"
else
  echo "CutMMSViscousPair: FAILED"
fi
exit $fail
