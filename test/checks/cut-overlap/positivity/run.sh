#!/usr/bin/env bash
#===============================================================================
#  Positivity of the states across the cut of a cut-overlap pair
#
#  The deck A20 of test/checks/cut-overlap/decks (README.md there), the outer
#  faces of G extrapolated, with both fills of the 105 ghosts (cut-overlap-fill
#  = linear, the default, and convex), RK3 at cfl 0.4.
#  Positivity: a Riemann problem at rest of pressure ratio 100 (make_deck.py's
#  state rp: rho 12 | 1.2, p 1e6 | 1e4) across the plane normal to x one h_G
#  before the centre of H's lower x face, oblique to every face of H, at levels
#  1 and 2, to t = 3 h_G / (800 m/s): the shock (448 m/s) has crossed that face.
#  The run ends at its time, finite, rho and p positive in every cell
#  (check_cut.py positive). The owner's states at its pieces keep rho_s and p
#  at least half the cell's value (Cut_Owner_Gradient: each by a factor of its
#  own on its limited slope, the velocity untouched); the limited slopes alone
#  reconstruct a negative pressure at the pieces of that face at the first
#  stage, and the run stops.
#  The owner's states at its pieces with a turbulence model: A20 at level 1,
#  Navier-Stokes and Spalart-Allmaras, both fills, at rest, nu~ 1e-3 m2/s
#  behind the same plane and 1e-3 exp(-s / (0.3 h_G)) beyond it (make_deck.py's
#  state tc). The program test/unit/cut_owner_check.f90 (MOSE_CUT_OWNER_BIN, set
#  by ctest; by hand: build/test/cut_owner_check) sets the case up as MOSE does
#  and reconstructs the owner's state at every piece as its flux takes it:
#  finite, rho, p and nu~ at least half the cell's value (less 1e-12 of it).
#  The limited slopes alone go below zero
#  there: at a piece the three directions add up, each slope reaching up to
#  q - q_d at the face (q the cell's value, q_d its neighbour's), so the state
#  can reach 3 q_d - 2 q < 0 where the foot falls by more than a third a cell.
#  A run cannot see it (measured 2026-12-02): a front of nu~ 1e-3 | 0 carried
#  at 200 m/s along x through H (air viscosity) leaves 32 stage updates below
#  zero with the states at the pieces bounded (by their neighbours' values, the
#  bound measured then; at most 8.3e-12 of rho nu~: the viscous terms in cells
#  of exactly 0 next to the front, not the pieces) against 3273 unbounded; with
#  1e-6 on the low side, none either way. So the program reads the pieces.
#  A trace species: A20 at level 1, Euler, both fills, the nine species of
#  test/common/CHO-N2-viscous, H2 of mass fraction 1e-4 behind the same plane
#  and 1e-4 exp(-s / (0.3 h_G)) beyond it, in a linear velocity and pressure
#  (make_deck.py's state trace): the program, as above, and with
#  CUT_OWNER_TRACE = 4 (H2) the owner's cells where H2 is at most half the
#  cell's value at a piece, where its factor acts (at least one, with a
#  velocity or pressure gradient) and the velocity and
#  pressure gradients of every owner's cell the same, bit for bit, with H2
#  made uniform: the factor of a species scales its own slope only.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
DECKS=$HERE/../decks
COMMON=$HERE/../../../common/Air
source "$DECKS/cases.sh"

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
mkdir -p bin
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -rf OUTPUT
mkdir OUTPUT

fail=0
list=()
for r in 1 2; do
  t=$(python3 -c "print('%.10e' % (3.0 / (12 * $r) / 800.0))")
  for fill in linear convex; do
    c=OUTPUT/rp-r$r-$fill
    mkcase $c A20 $r extrapolation rp rk3s:100000 "P:time-threshold = $t;cut-overlap-fill = $fill" \
      && runcase $c 1 && list+=($c) || fail=1
  done
done
[[ ${#list[@]} -gt 0 ]] && { python3 -B "$DECKS/check_cut.py" positive "${list[@]}" || fail=1; }
# the owner's states at its pieces, the model on
BIN=${MOSE_CUT_OWNER_BIN:-$HERE/../../../../build/test/cut_owner_check}
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
for fill in linear convex; do
  d=OUTPUT/tc-r1-$fill
  mkcase $d A20 1 extrapolation tc res "Y:equations = navier-stokes;Y:turbulence = SA;cut-overlap-fill = $fill" \
    || { fail=1; continue; }
  ( cd $d && OMP_NUM_THREADS=1 "$BIN" > owner.log 2>&1 )
  grep -a -E '^ (pieces|least)' $d/owner.log | sed "s/^/  tc-r1-$fill:/"
  if grep -a -q '^CutOwner: all checks passed' $d/owner.log; then
    echo "  [ok  ] tc-r1-$fill: the owner's states at its pieces finite, rho, p and nu~ at least half the cell's"
  else
    echo "  [FAIL] tc-r1-$fill: see $d/owner.log"
    grep -a -m3 -E 'ERROR|STOP|forrtl|pieces whose' $d/owner.log | sed 's/^ */        /'
    fail=1
  fi
done
unset TRANSPORT
# a trace species: its own factor only
COMMON=$HERE/../../../common/CHO-N2-viscous
for fill in linear convex; do
  d=OUTPUT/trace-r1-$fill
  mkcase $d A20 1 extrapolation trace res "cut-overlap-fill = $fill" || { fail=1; continue; }
  ( cd $d && OMP_NUM_THREADS=1 CUT_OWNER_TRACE=4 "$BIN" > owner.log 2>&1 )
  grep -a -E "^ (pieces|least|owner's|of them)" $d/owner.log | sed "s/^/  trace-r1-$fill:/"
  if grep -a -q '^CutOwner: all checks passed' $d/owner.log; then
    echo "  [ok  ] trace-r1-$fill: H2's factor acts, the velocity and pressure gradients untouched by it"
  else
    echo "  [FAIL] trace-r1-$fill: see $d/owner.log"
    grep -a -m3 -E 'ERROR|STOP|forrtl|pieces whose|changes' $d/owner.log | sed 's/^ */        /'
    fail=1
  fi
done
if [[ $fail -eq 0 ]]; then
  echo "CutPositivity: all checks passed"
else
  echo "CutPositivity: FAILED"
fi
exit $fail
