#!/usr/bin/env bash
#===============================================================================
#  The ghost fill of a cut-overlap mesh: each fill takes the current state of
#  its donors only
#
#  Within one fill of a stage the retired cells are filled from the owner
#  after the local records, and a record whose fill reads a retired cell (the
#  second cell of a wall or of an extrapolated face, the source one layer
#  deep of a connection) or lies on one is filled after them, as are the
#  tangential arrays of the connections. A record filled before a cell its
#  fill reads takes that cell's previous state: the ghost cells then lag one
#  fill behind, which no restart leg can see (a run in one go and a restarted
#  one lag alike). The measure is idempotence: after a stage's fill, a second
#  fill at once must change nothing.
#  On B at level 1 (the box with walls, faces extrapolated, Navier-Stokes: 400
#  faces of cut cells whose second cell is retired) and on its periodic
#  variant (make_deck.py periodic-k: the k faces of the cut block joined by
#  201 where neither end is retired and neither face is listed), the program
#  test/unit/cut_fill_check.f90 (MOSE_CUT_FILL_BIN, set by ctest; by hand:
#  build/test/cut_fill_check) sets the case up as MOSE does, moves the state
#  of every cell the scheme advances, fills once and at once again: the second
#  fill must change no ghost cell, no retired cell and no tangential array of
#  a connection (counts 0); the first must change ghost and retired cells.
#  The same program then computes the reference velocity of the
#  preconditioning of that state (Update_Derived_Variables, smoothed twice over
#  the face neighbours, which differ for the two members of a group): the
#  members of every group must hold one value (Cut_Group_Ur; without it the
#  members of 37 of the 60 groups of B differ).
#  No deck that the set-up accepts makes the order of the tangential arrays
#  matter (a connection on a face that the cut file lists is refused): their
#  count shows that a second fill leaves them alone, not that they are filled
#  after the retired cells; moving that copy before the retired cells leaves
#  this check green on both decks (measured: it turns red only on a periodic
#  box with connections on listed faces, which the set-up refuses).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

BIN=${MOSE_CUT_FILL_BIN:-../../../../build/test/cut_fill_check}
DECKS=$HERE/../decks
COMMON=$HERE/../../../common/Air
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
source "$DECKS/cases.sh"

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
rm -rf OUTPUT
mkdir OUTPUT

status=0
for c in B B-per; do
  d=OUTPUT/$c
  mkcase $d B 1 extrapolation uniform res "Y:equations = navier-stokes" || { status=1; continue; }
  if [[ $c == B-per ]]; then
    python3 -B "$DECKS/make_deck.py" periodic-k $d || { status=1; continue; }
  fi
  ( cd $d && OMP_NUM_THREADS=1 "$BIN" > fill.log 2>&1 ) || status=1
  grep -a -E '^ (records filled|first fill|second fill|reference velocity)' $d/fill.log | sed "s/^/  $c:/"
  if grep -a -q '^CutFill: all checks passed' $d/fill.log; then
    echo "  [ok  ] $c: a second fill changes nothing; the members of every group one reference velocity"
  else
    echo "  [FAIL] $c: see $d/fill.log"
    grep -a -m3 -E 'ERROR|STOP|forrtl' $d/fill.log | sed 's/^ */        /'
    status=1
  fi
done
exit $status
