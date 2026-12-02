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
#  The same program then computes the reference velocity of the preconditioning
#  of that state (Update_Derived_Variables, smoothed twice over the face
#  neighbours, which differ for the two members of a group): the members of
#  every group must hold one value (Cut_Group_Ur; without it the members of 37
#  of the 60 groups of B differ). The program runs on one thread: it shows that
#  the members end equal, not that each thread's buffer of the smoothing
#  (Smooth_Ur_Block_Cut) is right. On B and W (the cut parallel to the wall
#  through the first layer) with the wall y = 0 (301), symmetry elsewhere, and
#  Spalart-Allmaras, the same program checks the model's wall distance of every
#  cut cell and group member against the distance from the wall of the point
#  where its state stands (the centroid of the open part, of the group):
#  relative miss at most 1e-12 (4.0e-16 measured; the distance of the whole
#  cell's centre misses by 3.8e-2 on B, 0.67 on W). These two legs require the
#  program's line of that check: without a wall it prints "no wall" and passes.
#  No deck that the set-up accepts makes the order of the tangential arrays
#  matter (a connection on a face that the cut file lists is refused): their
#  count shows that a second fill leaves them alone, not that they are filled
#  after the retired cells; moving that copy before the retired cells leaves
#  this check green on both decks (measured: it turns red only on a periodic
#  box with connections on listed faces, which the set-up refuses).
#  The linear fill of the 105 ghost cells: on A20 at level 1 (Navier-Stokes,
#  Spalart-Allmaras, cut-overlap-fill = linear) the program with the argument
#  linear sets every cell to a field linear in every stored row (the partial
#  density, the velocity, the pressure, rho nu~ as MOSE stores it; the density
#  linear) at the position it stands for and fills once: every ghost cell of
#  both layers of every 105 face holds, over the sum of its donors' weights,
#  the field at its position, per row within 1e-12 of its gradient times 1 m.
#  The blend of the donors: on A20 at level 1 with two species of different
#  molar masses (make_deck.py gas: A of the molar mass of air, B of 44), the
#  argument composition sets a uniform velocity and pressure and a composition
#  curved in space, on which the donors of a ghost cell disagree, and fills
#  once: every ghost cell of both layers of every 105 face holds, over the sum
#  of its donors' weights, that velocity and pressure within 1e-12 (a blend of
#  the donors' conserved variables puts the pressure off by the spread of their
#  internal energies). Again with the convex fill (cut-overlap-fill = convex:
#  the mean of the donors' values), which holds them too. Euler: no transport
#  table (the one of the viscous cases names air only).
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
for c in B B-per B-wall W-wall; do
  d=OUTPUT/$c
  set=(extrapolation uniform "Y:equations = navier-stokes")
  [[ $c == *-wall ]] && set=(symmetry uniform+nut "Y:equations = navier-stokes;Y:turbulence = SA")
  mkcase $d ${c%%-*} 1 "${set[@]:0:2}" res "${set[2]}" || { status=1; continue; }
  if [[ $c == B-per ]]; then
    python3 -B "$DECKS/make_deck.py" periodic-k $d || { status=1; continue; }
  fi
  if [[ $c == *-wall ]]; then
    python3 -B "$DECKS/make_deck.py" walls $d 301 y0 > /dev/null || { status=1; continue; }
  fi
  ( cd $d && OMP_NUM_THREADS=1 "$BIN" > fill.log 2>&1 ) || status=1
  grep -a -E '^ (records filled|first fill|second fill|reference velocity|wall distance)' $d/fill.log | sed "s/^/  $c:/"
  measured=true
  [[ $c == *-wall ]] && ! grep -a -q '^ wall distance: cut cells and group members [1-9]' $d/fill.log && measured=false
  if grep -a -q '^CutFill: all checks passed' $d/fill.log && $measured; then
    echo "  [ok  ] $c: a second fill changes nothing; the members of every group one reference velocity; the wall" \
      "distance at the point where the state stands"
  else
    echo "  [FAIL] $c: see $d/fill.log"
    grep -a -m3 -E 'ERROR|STOP|forrtl' $d/fill.log | sed 's/^ */        /'
    status=1
  fi
done

d=OUTPUT/A20-linear
if mkcase $d A20 1 extrapolation linnut res "Y:equations = navier-stokes;Y:turbulence = SA"; then
  ( cd $d && OMP_NUM_THREADS=1 "$BIN" linear > fill.log 2>&1 ) || status=1
  grep -a -E '^ +(linear field|row)' $d/fill.log | sed "s/^/  A20-linear:/"
  if grep -a -q '^CutFill: all checks passed' $d/fill.log; then
    echo "  [ok  ] A20-linear: the 105 ghost cells hold the linear field"
  else
    echo "  [FAIL] A20-linear: see $d/fill.log"
    grep -a -m3 -E 'ERROR|STOP|forrtl' $d/fill.log | sed 's/^ */        /'
    status=1
  fi
else
  status=1
fi

for fill in linear convex; do
  t=A20-composition
  [[ $fill == convex ]] && t=$t-convex
  d=OUTPUT/$t
  if ( unset TRANSPORT; mkcase $d A20 1 extrapolation contact2 res "cut-overlap-fill = $fill" ) && \
    python3 -B "$DECKS/make_deck.py" gas $d A:28.970418 B:44.0; then
    ( cd $d && OMP_NUM_THREADS=1 "$BIN" composition > fill.log 2>&1 ) || status=1
    grep -a -E '^ +(uniform velocity|largest)' $d/fill.log | sed "s/^/  $t:/"
    if grep -a -q '^CutFill: all checks passed' $d/fill.log; then
      echo "  [ok  ] $t: the 105 ghost cells hold the velocity and the pressure"
    else
      echo "  [FAIL] $t: see $d/fill.log"
      grep -a -m3 -E 'ERROR|STOP|forrtl' $d/fill.log | sed 's/^ */        /'
      status=1
    fi
  else
    status=1
  fi
done
exit $status
