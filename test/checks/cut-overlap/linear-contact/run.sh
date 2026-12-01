#!/usr/bin/env bash
#===============================================================================
#  A linear contact across cut-overlap meshes
#
#  The decks of test/checks/cut-overlap/decks, written by ATLAS (README.md
#  there), the outer faces of G extrapolated: A20, Aeq0, A0e1e-6 at levels 1
#  and 2 with rho = 1.3 + 1.1 x - 0.7 y + 0.5 z carried by u = (60, 30, 15)
#  m/s at p = 1e5 Pa; D (the wedge) at levels 1 and 2 with rho = 0.3 + 1.1 x
#  carried along the axis. HLLC, van Leer, one residual (a steady forward-Euler
#  step): |d rho/dt + u . grad rho| / |u . grad rho| over the cells two or more
#  from the outer faces of G. Two, not three: a cell's residual reads cells at
#  most two away along an index line (the four cells of the stencil of each of
#  its faces; at a band face the neighbour's gradient, whose stencil is one
#  cell wide), so from two on no stencil holds a ghost cell of an outer face (a
#  400 ghost extrapolates T and p linearly: rho = p / (R T) is not linear in
#  rho) and no cell takes an outer face's flux (the cell's own state); a third
#  layer would leave out cells that no part of the boundary reaches.
#  Exact where the stencils hold the cells of one
#  block (G regular, G band, H beyond its second layer): at most 6e-11. Next to
#  the cut (cut cells, groups, H's first two layers): at most 0.25, the
#  ghost cells of the owner's 105 faces being convex blends of the cells of G.
#  B (the box with walls; the cut block's sheared face lies inside the owner:
#  its 106 faces) at level 1, the walls and the faces x = 0, 1 extrapolated
#  (400), rho = 0.3 + 1.1 x along x, over every cell (the band next to the 106
#  face lies on the cut block's outer faces), the regions of the cut only
#  (check_cut.py contact106): G band and H layer 2 at most 6e-11; G cut, G
#  grouped and H layer 1 at most 0.25 with the fills ATLAS writes, and at most
#  6e-11 with fills exact for the field (contact-x-exact: two cells of G per
#  ghost layer, bracketing the ghost along x, linear weights). The same run:
#  the boundary records filled after the retired cells, as MOSE counts them at
#  the end of the run, against the count from the files (check_cut.py late;
#  the walls' second cells, retired beside cut cells, are among them).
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
for deck in A20 Aeq0 A0e1e-6 D; do
  st=contact
  [[ $deck == D ]] && st=contact-x
  for r in 1 2; do
    c=OUTPUT/$deck-r$r-$st
    mkcase $c $deck $r extrapolation $st res && runcase $c 1 && list+=($c) || fail=1
  done
done

python3 -B "$DECKS/check_cut.py" contact "${list[@]}" || fail=1

for st in contact-x contact-x-exact; do
  mkcase OUTPUT/B-r1-$st B 1 extrapolation $st res && runcase OUTPUT/B-r1-$st 1 || fail=1
done
python3 -B "$DECKS/check_cut.py" contact106 0.25 OUTPUT/B-r1-contact-x || fail=1
python3 -B "$DECKS/check_cut.py" contact106 6e-11 OUTPUT/B-r1-contact-x-exact || fail=1
python3 -B "$DECKS/check_cut.py" late OUTPUT/B-r1-contact-x || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutLinearContact: all checks passed"
else
  echo "CutLinearContact: FAILED"
fi
exit $fail
