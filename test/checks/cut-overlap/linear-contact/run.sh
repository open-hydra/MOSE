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
#  from the outer faces of G. Exact where the stencils hold the cells of one
#  block (G regular, G band, H beyond its second layer): at most 6e-11. Next to
#  the cut (cut cells, groups, H's first two layers): at most 0.25, the
#  ghost cells of the owner's 105 faces being convex blends of the cells of G.
#  B (the box with walls; the cut block's sheared face lies inside the owner:
#  its 106 faces) at level 1, the walls and the faces x = 0, 1 extrapolated
#  (400), rho = 0.3 + 1.1 x along x: the boundary records filled after the
#  retired cells, as MOSE counts them at the end of the run, against the count
#  from the files (check_cut.py late; the walls' second cells, retired beside
#  cut cells, are among them).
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

mkcase OUTPUT/B-r1-contact-x B 1 extrapolation contact-x res && runcase OUTPUT/B-r1-contact-x 1 || fail=1
python3 -B "$DECKS/check_cut.py" late OUTPUT/B-r1-contact-x || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutLinearContact: all checks passed"
else
  echo "CutLinearContact: FAILED"
fi
exit $fail
