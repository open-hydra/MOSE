#!/usr/bin/env bash
#===============================================================================
#  Free stream on cut-overlap meshes, and the step of the cut
#
#  The decks of test/checks/cut-overlap/decks, written by ATLAS (README.md
#  there): A20 (the owner rotated in the cube), Aeq0 (coincident faces, equal
#  grids), A0e1e-6 (a layer of cut cells open by 1e-6), D (a wedge one cell
#  thick) at levels 1 and 2, the outer faces of G extrapolated; B (common
#  walls, a 106 face) at level 1. One residual (a steady forward-Euler step)
#  of the rest state, and of a uniform flow along (3, 2, 1) on A20, Aeq0 and
#  A0e1e-6 (on D and B a uniform cross flow is not a free stream: the wedge,
#  the walls). Per region, max |R| V / (F h^2) at most 3.7e-12: the closure of
#  every cell and group through its fluxes. At rest, the smallest step of the
#  groups and of the cut cells in no group, each at least 0.25 of the smallest
#  regular step of the block (check_cut.py says why 0.25).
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
  for r in 1 2; do
    states="uniform oblique"
    [[ $deck == D ]] && states=uniform
    for st in $states; do
      c=OUTPUT/$deck-r$r-$st
      mkcase $c $deck $r extrapolation $st res && runcase $c 1 && list+=($c) || fail=1
    done
  done
done
c=OUTPUT/B-r1-uniform
mkcase $c B 1 symmetry uniform res && runcase $c 1 && list+=($c) || fail=1

python3 -B "$DECKS/check_cut.py" freestream "${list[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutFreeStream: all checks passed"
else
  echo "CutFreeStream: FAILED"
fi
exit $fail
