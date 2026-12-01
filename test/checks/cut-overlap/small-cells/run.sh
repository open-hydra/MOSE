#!/usr/bin/env bash
#===============================================================================
#  Small cut cells: a layer open by 1e-6
#
#  The deck A0e1e-6 of test/checks/cut-overlap/decks at level 2 (README.md
#  there): the x-min face of the owner 1e-6 h_G past a node plane of G, a
#  layer of cut cells open by 1e-6, each grouped with its neighbour; a box
#  closed by slip walls. An isentropic vortex tube crosses the layer (RK3,
#  cfl 0.4, to t = 9.4868e-4 s):
#  - with the global step: the solution finite and the relative drift of the
#    total mass and energy at most 100 times the one block's (G alone, the
#    same run);
#  - with each cell's own step, the same number of steps: the solution finite.
#  The step of the groups against the regular one: Cut.FreeStream.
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

T="P:time-threshold = 9.4868329805051377E-04"
fail=0
mkcase OUTPUT/one-block G1 2 symmetry vortex rk3s:5000 "$T" && runcase OUTPUT/one-block 1 || fail=1
mkcase OUTPUT/global A0e1e-6 2 symmetry vortex rk3s:5000 "$T" && runcase OUTPUT/global 1 || fail=1
if [[ $fail -eq 0 ]]; then
  n=$(grep -c 'Iter =' OUTPUT/global/run.log)
  mkcase OUTPUT/local A0e1e-6 2 symmetry vortex loc:$n && runcase OUTPUT/local 1 || fail=1
  python3 -B "$DECKS/check_cut.py" drift-vs 100 OUTPUT/one-block OUTPUT/global || fail=1
  [[ -d OUTPUT/local/OUTPUT ]] && { python3 -B "$DECKS/check_cut.py" finite OUTPUT/local || fail=1; }
fi
if [[ $fail -eq 0 ]]; then
  echo "CutSmallCells: all checks passed"
else
  echo "CutSmallCells: FAILED"
fi
exit $fail
