#!/usr/bin/env bash
#===============================================================================
#  Conservation on cut-overlap meshes
#
#  The decks of test/checks/cut-overlap/decks, written by ATLAS (README.md
#  there), in a box closed by slip walls (the outer faces of G): A20 at levels
#  1 and 2, Aeq0, A0e1e-6, D (the wedge) and B at level 1, a bump of density and
#  pressure at rest (on D about a point of the wedge's mid-plane).
#  - Ten time-accurate RK3 steps with the conservative update: the relative
#    drift of the total mass and energy (each cell's open volume, the retired
#    cells left out) at most 4.5e-14, the solution finite.
#  - One residual (a steady forward-Euler step) of the same state:
#    |sum R V| / sum |R V| of mass and energy at most 2.6e-14 (each flux leaves
#    one cell and enters the other; the walls carry no mass or energy).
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
steps=()
one=()
for c in A20:1:bump A20:2:bump Aeq0:1:bump A0e1e-6:1:bump D:1:bumpw B:1:bump; do
  deck=${c%%:*}; rest=${c#*:}; r=${rest%%:*}; st=${rest#*:}
  d=OUTPUT/$deck-r$r-steps
  mkcase $d $deck $r symmetry $st rk3:10 && runcase $d 1 && steps+=($d) || fail=1
  d=OUTPUT/$deck-r$r-residual
  mkcase $d $deck $r symmetry $st res && runcase $d 1 && one+=($d) || fail=1
done

python3 -B "$DECKS/check_cut.py" drift 4.5e-14 "${steps[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" rsum 2.6e-14 "${one[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutConservation: all checks passed"
else
  echo "CutConservation: FAILED"
fi
exit $fail
