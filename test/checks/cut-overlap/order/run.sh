#!/usr/bin/env bash
#===============================================================================
#  Accuracy of a cut-overlap mesh against the one block
#
#  The deck A20 of test/checks/cut-overlap/decks (README.md there) at levels 1
#  to 4 (12 to 48 cells of G per unit length), the cube periodic in x, y and z,
#  and G alone on the same grids. An isentropic vortex tube from the centre of
#  the cube (beta 5, radius 0.08, free stream (1, 0.5, 0.25) sqrt(1e5) m/s),
#  RK3 at cfl 0.4, HLLC, to t = 1 / sqrt(1e5) s, with the limiters minmod and
#  van Leer. Error of rho at the position each cell stands for against the
#  exact vortex at the run's final time, L1 over the open volumes, per region:
#  the pair's G regular cells against the one block's same cells; its band, cut
#  and grouped cells and the owner's cells against the one block's cells inside
#  the owner. With minmod at level 4 every ratio at most 1.2; the other levels
#  and van Leer are printed. Each level is printed also against the cell
#  averages of the exact vortex (cell_average.py: over each hexahedron, the
#  open part of each cut cell, each group), beside the point values: the
#  scheme's value is a cell average to second order, and the difference of
#  the two, h^2 / 24 of the Laplacian of rho, is of the size of van Leer's
#  errors at level 4. The verdict stays on the point values.
#  The same vortex at Mach about 1e-2 (make_deck.py's vortexlm: every velocity
#  times 1e-2, the temperature dip times 1e-4), LMRoe in its regime
#  (riemann-options-Mco = 1e-3, below the flow's Mach number) and HLLC, minmod,
#  levels 1 to 3: per region the pair against the one block for rho, the
#  velocity and p (check_cut.py orderlm). LMRoe's velocity ratio of every
#  region at level 3 at most 1.2 (0.79 measured in G regular, 0.24 to 0.41 in
#  the band, the cut and grouped cells and H). HLLC printed: its velocity
#  errors ten times LMRoe's in every region, the cut ones included (the
#  dissipation of its flux scales with the sound speed), its ratios 0.35 to
#  0.86: the cut cells and their pieces add no error of their own with either.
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
for lim in minmod vanleer; do
  for r in 1 2 3 4; do
    for deck in A20 G1; do
      c=OUTPUT/$lim-$deck-r$r
      mkcase $c $deck $r periodic vortexo rk3s:40000 \
        "P:time-threshold = 3.1622776601683795E-03;flux-limiter = $lim" && runcase $c 1 || fail=1
    done
    [[ -f OUTPUT/$lim-A20-r$r/OUTPUT/field.tec && -f OUTPUT/$lim-G1-r$r/OUTPUT/field.tec ]] || continue
    echo "  $lim, level $r:"
    if [[ $lim == minmod && $r == 4 ]]; then
      python3 -B "$DECKS/check_cut.py" order OUTPUT/$lim-A20-r$r OUTPUT/$lim-G1-r$r $r 1.2 || fail=1
    else
      python3 -B "$DECKS/check_cut.py" order OUTPUT/$lim-A20-r$r OUTPUT/$lim-G1-r$r $r
    fi
    python3 -B "$DECKS/cell_average.py" OUTPUT/$lim-A20-r$r OUTPUT/$lim-G1-r$r $r
  done
done
# the vortex at Mach about 1e-2: LMRoe against the one block, HLLC printed
for s in LMRoe HLLC; do
  for r in 1 2 3; do
    for deck in A20 G1; do
      c=OUTPUT/lowmach-$s-$deck-r$r
      mkcase $c $deck $r periodic vortexlm rk3s:40000 \
        "P:time-threshold = 3.1622776601683795E-03;flux-limiter = minmod;riemann-solver = $s;riemann-options-Mco = 1e-3" \
        && runcase $c 1 || fail=1
    done
    [[ -f OUTPUT/lowmach-$s-A20-r$r/OUTPUT/field.tec && -f OUTPUT/lowmach-$s-G1-r$r/OUTPUT/field.tec ]] || continue
    echo "  low Mach, $s, level $r:"
    if [[ $s == LMRoe && $r == 3 ]]; then
      python3 -B "$DECKS/check_cut.py" orderlm OUTPUT/lowmach-$s-A20-r$r OUTPUT/lowmach-$s-G1-r$r $r 1.2 || fail=1
    else
      python3 -B "$DECKS/check_cut.py" orderlm OUTPUT/lowmach-$s-A20-r$r OUTPUT/lowmach-$s-G1-r$r $r
    fi
  done
done
if [[ $fail -eq 0 ]]; then
  echo "CutOrder: all checks passed"
else
  echo "CutOrder: FAILED"
fi
exit $fail
