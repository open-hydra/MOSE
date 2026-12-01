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
#  The viscous closure: on A20, Aeq0 and A0e1e-6 at level 1, one residual of a
#  linear velocity at uniform density and pressure (a uniform viscous stress
#  tau, viscosity 10 Pa s: the table of test/2D/viscous/mms) with Navier-Stokes
#  and with the Euler equations; their difference, the viscous part of each
#  cell's momentum residual, is tau . (the sum of its area vectors), zero:
#  max |R_v| V / (|tau| h^2) per region, cells two or more from the outer faces,
#  at most 5e-11 (the cut cells and groups, their pieces, the cells of H next to
#  them), 0.25 in the first layer of H (its faces between two of its cells take
#  a tangential gradient from the ghost cells of the 105 faces, convex blends).
#  The turbulence closure: on A20, Aeq0 and A0e1e-6 at level 1 and on the one
#  block G1 (periodic), one residual of Spalart-Allmaras at rest, uniform
#  density and pressure, nu~ linear (make_deck.py's state linnut), no wall
#  (the wall distance 1e8): the rate of rho nu~ against the closed form of the
#  model's diffusion as MOSE codes it, (1 + cb2) / sigma rho |grad nu~|^2 plus
#  the production and destruction at that distance (round-off); per region,
#  cells two or more from the outer faces, in units of the flux through a face
#  of area h^2 (check_cut.py turbulence): at most 5e-11, 0.25 in the first
#  layer of H.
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

# the viscous closure
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
pairs=()
for deck in A20 Aeq0 A0e1e-6; do
  ns=OUTPUT/$deck-r1-linvel-ns
  eu=OUTPUT/$deck-r1-linvel-euler
  mkcase $ns $deck 1 extrapolation linvel res "Y:equations = navier-stokes" && runcase $ns 1 && \
    mkcase $eu $deck 1 extrapolation linvel res && runcase $eu 1 && pairs+=($ns $eu) || fail=1
done
python3 -B "$DECKS/check_cut.py" viscous 5e-11 0.25 "${pairs[@]}" || fail=1

# the turbulence closure
sa=()
for c in A20:extrapolation Aeq0:extrapolation A0e1e-6:extrapolation G1:periodic; do
  deck=${c%%:*}
  d=OUTPUT/$deck-r1-linnut
  mkcase $d $deck 1 ${c#*:} linnut res "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && sa+=($d) || \
    fail=1
done
python3 -B "$DECKS/check_cut.py" turbulence 5e-11 0.25 "${sa[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutFreeStream: all checks passed"
else
  echo "CutFreeStream: FAILED"
fi
exit $fail
