#!/usr/bin/env bash
#===============================================================================
#  Truncation error of the viscous fluxes of the cut
#
#  The field periodic3d of the manufactured-solution driver (make_deck.py's
#  state mms: rho, u, v, w, p smooth and periodic on the unit cube, viscosity
#  10 Pa s and conductivity mu cp / 0.72: the table of test/2D/viscous/mms) on
#  the decks A20 (the owner rotated), Aeq0 (equal grids, ties) and A0e1e-6 (a
#  layer of cut cells open by 1e-6) of test/checks/cut-overlap/decks in the
#  periodic cube at levels 1, 2 and 3: one residual with Navier-Stokes and one
#  with the Euler equations, whose difference is the viscous part (the same
#  state, ghost cells and convective fluxes). Per cell against the divergence
#  of the field's viscous flux at the cell's position, times the cell's volume
#  over h^2: the sum of the errors of its face fluxes per h^2 of face area
#  (check_cut.py mms-truncation). Over the cut layer (G band, G cut, G grouped,
#  H layer 1: the cells whose faces are band faces or pieces) its mean, of the
#  momentum and of the energy, falls at order at least 1.8 between levels 2
#  and 3 on every deck. A flux of first order there leaves the order near 1.
#  The measure bounds the sum of the errors of a cell's face fluxes, not
#  each face's: no face is measured alone. Measured with the quadratic fits
#  (momentum / energy): A20 1.91 / 2.02, Aeq0 1.93 / 1.94, A0e1e-6 1.91 /
#  2.02, the bound 0.94 times the least; with linear gradients 1.23 / 0.99,
#  1.41 / 1.10 and 1.12 / 0.82.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
DECKS=$HERE/../decks
COMMON=$HERE/../../../common/Air
MMS_TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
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
ns="Y:equations = navier-stokes;Y:prandtl = 0.72;Y:schmidt = 1.0"
for deck in A20 Aeq0 A0e1e-6; do
  list=()
  for r in 1 2 3; do
    c=OUTPUT/$deck-r$r
    ( TRANSPORT=$MMS_TRANSPORT; mkcase $c $deck $r periodic mms res "$ns" ) && runcase $c 1 && \
      ( TRANSPORT=; mkcase $c-euler $deck $r periodic mms res ) && runcase $c-euler 1 && \
      list+=($c $c-euler) || fail=1
  done
  python3 -B "$DECKS/check_cut.py" mms-truncation 1.8 "${list[@]}" || fail=1
done
if [[ $fail -eq 0 ]]; then
  echo "CutViscousTruncation: all checks passed"
else
  echo "CutViscousTruncation: FAILED"
fi
exit $fail
