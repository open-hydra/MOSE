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
#  With Navier-Stokes, the conduction switched off (prandtl = 1e30), the
#  energy of the same residual: the work of the stress, tau : grad u per cell
#  (u linear), against its closed form, in units of |tau| |u| h^2 (u at the
#  cell): at most 6e-11 in the regular cells and in the band of G (every band
#  face takes the linear velocity at its centroid). With conduction the band
#  would miss: a group takes the mean of the conserved variables of its two
#  members at set-up, so its temperature exceeds the uniform one by the spread
#  of the kinetic energy over them, and conduction carries that excess across
#  its faces and its neighbours' (1.4e-5 measured in the band); conduction is
#  the linear-temperature leg's. The pieces take the owner's state through the
#  convex fills: MEASURED bounds, about 3 times the largest of the three decks,
#  3.5e-5 in the cut cells, 5.5e-5 in the groups, 0.4 in the first layer of H
#  (measured 1.1e-5, 1.8e-5, 0.13). The work of the band faces at the two
#  cells' states instead of the face's: 1.8e-4, 5.6e-5, 6.9e-5 in the band.
#  The turbulence closure: on A20, Aeq0 and A0e1e-6 at level 1 and on the one
#  block G1 (periodic), one residual of Spalart-Allmaras at rest, uniform
#  density and pressure, nu~ linear (make_deck.py's state linnut), no wall
#  (the wall distance 1e8): the rate of rho nu~ against the closed form of the
#  model's diffusion as MOSE codes it, (1 + cb2) / sigma rho |grad nu~|^2 plus
#  the production and destruction at that distance (round-off); per region,
#  cells two or more from the outer faces, in units of the flux through a face
#  of area h^2 (check_cut.py turbulence): at most 5e-11; in the first layer of
#  H, the cut cells and the groups (the convex fills of the 105 ghost cells,
#  first order, through which the first layer's stencils and the owner's state
#  at the pieces pass) MEASURED bounds with the convex fills: in the first
#  layer of H about 3 times each deck's own figure, 2e-3 on A20, 8e-4 on Aeq0,
#  1.1e-3 on A0e1e-6 (measured 6.9e-4, 2.7e-4, 3.7e-4); in the cut cells and
#  the groups about 3 times the largest of the three decks, 1e-3 and 1.5e-3
#  (measured 3.4e-4, 4.8e-4). The source takes its gradients in the
#  least-squares cells from their least-squares gradients; with central
#  differences instead in the groups: 6.4e-3 to 1.4e-2 on the three decks; in
#  the owner's cells that hold pieces: 4.7e-3 on A20, 1.8e-3 on Aeq0, 2.4e-3
#  on A0e1e-6, 2.2 times its deck's bound or more.
#  The viscous closure with a viscosity and a conductivity proportional to
#  the temperature (make_deck.py transport-linear): on A20, Aeq0 and A0e1e-6
#  at level 1, one residual of a linear temperature at uniform density, at
#  rest (lintemp) and with the linear velocity (linvelt), with Navier-Stokes
#  and with the Euler equations; the viscous part of the energy at rest and of
#  the momentum with the velocity against its closed form per cell,
#  (dk/dT) |grad T|^2 and (dmu/dT) S0 . grad T (check_cut.py viscous-t): at
#  most 5e-11 at rest. With the velocity at most 5e-10, a MEASURED bound, not
#  a derived one: 6.0e-11 measured in the band of G on Aeq0, the same with
#  the viscosity x 10 and with the mean velocity removed; attributed to the
#  conditioning of the least-squares solve, not proven. In the first layer of
#  H, the cut cells and the groups (the convex fills of the 105 ghost cells:
#  the owner's state at the pieces, from slopes through them, sets mu and k
#  there) MEASURED bounds with the convex fills, about 3 times the largest of
#  the three decks: at rest 8e-4, 5e-4, 6e-4 (measured 2.8e-4, 1.6e-4,
#  2.1e-4); with the velocity 0.25 in the first layer (its tangential gradient
#  through the ghost cells, 0.15 measured), 3.5e-4 and 4e-4 in the cut cells
#  and the groups (1.1e-4, 1.4e-4). Each face takes mu and k at the state of
#  its centroid, where the flux of a linear field is exact; the pieces with mu
#  and k at the two cells' states: 2e-3 in the cut cells at rest.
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
  mkcase $ns $deck 1 extrapolation linvel res "Y:equations = navier-stokes;Y:prandtl = 1e30" && \
    runcase $ns 1 && mkcase $eu $deck 1 extrapolation linvel res && runcase $eu 1 && pairs+=($ns $eu) || fail=1
done
python3 -B "$DECKS/check_cut.py" viscous 5e-11 0.25 -e 6e-11 0.4 "H layer 1,G cut=3.5e-5,G grouped=5.5e-5" \
  "${pairs[@]}" || fail=1

# the turbulence closure
sa=()
for c in A20:extrapolation Aeq0:extrapolation A0e1e-6:extrapolation G1:periodic; do
  deck=${c%%:*}
  d=OUTPUT/$deck-r1-linnut
  mkcase $d $deck 1 ${c#*:} linnut res "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && sa+=($d) || \
    fail=1
done
for c in A20:2e-3 Aeq0:8e-4 A0e1e-6:1.1e-3 G1:2e-3; do
  d=OUTPUT/${c%%:*}-r1-linnut
  [[ " ${sa[*]} " == *" $d "* ]] || continue
  python3 -B "$DECKS/check_cut.py" turbulence 5e-11 0.25 "H layer 1=${c#*:},G cut=1e-3,G grouped=1.5e-3" "$d" || fail=1
done

# the viscous closure, mu and k proportional to the temperature
TRANSPORT=$HERE/OUTPUT/transport-linear.dat
python3 -B "$DECKS/make_deck.py" transport-linear "$TRANSPORT" || fail=1
tpairs=()
vpairs=()
for deck in A20 Aeq0 A0e1e-6; do
  for st in lintemp linvelt; do
    ns=OUTPUT/$deck-r1-$st-ns
    eu=OUTPUT/$deck-r1-$st-euler
    mkcase $ns $deck 1 extrapolation $st res "Y:equations = navier-stokes" && runcase $ns 1 && \
      mkcase $eu $deck 1 extrapolation $st res && runcase $eu 1 || { fail=1; continue; }
    if [[ $st == lintemp ]]; then tpairs+=($ns $eu); else vpairs+=($ns $eu); fi
  done
done
python3 -B "$DECKS/check_cut.py" viscous-t 5e-11 0.25 "H layer 1=8e-4,G cut=5e-4,G grouped=6e-4" "${tpairs[@]}" || \
  fail=1
python3 -B "$DECKS/check_cut.py" viscous-t 5e-10 0.25 "H layer 1,G cut=3.5e-4,G grouped=4e-4" "${vpairs[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutFreeStream: all checks passed"
else
  echo "CutFreeStream: FAILED"
fi
exit $fail
