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
#  them) with the linear fill of the 105 ghosts (the default). On A20 also
#  with the convex fill: 0.25 in the first layer of H there (its faces between
#  two of its cells take a tangential gradient from the ghost cells of the 105
#  faces, convex blends).
#  The blocks one cell thick, whose quadratic fits of the viscous variables
#  take their third direction from the face ghosts of the thin direction: T
#  (a plane, its faces across the thickness 0) at level 1 with linvel, at
#  most 5e-11 as above (7.1e-13 measured); D (a wedge about x, its k faces
#  200, which turn the velocity) at levels 1 and 2 with four axisymmetric
#  velocities at uniform density and pressure, the viscous part of each
#  cell's momentum residual against div tau at the cell (r the distance from
#  the axis): linrad (a radial velocity a r: a uniform stress, div tau = 0),
#  radx (the radial velocity r (a + e x): a hoop stress that varies along x,
#  div tau = (2/3 mu e, 0, 0)), pois (Poiseuille's axial velocity
#  u0 + b r^2: div tau = (4 mu b, 0, 0)) and axshear (the axial velocity
#  u0 + b r: div tau = (mu b / r, 0, 0)); max |R_v - div tau| V / (|tau| h^2)
#  per region at most 5e-3, measured at most 2.00e-3, 2.02e-3, 2.82e-3 and
#  2.05e-3, each in H layer 1. The wedge's own scheme is not exact for a
#  radial velocity: the cut block alone leaves 6.8e-5 per cell, where the
#  misses of a cell's opposite faces cancel; a cell with one face of the cut
#  and the others of the scheme keeps more of them, 1.7e-3 at level 2 in the
#  regular cells of G beside the band. With linear gradients in the band
#  radx, pois and axshear miss by up to 5.8e-3, 3.7e-2 and 1.6e-2; a fit in
#  the plane alone, no derivative across it, misses the hoop strain of linrad
#  and radx by 0.38 to 1.05. The fits of T at level 1 and of D at level 2
#  are all quadratic (the set-up's log); on D at level 1, where one row of G
#  lies between the cut and its outer face r = 0.7, some take the linear
#  least squares: printed, not gated.
#  With Navier-Stokes, the conduction switched off (prandtl = 1e30), the
#  energy of the same residual: the work of the stress, tau : grad u per cell
#  (u linear), against its closed form, in units of |tau| |u| h^2 (u at the
#  cell): at most 6e-11 in the regular cells and in the band of G (every band
#  face takes the linear velocity at its centroid). With the linear fill at
#  round-off in every region: next to the cut (the cut cells, the groups, the
#  first layer of H) at most 5e-10, a MEASURED bound, not a derived one, as
#  the velocity leg's below: 6.09e-11 measured in the first layer of H of A20
#  (5.93e-11 in the cut cells of Aeq0, 5.01e-11 in the groups of A20);
#  attributed to the conditioning of the least-squares solve next to the cut,
#  not proven. With conduction the band would miss: a group takes the
#  mean of the conserved variables of its two members at set-up, so its
#  temperature exceeds the uniform one by the spread of the kinetic energy
#  over them, and conduction carries that excess across its faces and its
#  neighbours' (1.4e-5 measured in the band); conduction is the
#  linear-temperature leg's. With the convex fill the pieces take the owner's
#  state through the convex fills: MEASURED bounds, about 3 times the largest
#  of the three decks, 3.5e-5 in the cut cells, 5.5e-5 in the groups, 0.4 in
#  the first layer of H (measured 1.1e-5, 1.8e-5, 0.13), checked on the A20
#  case with the convex fill. The work of the band faces at the two cells'
#  states instead of the face's: 1.8e-4, 5.6e-5, 6.9e-5 in the band.
#  The turbulence closure: on A20, Aeq0 and A0e1e-6 at level 1 and on the one
#  block G1 (periodic), one residual of Spalart-Allmaras at rest, uniform
#  density and pressure, nu~ linear (make_deck.py's state linnut), no wall
#  (the wall distance 1e8): the rate of rho nu~ against the closed form of the
#  model's diffusion as MOSE codes it, (1 + cb2) / sigma rho |grad nu~|^2 plus
#  the production and destruction at that distance (round-off); per region,
#  cells two or more from the outer faces, in units of the flux through a face
#  of area h^2 (check_cut.py turbulence): at most 5e-11 with the linear fill.
#  With the convex fill, in the first layer of H, the cut cells and the groups
#  (the convex fills of the 105 ghost cells, first order, through which the
#  first layer's stencils and the owner's state at the pieces pass) MEASURED
#  bounds: in the first layer of H about 3 times each deck's own figure, 2e-3
#  on A20, 8e-4 on Aeq0, 1.1e-3 on A0e1e-6 (measured 6.9e-4, 2.7e-4, 3.7e-4);
#  in the cut cells and the groups about 3 times the largest of the three
#  decks, 1e-3 and 1.5e-3 (measured 3.4e-4, 4.8e-4); checked on the A20 case
#  with the convex fill. The source takes its gradients in the least-squares
#  cells from their least-squares gradients; with central differences instead
#  in the groups: 6.4e-3 to 1.4e-2 on the three decks; in the owner's cells
#  that hold pieces: 4.7e-3 on A20, 1.8e-3 on Aeq0, 2.4e-3 on A0e1e-6, 2.2
#  times its deck's bound or more.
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
#  conditioning of the least-squares solve, not proven. These with the linear
#  fill of the 105 ghosts; on A20 also with the convex fill: in the first layer
#  of H, the cut cells and the groups (the convex fills of the 105 ghost cells:
#  the owner's state at the pieces, from slopes through them, sets mu and k
#  there) MEASURED bounds with the convex fills, about 3 times the largest of
#  the three decks: at rest 8e-4, 5e-4, 6e-4 (measured 2.8e-4, 1.6e-4,
#  2.1e-4); with the velocity 0.25 in the first layer (its tangential gradient
#  through the ghost cells, 0.15 measured), 3.5e-4 and 4e-4 in the cut cells
#  and the groups (1.1e-4, 1.4e-4). Each face takes mu and k at the state of
#  its centroid, where the flux of a linear field is exact; the pieces with mu
#  and k at the two cells' states: 2e-3 in the cut cells at rest.
#  The thin plane T (one cell thick, t = 1e-3 h, 1e4 from the origin; its faces
#  across the thickness 0): the free stream of the rest state and of the
#  uniform flow in units of the area of a face across the plane, V / h = h t:
#  at most 3e-11 (1.0e-11 measured: the round-off of the open areas and pieces
#  that ATLAS computes at coordinates of 1e4, about eps 1e4 / h).
#  The other Riemann solvers on A20 at level 1, the rest state and the uniform
#  flow, the same bound (1.0e-15 measured, every solver): HLLC+Tramel and
#  HLLC+Chen (their shock detectors on), HLLC-PC (with its preconditioned
#  update), HLLE, HLLE++, SLAU, SLAU2, LMRoe, MiczekRoe, AUSM+, AUSM+M, LLF,
#  Rusanov, riemann-options-Mco = 0.1 (HLLC+Chen, AUSM+M and LMRoe need it).
#  LMRoe in its regime and HLLC: the uniform flow at Mach 1.1e-3 (make_deck.py's
#  obliquelm), riemann-options-Mco = 1e-3, the outer faces extrapolated and
#  periodic, the same bound (1.0e-15 measured). Refused on a cut mesh
#  (InputChecks.CutOverlap): the exact solver, whose energy flux takes the
#  total enthalpy with the normal speed only.
#  The CFL ramp (cfl-rise-threshold = 4): the step of every cell of the first
#  iteration a quarter of the plain one, bit for bit, the cut cells and the
#  groups too (their own branch of Compute_dt), with the Euler equations and
#  with Navier-Stokes.
#  The mean diffusive metric: the linear velocity's viscous closure of A20 at
#  level 1, the bounds of stencil (the same figures: the key acts on the faces
#  between regular cells, which the decks hold uniform; the faces of the cut
#  take their own metric).
#  The walls at rest on B (all its outer faces): slip (300), adiabatic (301),
#  at the temperature of the rest state (302), Navier-Stokes: the free stream,
#  the same bound (2.1e-15 measured). At rest the viscous flux of a wall is zero:
#  these runs show no spurious flux, not the flux of a wall (Cut.Conservation).
#  The walls of the cut cells and groups: B and W (the unit cube, a box whose
#  face y = 0.6 h cuts its first layer parallel to the wall: make_deck.py W),
#  the face y = 0 a wall at the rest temperature (302) or adiabatic (301), the
#  other outer faces symmetry, Navier-Stokes, one residual at cfl 1e-13: the
#  wall file holds the walls of the state as it starts (at cfl 1e-10 the cells
#  whose residual is not zero, next to the cut and to a symmetry face normal to
#  the flow, move them by up to 6e-11). The heat flux of walltemp (T linear in
#  y) and the traction of wallvel (u = 60 y) against -k dT/dy and (mu du/dy, 0,
#  0) (check_cut.py wall): at most 2e-13 in the cut cells and groups of both
#  decks and in the whole cells of W (6.6e-14 measured); with the distance of
#  the whole cell's centre the cut cells miss by the ratio of the two distances
#  less one (0.40 on W, 3.9e-2 on B). The whole wall cells of B are printed, not
#  gated: next to its symmetry face z = 1 they miss by 5.6e-3, heat flux and
#  traction alike, and the same with the cut block alone (no cut file, its 106
#  faces slip walls): the regular scheme's wall gradient next to a symmetry face
#  of the sheared block, not the cut.
#  The wall that heats the gas (301, the heat flux -k G of walltemp into it),
#  B and W, walltempp (the temperature of walltemp at the uniform density, the
#  pressure rho R T): the wall temperature that the wall estimates against the
#  exact one, LINT_T0 (the conductivity of the table is constant): at most
#  2e-13 G h in the cut cells and groups (1.7e-14 measured; with the distance of
#  the whole cell's centre 0.20 G h on W, 2.0e-2 on B). The closure of the cells
#  beside the face y = 0, two or more from the other outer faces (check_cut.py
#  closure): each run less its twin, the same case with the viscosity, the
#  conductivity and the heat flux of 301 times 1e-12 (the same ghost cells and
#  convective fluxes); the energy of walltempp and the momentum of wallvel, the
#  wall 301 or 302, against zero in units of the flux through a face of area
#  h^2: at most 2e-13 and 5e-14 (6.3e-14 and 1.5e-14 measured). The faces that
#  the cut file lists carry their fluxes through their open areas, and on B the
#  faces y = 0 of the cut cells and groups are open by 0.03 to 0.63 of a face
#  (W's are whole): with the whole face's area there the closures miss by 0.51
#  to 0.85 on B, while the wall file's values per unit area stay within 3.3e-12.
#  Not walltemp: its density p / (R T) is not linear, the fills of the owner's
#  ghost cells are exact on fields linear in the primitive variables, and its
#  energy closes to 2.6e-4 only. The whole cells of B are printed, not gated:
#  the energy of walltempp with the wall 301 to round-off (2.4e-14: the
#  quadratic fits of the band faces), with 302, and the momentum of wallvel,
#  to 5.3e-3, where the wall's flux takes the regular scheme's gradient (the
#  heat flux and the traction of B's whole cells miss by 5.6e-3, above); not
#  isolated further.
#  The symmetry plane y = 0 (300) of the cut cells and groups: B and W,
#  linvelsym (a linear velocity that the plane mirrors: v = 0.4 y, u and w
#  linear in x and z, so that d v / d y and the derivatives along the plane are
#  not zero), Navier-Stokes, the other outer faces extrapolated (W's symmetry),
#  less the twin: the momentum against zero, at most 3e-11 of |tau| h^2
#  (1.05e-11 measured: the round-off of the pressure's fluxes, p / |tau| 5e4);
#  the energy, which the plane does not change (its stress is normal to it, the
#  velocity along it), against the work of the stress, tau : grad u V: with the
#  linear fill of the 105 ghosts at most 1.2e-10 of |tau| |u| h^2, every class
#  (3.9e-11 measured, B's groups); again with the convex fill (the cases ending
#  in -convex) at most 4e-5 (1.3e-5 measured: the band's faces, as in the
#  viscous closure above). The face of a cut cell or group takes the normal derivative
#  over twice the distance of the point where the state stands, and the face of
#  every cell of the band (the cells next to them too) the cell's least-squares
#  gradient along the plane; with the whole cell's distance and the differences
#  of the index neighbours the cut cells miss by 1.04 on W (the normal
#  derivative 3/5 of its value) and 6.8e-3 on B, the groups of B by 0.45, and
#  the whole cells next to them, whose index neighbours' states stand at open
#  centroids, by 2.7e-2 on W and 0.13 on B. W's whole cells at the same bound
#  (2.9e-12 measured). B's whole cells, in its sheared block, are printed, not
#  gated: the energy 4.2e-7 (the quadratic fits of the band faces), the
#  momentum 1.3e-2. The cut block alone (no cut file) misses the same cells by
#  0.14 to 0.47, and by 0.03 to 0.47 with the exact gradient on its symmetry
#  faces: there the regular scheme's faces next to the plane other than the
#  symmetry face miss by more than this residue, which is not isolated
#  further.
#  The point-implicit factor of Spalart-Allmaras next to a wall: B and W at
#  rest, uniform density, pressure and nu~ (uniform+nut), the face y = 0 an
#  adiabatic wall (301), one residual with the factor of a steady step (the
#  default) and one without it (point-implicit = false): per cell the ratio of
#  the two rates of rho nu~ against 1 + dt 2 cw1 fw nu~ / d^2, d the distance
#  from the wall of the point where the state of the cell stands (the mean of
#  its nodes; the centroid of the open part of a cut cell, of the group for its
#  members: the model's distance is moved there at set-up), fw at rest
#  (check_cut.py implicit): relative miss at most 1e-12 (3.1e-13 measured; the
#  factor from 0.267 to 1 on B, from 0.174 on W). With the distance of the
#  whole cell's centre the cut cells miss by 8.0e-2 on B and 0.64 on W, the
#  groups by 2.7e-2 and 5.6e-2. Without the factor in the cut cells' source
#  (SA_Source_Cut), or with the call's flag false, the cut cells miss by orders
#  of magnitude; the decks without a wall cannot see it (d = 1e8).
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

# the thin plane: one cell thick, the faces across the thickness 0
plane=()
for st in uniform oblique; do
  c=OUTPUT/T-r1-$st
  mkcase $c T 1 extrapolation $st res && runcase $c 1 && plane+=($c) || fail=1
done
python3 -B "$DECKS/check_cut.py" freestream -t 3e-11 "${plane[@]}" || fail=1

# the other Riemann solvers
SCHEMES="HLLC+Tramel HLLC+Chen HLLC-PC HLLE HLLE++ SLAU SLAU2 LMRoe MiczekRoe AUSM+ AUSM+M LLF Rusanov"
schemes=()
for s in $SCHEMES; do
  for st in uniform oblique; do
    c=OUTPUT/A20-r1-$st-${s//+/p}
    extra="riemann-solver = $s;riemann-options-Mco = 0.1"
    [[ $s == HLLC-PC ]] && extra="$extra;integration-variables = prec"
    mkcase $c A20 1 extrapolation $st res "$extra" && runcase $c 1 && schemes+=($c) || fail=1
  done
done
python3 -B "$DECKS/check_cut.py" freestream "${schemes[@]}" || fail=1

# the uniform flow at Mach 1.1e-3: LMRoe in its regime (riemann-options-Mco = 1e-3) and HLLC
lowmach=()
for s in LMRoe HLLC; do
  for faces in extrapolation periodic; do
    c=OUTPUT/A20-r1-$faces-obliquelm-$s
    mkcase $c A20 1 $faces obliquelm res "riemann-solver = $s;riemann-options-Mco = 1e-3" && runcase $c 1 && \
      lowmach+=($c) || fail=1
  done
done
python3 -B "$DECKS/check_cut.py" freestream "${lowmach[@]}" || fail=1

# the CFL ramp: cfl-rise-threshold = 4, the first step a quarter of the plain one
c=OUTPUT/A20-r1-oblique-ramp
mkcase $c A20 1 extrapolation oblique res "cfl-rise-threshold = 4" && runcase $c 1 && \
  python3 -B "$DECKS/check_cut.py" ramp 0 0.25 $c OUTPUT/A20-r1-oblique || fail=1

# the viscous closure
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
pairs=()
for deck in A20 Aeq0 A0e1e-6; do
  ns=OUTPUT/$deck-r1-linvel-ns
  eu=OUTPUT/$deck-r1-linvel-euler
  mkcase $ns $deck 1 extrapolation linvel res "Y:equations = navier-stokes;Y:prandtl = 1e30" && \
    runcase $ns 1 && mkcase $eu $deck 1 extrapolation linvel res && runcase $eu 1 && pairs+=($ns $eu) || fail=1
done
ns=OUTPUT/A20-r1-linvel-ns-convex
eu=OUTPUT/A20-r1-linvel-euler-convex
mkcase $ns A20 1 extrapolation linvel res "Y:equations = navier-stokes;Y:prandtl = 1e30;cut-overlap-fill = convex" && \
  runcase $ns 1 && mkcase $eu A20 1 extrapolation linvel res "cut-overlap-fill = convex" && runcase $eu 1 && \
  pairs+=($ns $eu) || fail=1
python3 -B "$DECKS/check_cut.py" viscous 5e-11 0.25 -e 6e-11 0.4 "H layer 1,G cut=3.5e-5,G grouped=5.5e-5" \
  -l "H layer 1=5e-10,G cut=5e-10,G grouped=5e-10" "${pairs[@]}" || fail=1

# the viscous closure of the blocks one cell thick: T (a plane) with linvel, D (a wedge about x) with linrad, radx,
# pois and axshear
thin=()
wedge=()
for c in T:1:linvel D:1:linrad D:2:linrad D:1:radx D:2:radx D:1:pois D:2:pois D:1:axshear D:2:axshear; do
  deck=${c%%:*}; rest=${c#*:}; r=${rest%%:*}; st=${rest#*:}
  ns=OUTPUT/$deck-r$r-$st-ns
  eu=OUTPUT/$deck-r$r-$st-euler
  mkcase $ns $deck $r extrapolation $st res "Y:equations = navier-stokes;Y:prandtl = 1e30" && runcase $ns 1 && \
    mkcase $eu $deck $r extrapolation $st res && runcase $eu 1 || { fail=1; continue; }
  if [[ $deck == T ]]; then thin+=($ns $eu); else wedge+=($ns $eu); fi
  fits=$(grep -a -o '[0-9]* over one index ring, [0-9]* over two' $ns/run.log)
  if [[ $deck == D && $r == 1 ]]; then
    [[ $st == linrad ]] && echo "         not gated: $deck-r$r-$st-ns: fits $fits; $(grep -a -o \
      '[0-9]* cells whose neighbours' $ns/run.log || echo 'none') take the linear least squares"
  elif grep -a -q 'do not span a quadratic' $ns/run.log; then
    echo "  [FAIL] $deck-r$r-$st-ns: fits $fits, and some take the linear least squares:"
    grep -a 'do not span a quadratic' $ns/run.log | sed 's/^ */        /'
    fail=1
  else
    echo "  [ok  ] $deck-r$r-$st-ns: every quadratic fit of the cut spans its cells: $fits"
  fi
done
python3 -B "$DECKS/check_cut.py" viscous 5e-11 5e-11 "${thin[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" viscous 5e-3 5e-3 "${wedge[@]}" || fail=1

# the CFL ramp of a viscous step
c=OUTPUT/A20-r1-linvel-ns-ramp
mkcase $c A20 1 extrapolation linvel res "Y:equations = navier-stokes;Y:prandtl = 1e30;cfl-rise-threshold = 4" && \
  runcase $c 1 && python3 -B "$DECKS/check_cut.py" ramp 0 0.25 $c OUTPUT/A20-r1-linvel-ns || fail=1

# the mean diffusive metric
ns=OUTPUT/A20-r1-linvel-ns-mean
mkcase $ns A20 1 extrapolation linvel res "Y:equations = navier-stokes;Y:prandtl = 1e30;diffusive-metric = mean" && \
  runcase $ns 1 && python3 -B "$DECKS/check_cut.py" viscous 5e-11 0.25 $ns OUTPUT/A20-r1-linvel-euler || fail=1

# the walls at rest: slip (300), adiabatic (301) and at the rest temperature (302), Navier-Stokes
walls=()
for w in 300 301 302; do
  c=OUTPUT/B-r1-uniform-ns-$w
  mkcase $c B 1 symmetry uniform res "Y:equations = navier-stokes" && \
    { [[ $w == 300 ]] || python3 -B "$DECKS/make_deck.py" walls $c $w all T0 > /dev/null; } && runcase $c 1 && \
    walls+=($c) || fail=1
done
python3 -B "$DECKS/check_cut.py" freestream "${walls[@]}" || fail=1

# the walls of the cut cells and groups: B and W (the cut parallel to its wall through the first layer), the face
# y = 0 at the rest temperature (302) or adiabatic (301), the others symmetry; at cfl 1e-13 the wall file holds the
# walls of the state as it starts: the heat flux of walltemp and the traction of wallvel against their closed forms
for deck in B W; do
  shown=()
  [[ $deck == B ]] && shown=(-s)
  c=OUTPUT/$deck-r1-walltemp-302
  mkcase $c $deck 1 symmetry walltemp res "Y:equations = navier-stokes;cfl = 1e-13" && \
    python3 -B "$DECKS/make_deck.py" walls $c 302 y0 T0 > /dev/null && runcase $c 1 && \
    python3 -B "$DECKS/check_cut.py" wall ${shown[@]+"${shown[@]}"} 2e-13 heat $c || fail=1
  for w in 301 302; do
    c=OUTPUT/$deck-r1-wallvel-$w
    mkcase $c $deck 1 symmetry wallvel res "Y:equations = navier-stokes;cfl = 1e-13" && \
      python3 -B "$DECKS/make_deck.py" walls $c $w y0 T0 > /dev/null && runcase $c 1 && \
      python3 -B "$DECKS/check_cut.py" wall ${shown[@]+"${shown[@]}"} 2e-13 stress $c || fail=1
  done
done

# the wall that heats the gas (301, the heat flux -k G of walltemp into it): the wall temperature it estimates against
# the exact one; the closure of the walls and of the symmetry plane y = 0 through the open areas of their faces: each
# run less its twin (the viscosity and the conductivity 1e-12 of the run's, the heat flux of 301 with them: the same
# ghost cells and convective fluxes); walltempp for the heat (every variable of the fills linear), wallvel for the
# stress, linvelsym (a velocity that the plane mirrors) for the symmetry plane
TWIN=$HERE/OUTPUT/transport-twin.dat
python3 -B "$DECKS/make_deck.py" transport-scaled "$TRANSPORT" "$TWIN" 1e-12 || fail=1
TABLE=$TRANSPORT
for deck in B W; do
  shown=()
  [[ $deck == B ]] && shown=(-s)
  for w in 301 302; do
    v=T0
    [[ $w == 301 ]] && v=kG
    c=OUTPUT/$deck-r1-walltempp-$w
    for d in $c $c-twin; do
      [[ $d == $c-twin ]] && TRANSPORT=$TWIN
      mkcase $d $deck 1 symmetry walltempp res "Y:equations = navier-stokes;cfl = 1e-13" && \
        python3 -B "$DECKS/make_deck.py" walls $d $w y0 $v > /dev/null && runcase $d 1 || fail=1
      TRANSPORT=$TABLE
    done
    if [[ $w == 301 ]]; then
      python3 -B "$DECKS/check_cut.py" wall ${shown[@]+"${shown[@]}"} 2e-13 tw $c || fail=1
    fi
    python3 -B "$DECKS/check_cut.py" closure ${shown[@]+"${shown[@]}"} 2e-13 heat $c $c-twin || fail=1
    c=OUTPUT/$deck-r1-wallvel-$w
    TRANSPORT=$TWIN
    mkcase $c-twin $deck 1 symmetry wallvel res "Y:equations = navier-stokes;cfl = 1e-13" && \
      python3 -B "$DECKS/make_deck.py" walls $c-twin $w y0 T0 > /dev/null && runcase $c-twin 1 && \
      python3 -B "$DECKS/check_cut.py" closure ${shown[@]+"${shown[@]}"} 5e-14 stress $c $c-twin || fail=1
    TRANSPORT=$TABLE
  done
  c=OUTPUT/$deck-r1-linvelsym
  faces=extrapolation
  [[ $deck == W ]] && faces=symmetry
  for fill in linear convex; do
    s=
    [[ $fill == convex ]] && s=-convex
    for d in $c$s $c$s-twin; do
      [[ $d == $c$s-twin ]] && TRANSPORT=$TWIN
      mkcase $d $deck 1 $faces linvelsym res \
        "Y:equations = navier-stokes;Y:prandtl = 1e30;cut-overlap-fill = $fill" && \
        python3 -B "$DECKS/make_deck.py" symmetry $d y0 > /dev/null && runcase $d 1 || fail=1
      TRANSPORT=$TABLE
    done
  done
  python3 -B "$DECKS/check_cut.py" closure ${shown[@]+"${shown[@]}"} -e 1.2e-10 3e-11 sym $c $c-twin || fail=1
  python3 -B "$DECKS/check_cut.py" closure ${shown[@]+"${shown[@]}"} -e 4e-5 3e-11 sym $c-convex $c-convex-twin || fail=1
done


# the turbulence closure
sa=()
for c in A20:extrapolation Aeq0:extrapolation A0e1e-6:extrapolation G1:periodic; do
  deck=${c%%:*}
  d=OUTPUT/$deck-r1-linnut
  mkcase $d $deck 1 ${c#*:} linnut res "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && sa+=($d) || \
    fail=1
done
d=OUTPUT/A20-r1-linnut-convex
mkcase $d A20 1 extrapolation linnut res "Y:equations = navier-stokes;Y:turbulence = SA;cut-overlap-fill = convex" && \
  runcase $d 1 && sa+=($d) || fail=1
for c in A20-r1-linnut:2e-3 Aeq0-r1-linnut:8e-4 A0e1e-6-r1-linnut:1.1e-3 G1-r1-linnut:2e-3 A20-r1-linnut-convex:2e-3; do
  d=OUTPUT/${c%%:*}
  [[ " ${sa[*]} " == *" $d "* ]] || continue
  python3 -B "$DECKS/check_cut.py" turbulence 5e-11 0.25 "H layer 1=${c#*:},G cut=1e-3,G grouped=1.5e-3" "$d" || fail=1
done

# the point-implicit factor next to a wall (301 at y = 0): with it (the default of a steady step) and without
for deck in B W; do
  pin=OUTPUT/$deck-r1-implicit
  pex=OUTPUT/$deck-r1-explicit
  for d in $pin $pex; do
    extra="Y:equations = navier-stokes;Y:turbulence = SA"
    [[ $d == $pex ]] && extra="$extra;T:point-implicit = false"
    mkcase $d $deck 1 symmetry uniform+nut res "$extra" && \
      python3 -B "$DECKS/make_deck.py" walls $d 301 y0 > /dev/null && runcase $d 1 || fail=1
  done
  python3 -B "$DECKS/check_cut.py" implicit 1e-12 $pin $pex || fail=1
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
ns=OUTPUT/A20-r1-lintemp-ns-convex
eu=OUTPUT/A20-r1-lintemp-euler-convex
mkcase $ns A20 1 extrapolation lintemp res "Y:equations = navier-stokes;cut-overlap-fill = convex" && runcase $ns 1 && \
  mkcase $eu A20 1 extrapolation lintemp res "cut-overlap-fill = convex" && runcase $eu 1 && tpairs+=($ns $eu) || fail=1
python3 -B "$DECKS/check_cut.py" viscous-t 5e-11 0.25 "H layer 1=8e-4,G cut=5e-4,G grouped=6e-4" "${tpairs[@]}" || \
  fail=1
ns=OUTPUT/A20-r1-linvelt-ns-convex
eu=OUTPUT/A20-r1-linvelt-euler-convex
mkcase $ns A20 1 extrapolation linvelt res "Y:equations = navier-stokes;cut-overlap-fill = convex" && runcase $ns 1 && \
  mkcase $eu A20 1 extrapolation linvelt res "cut-overlap-fill = convex" && runcase $eu 1 && vpairs+=($ns $eu) || fail=1
python3 -B "$DECKS/check_cut.py" viscous-t 5e-10 0.25 "H layer 1,G cut=3.5e-4,G grouped=4e-4" "${vpairs[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutFreeStream: all checks passed"
else
  echo "CutFreeStream: FAILED"
fi
exit $fail
