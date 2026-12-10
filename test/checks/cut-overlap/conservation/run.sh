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
#    cells left out) at most 4.5e-14, the solution finite. The drift is the
#    round-off of the update; the largest is that of A20 at level 2 (mass),
#    1.79e-14 with ifx 2023.1 (RELEASE) and 1.83e-14 with gfortran 12
#    (TESTING), every other deck 5.3e-15 or less (gfortran): two compilers and
#    two optimisation levels move the largest by 2 %, the bound leaves 2.5
#    times it. A defect of the fluxes moves it by orders of magnitude (one side
#    of the band faces dropped: 5e-2).
#  - One residual (a steady forward-Euler step) of the same state:
#    |sum R V| / sum |R V| of mass and energy at most 2.6e-14 (each flux leaves
#    one cell and enters the other; the walls carry no mass or energy).
#  With viscous terms (Navier-Stokes, viscosity 10 Pa s: the table of
#  test/2D/viscous/mms): A20 at levels 1 and 2 in the periodic cube, the bump
#  at rest (its heat flux in the residual, its stresses over the steps), the
#  same two checks (the viscous flux of the pieces and of the open faces leaves
#  one cell and enters the other too), and the momentum: its total change over
#  the steps over sum |rho u_i| V, and |sum R V| / sum |R V| of each component,
#  at most 3e-15 and 6e-15 (round-off, about 3 times the largest measured,
#  9.0e-16 and 1.9e-15, gfortran 12 TESTING). The viscous momentum of the
#  pieces left out on the owner's side: 5.6e-5 or more. With the turbulence
#  model on (Spalart-Allmaras, nu~ = 50 (1 + 20 f) m2/s on the bump f: the
#  eddy viscosity 2.3 to 36 times the laminar one), the same cases and checks;
#  and one residual of the same state with the members of each group at their
#  own positions (make_deck.py's -own: densities and rho nu~ differ), whose
#  merge at set-up keeps, per group, the totals of mass and rho nu~ over the
#  open volumes: the field less the step's increment against INPUT/ic.tec,
#  at most 4e-15 (about 10 times the largest measured, 4.1e-16, gfortran 12
#  TESTING; a merge of rho nu~ as a mass fraction, weighted by the members'
#  masses: 6.3e-4).
#  A gas of two species with viscous terms: A20 at level 1 in the periodic
#  cube, make_deck.py's state bump2 (the bump at rest, the mass fraction of B
#  0.2 + 2 f, f the bump's fraction; A of the molar mass of air, B of 44, both
#  the table of test/common/Air: make_deck.py gas), Navier-Stokes with the
#  table of test/2D/viscous/mms under each name (make_deck.py transport-gas)
#  and a Schmidt number of 1: the composition diffuses and the heat is
#  conducted through the pieces and the band faces, ten RK3 steps. The total
#  mass of each species and the total energy (each species' cp T less R_s T)
#  at most 4.5e-14 relative, the momentum at most 3e-15 as above
#  (check_cut.py mixture; ifx 2023.1 RELEASE 9.9e-15, 5.5e-15, 4.0e-15 and
#  4.3e-17 measured). The cut cells taking half of the species part of the
#  viscous fluxes of their pieces (their owners the whole) leave 1.8e-4 and
#  6.7e-4 on A and B and the energy at round-off: only the totals per
#  species see the diffusion of a species carried by one side.
#  The walls with viscous terms: B, the bump at rest, Navier-Stokes (viscosity
#  10 Pa s), ten RK3 steps, every outer face slip (300), adiabatic (301) or at
#  the rest temperature (302): mass and energy at most 4.5e-14 (1.8e-15 and
#  1.2e-16, 1.5e-15 and 0 measured), the mass alone with 302 (5.5e-16), whose
#  wall gives or takes heat.
#  The reacting gas of test/1D/Fer14 (H2, O2, Ar and the radicals of its 18
#  reactions; make_deck.py react: 900 K, 1800 K at the centre of the bump, at
#  rest at 1e5 Pa), A20 at level 1 in the periodic cube, the Euler equations,
#  five RK3 steps; finite-rate chemistry (H-radau5, at its default tolerances
#  and at 1e-12 relative, 1e-14 absolute) and equilibrium. The conservation
#  statement of the cut in a reacting run is exact: the total of Ar, the element
#  of one species that no reaction touches, at most 1e-14 (3.8e-15, 2.3e-15 at
#  1e-12, 1.9e-16 equilibrium measured: the transport through the cut while the
#  gas reacts; the fluxes of the pieces, the groups and the band are the same
#  for every species); the members of every group one state through the
#  chemistry. The rest bounds the integrator, not the cut: the chemistry step
#  itself moves the mass and the elements H and O, on the cube alone without a
#  cut too (G1, the same state and steps, run beside each: finite-rate 4.1e-6,
#  1.9e-5, 3.8e-5; at 1e-12 still 9.6e-9, 4.5e-8, 8.9e-8: its Jacobian is of
#  finite differences, the mechanism has no analytical one): on A20 each drift
#  at most 3 times the cube's in the same test (check_cut.py chemistry),
#  finite-rate 1.1e-6, 5.1e-6, 1.0e-5 measured (12 % of the hydrogen burnt), at
#  1e-12 5.7e-9, 2.7e-8, 5.3e-8, equilibrium 2.7e-11, 4.8e-11, 2.6e-10 against
#  the cube's 3.8e-11, 1.1e-10, 3.6e-10 (the departure threshold of the
#  equilibrium step, 1e-2, and its solver's tolerance). Chemistry_Newstate and
#  Chemistry_Equilibrium leave the retired cells alone; Fill_Retired writes them
#  again before any flux or output reads them, so no leg sees that.
#  Under ifx 2023.1 -O2 without -fp-model=strict the finite-rate legs can stop,
#  the one at 1e-12 too: H-radau5 "step size becomes too small", in a regular
#  cell (at the third step of the default one). Measured by that call alone on
#  inputs a few ulp apart: at the tolerance 1e-5 its step control collapses on
#  27 of 130 at -O2, 0 of 130 at -O0; with the tolerance 10 times either way on
#  none at either build (34 inputs each way). Build -O2 with -fp-model=strict
#  for these legs (both pass); the RELEASE build (IPO) and gfortran 12 pass as
#  built.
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
psteps=()
pone=()
sares=()
for c in A20:1:bump A20:2:bump Aeq0:1:bump A0e1e-6:1:bump D:1:bumpw B:1:bump; do
  deck=${c%%:*}; rest=${c#*:}; r=${rest%%:*}; st=${rest#*:}
  d=OUTPUT/$deck-r$r-steps
  mkcase $d $deck $r symmetry $st rk3:10 && runcase $d 1 && steps+=($d) || fail=1
  d=OUTPUT/$deck-r$r-residual
  mkcase $d $deck $r symmetry $st res && runcase $d 1 && one+=($d) || fail=1
done

TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
for r in 1 2; do
  d=OUTPUT/A20-r$r-viscous-steps
  mkcase $d A20 $r periodic bump rk3:10 "Y:equations = navier-stokes" && runcase $d 1 && psteps+=($d) || fail=1
  d=OUTPUT/A20-r$r-viscous-residual
  mkcase $d A20 $r periodic bump res "Y:equations = navier-stokes" && runcase $d 1 && pone+=($d) || fail=1
  d=OUTPUT/A20-r$r-sa-steps
  mkcase $d A20 $r periodic bump+nut rk3:10 "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && \
    psteps+=($d) || fail=1
  d=OUTPUT/A20-r$r-sa-residual
  mkcase $d A20 $r periodic bump+nut res "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && \
    pone+=($d) || fail=1
  d=OUTPUT/A20-r$r-sa-own
  mkcase $d A20 $r periodic bump+nut-own res "Y:equations = navier-stokes;Y:turbulence = SA" && runcase $d 1 && \
    sares+=($d) || fail=1
done
# a gas of two species with viscous terms: diffusion of the composition (Schmidt number 1) and conduction
mix=()
d=OUTPUT/A20-r1-mixture-steps
mkcase $d A20 1 periodic bump2 rk3:10 "Y:equations = navier-stokes;Y:schmidt = 1.0" && \
  python3 -B "$DECKS/make_deck.py" gas $d A:28.970418 B:44.0 && \
  python3 -B "$DECKS/make_deck.py" transport-gas "$TRANSPORT" $d && runcase $d 1 && mix+=($d) || fail=1
# the walls with viscous terms: slip (300), adiabatic (301), at the rest temperature (302: the mass only)
wsteps=()
for w in 300 301 302; do
  d=OUTPUT/B-r1-ns-$w
  mkcase $d B 1 symmetry bump rk3:10 "Y:equations = navier-stokes" && \
    { [[ $w == 300 ]] || python3 -B "$DECKS/make_deck.py" walls $d $w all T0 > /dev/null; } && runcase $d 1 && \
    wsteps+=($d) || fail=1
done
unset TRANSPORT

# the reacting gas of test/1D/Fer14 (Euler), finite-rate (the stiff integrator of the step, H-radau5; at its default
# tolerances and at 1e-12) and equilibrium, on A20 and on the cube alone
chem=()
TIGHT="C:ode-relative-tol-species = 1e-12;C:ode-absolute-tol-species = 1e-14"
TIGHT="$TIGHT;C:ode-relative-tol-temperature = 1e-12;C:ode-absolute-tol-temperature = 1e-14"
for m in finite-rate equilibrium finite-rate-tight; do
  extra="Y:chemistry = ${m%-tight}"
  [[ $m == *-tight ]] && extra="$extra;$TIGHT"
  for deck in A20 G1; do
    d=OUTPUT/$deck-r1-react-$m
    mkcase $d $deck 1 periodic react rk3:5 "$extra" && python3 -B "$DECKS/make_deck.py" fer14 $d && \
      runcase $d 1 || fail=1
  done
  chem+=(OUTPUT/A20-r1-react-$m)
done

python3 -B "$DECKS/check_cut.py" drift 4.5e-14 "${steps[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" rsum 2.6e-14 "${one[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" drift 4.5e-14 -m 3e-15 "${psteps[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" rsum 2.6e-14 -m 6e-15 "${pone[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" merge 4e-15 "${sares[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" mixture 4.5e-14 3e-15 "${mix[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" drift 4.5e-14 "${wsteps[@]:0:2}" || fail=1
for d in "${chem[@]}"; do
  python3 -B "$DECKS/check_cut.py" chemistry 3 1e-14 $d ${d/A20-r1/G1-r1} || fail=1
done
python3 -B "$DECKS/check_cut.py" drift 4.5e-14 -n "${wsteps[@]:2}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutConservation: all checks passed"
else
  echo "CutConservation: FAILED"
fi
exit $fail
