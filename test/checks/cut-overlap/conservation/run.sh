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
unset TRANSPORT

python3 -B "$DECKS/check_cut.py" drift 4.5e-14 "${steps[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" rsum 2.6e-14 "${one[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" drift 4.5e-14 -m 3e-15 "${psteps[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" rsum 2.6e-14 -m 6e-15 "${pone[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" merge 4e-15 "${sares[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutConservation: all checks passed"
else
  echo "CutConservation: FAILED"
fi
exit $fail
