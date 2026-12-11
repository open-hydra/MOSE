#!/usr/bin/env bash
#===============================================================================
#  A linear contact across cut-overlap meshes
#
#  The decks of test/checks/cut-overlap/decks, written by ATLAS (README.md
#  there), the outer faces of G extrapolated: A20, Aeq0, A0e1e-6 at levels 1
#  and 2 with rho = 1.3 + 1.1 x - 0.7 y + 0.5 z carried by u = (60, 30, 15)
#  m/s at p = 1e5 Pa; D (the wedge) at levels 1 and 2 with rho = 0.3 + 1.1 x
#  carried along the axis. HLLC, van Leer, one residual (a steady forward-Euler
#  step): |d rho/dt + u . grad rho| / (|u| |grad rho|) over the cells two or
#  more from the outer faces of G (the unit of every leg here: u . grad rho
#  vanishes as the flow turns normal to the gradient, the error of a fill does
#  not). Two, not three: a cell's residual reads cells at
#  most two away along an index line (the four cells of the stencil of each of
#  its faces; at a band face the neighbour's gradient, whose stencil is one
#  cell wide), so from two on no stencil holds a ghost cell of an outer face (a
#  400 ghost extrapolates T and p linearly: rho = p / (R T) is not linear in
#  rho) and no cell takes an outer face's flux (the cell's own state); a third
#  layer would leave out cells that no part of the boundary reaches.
#  Everywhere at most 6e-11, the ghost cells of the owner's 105 faces filled
#  linearly (cut-overlap-fill = linear, the default). A20 at level 2 again
#  with cut-overlap-fill = convex: exact where the stencils hold the cells of
#  one block (G regular, G band, H beyond its second layer), next to the cut
#  (cut cells, groups, H's first two layers) the ghost cells are blends of the
#  cells of G, first order where a donor is dropped: every bound of this band
#  part with the convex fill is about 3 times the largest figure measured with
#  those blends, here 0.17 (5.7e-2 measured, A20 at level 2; gfortran 12 and
#  ifx 2023.1 give the same figures).
#  B (the box with walls; the cut block's sheared face lies inside the owner:
#  its 106 faces) at level 1, the walls and the faces x = 0, 1 extrapolated
#  (400), rho = 0.3 + 1.1 x along x, over every cell (the band next to the 106
#  face lies on the cut block's outer faces), the regions of the cut only
#  (check_cut.py contact106): G band and H layer 2 at most 6e-11; G cut, G
#  grouped and H layer 1 at most 6e-11 with the linear fill (its donors beside
#  the 106 face bounded by the ghost cells across it, as their band fluxes
#  are; without them their limiter clipped the gradient of rho, to 4.81e-2 in
#  a cut cell, MEASURED on 2026-12-02), with the convex fill and the fills
#  ATLAS writes at most 0.22 (7.3e-2 measured); at most 6e-11 with fills exact
#  for the field (contact-x-exact: two cells of G per ghost layer, bracketing
#  the ghost along x, linear weights; the linear fill keeps them exact). The
#  run with the linear fill:
#  the boundary records filled after the retired cells, as MOSE counts them at
#  the end of the run, against the count from the files (check_cut.py late;
#  the walls' second cells, retired beside cut cells, are among them).
#  The other Riemann solvers and limiters on A20 at level 1 (as in
#  Cut.FreeStream, riemann-options-Mco = 0.1), the contact's two parts: the
#  exact part at most 6e-11 for every one (9.3e-14 measured); the band part at
#  most 6e-11 with the linear fill; each again with the convex fill (the
#  case's name ending in -convex): the band part at most 0.15 with the solvers
#  that resolve the contact (4.9e-2 measured with each), 0.37 with the
#  limiters (0.12 measured with superbee, 6.2e-2 with mc, 4.0e-2 with
#  vanalbada), 0.6 with HLLE, LLF and Rusanov (0.17, 0.20, 0.20 measured, in
#  the second layer of H: their dissipation, the full wave speeds, acts on the
#  jumps that the convex fills of the 105 ghost cells leave at the faces of the
#  first layer).
#  Two species (make_deck.py gas: A of the molar mass of air, B of 44, both the
#  table of test/common/Air), each partial density linear with its own gradient
#  (make_deck.py CONTACT2), so the fractions vary and the gas constant with them:
#  the rate of each against -u . grad rho_s, from the field after the step
#  (check_cut.py species), the error over |u| |grad rho_s|: exact part at most
#  6e-11 (5.3e-14 and 4.2e-14 measured), band part at most 6e-11 with the
#  linear fill, 0.18 with the convex one (5.9e-2 and 5.6e-2 measured). The
#  fills of the
#  retired cells and of the 105 and 106 ghost cells take the mean of the donors'
#  primitive variables, exact for the field; a mean of the conserved variables
#  puts the pressure of a retired cell off by 3e-5 (rho E is not linear in the
#  partial densities when the gas constant varies with them): the exact part
#  3.5e-5.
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
  st=contact
  [[ $deck == D ]] && st=contact-x
  for r in 1 2; do
    c=OUTPUT/$deck-r$r-$st
    mkcase $c $deck $r extrapolation $st res && runcase $c 1 && list+=($c) || fail=1
  done
done
c=OUTPUT/A20-r2-contact-convex
mkcase $c A20 2 extrapolation contact res "cut-overlap-fill = convex" && runcase $c 1 && list+=($c) || fail=1

python3 -B "$DECKS/check_cut.py" contact -b 0.17 "${list[@]}" || fail=1

# the other Riemann solvers and limiters, A20 at level 1
SCHEMES="HLLC+Tramel HLLC+Chen HLLC-PC HLLE HLLE++ SLAU SLAU2 LMRoe MiczekRoe AUSM+ AUSM+M LLF Rusanov exact"
others=()
lims=()
wide=()
for fill in linear convex; do
  sfx=
  [[ $fill == convex ]] && sfx=-convex
  for s in $SCHEMES; do
    c=OUTPUT/A20-r1-contact-${s//+/p}$sfx
    extra="riemann-solver = $s;riemann-options-Mco = 0.1;cut-overlap-fill = $fill"
    [[ $s == HLLC-PC ]] && extra="$extra;integration-variables = prec"
    mkcase $c A20 1 extrapolation contact res "$extra" && runcase $c 1 || { fail=1; continue; }
    case $s in HLLE|LLF|Rusanov) wide+=($c) ;; *) others+=($c) ;; esac
  done
  for l in vanalbada superbee mc; do
    c=OUTPUT/A20-r1-contact-$l$sfx
    mkcase $c A20 1 extrapolation contact res "flux-limiter = $l;cut-overlap-fill = $fill" && runcase $c 1 && \
      lims+=($c) || fail=1
  done
done
python3 -B "$DECKS/check_cut.py" contact -b 0.15 "${others[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" contact -b 0.37 "${lims[@]}" || fail=1
python3 -B "$DECKS/check_cut.py" contact -b 0.6 "${wide[@]}" || fail=1

# two species
for fill in linear convex; do
  c=OUTPUT/A20-r1-contact2
  [[ $fill == convex ]] && c=$c-convex
  mkcase $c A20 1 extrapolation contact2 res "cut-overlap-fill = $fill" && \
    python3 -B "$DECKS/make_deck.py" gas $c A:28.970418 B:44.0 && runcase $c 1 && \
    python3 -B "$DECKS/check_cut.py" species -b 0.18 $c || fail=1
done

for st in contact-x contact-x-exact; do
  mkcase OUTPUT/B-r1-$st B 1 extrapolation $st res && runcase OUTPUT/B-r1-$st 1 || fail=1
done
c=OUTPUT/B-r1-contact-x-convex
mkcase $c B 1 extrapolation contact-x res "cut-overlap-fill = convex" && runcase $c 1 || fail=1
python3 -B "$DECKS/check_cut.py" contact106 6e-11 OUTPUT/B-r1-contact-x || fail=1
python3 -B "$DECKS/check_cut.py" contact106 0.22 $c || fail=1
python3 -B "$DECKS/check_cut.py" contact106 6e-11 OUTPUT/B-r1-contact-x-exact || fail=1
python3 -B "$DECKS/check_cut.py" late OUTPUT/B-r1-contact-x || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutLinearContact: all checks passed"
else
  echo "CutLinearContact: FAILED"
fi
exit $fail
