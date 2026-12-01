#!/usr/bin/env bash
#===============================================================================
#  Known-answer check of the fluxes of a cut-overlap mesh
#
#  A pair whose geometry is known in closed form (make_case.py: G the unit cube
#  in 8^3 cells, H the cube [0.3, 0.7]^3 in 5^3 cells inside it, the files of
#  the cut as the preprocessor writes them), read and checked by MOSE's reader
#  of the cut file; every cell takes the exact value of a linear field at the
#  position it stands for, and the fluxes of every piece and open face must be
#  exact: the viscous flux of a linear velocity and of a linear temperature
#  within 1e-10, the convective flux of a contact within 1e-12, the closure of
#  every cut cell through the convective flux of a uniform state within
#  1e-12 h^2; a quadratic velocity must miss by more than 1e-6 (a control).
#  Then the same checks on the deck A20 at level 1 of ATLAS
#  (test/checks/cut-overlap/decks: the owner rotated in the cube), its cells at
#  the positions MOSE computes.
#  The program: test/unit/cut_known_answer_check.f90 (MOSE_CUT_CHECK_BIN, set
#  by ctest; by hand: build/test/cut_known_answer_check).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

BIN=${MOSE_CUT_CHECK_BIN:-../../../../build/test/cut_known_answer_check}
ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M

python3 -B make_case.py || exit 1
"$BIN" INPUT || exit 1

rm -rf A20
python3 -B ../decks/make_deck.py case A20 1 extrapolation uniform A20 > /dev/null || exit 1
"$BIN" A20/INPUT
