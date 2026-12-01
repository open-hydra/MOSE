#!/usr/bin/env bash
#===============================================================================
#  What MOSE_Lib_Cut gives a coupling on a cut-overlap mesh
#
#  Two pairs, read by MOSE's reader of the cut file: the closed-form pair of
#  Cut.KnownAnswer (make_case.py of test/checks/cut-overlap/known-answer: 24
#  groups, each of a cut cell and a whole one, 8 retired cells), and the pair
#  A20 of test/checks/cut-overlap/decks at level 1, written by ATLAS (83
#  groups, 50 of them of two cut cells: the partner a cut cell too, whose open
#  volume the group's takes; the leg fails without such a group). On every
#  cell of both blocks, Cut_Holder and
#  Cut_Group_Volume must give, before the cut file is read, the cell itself and
#  its volume; once it is read, against the lines of CELLS: 0 for a retired
#  cell, the member of lowest (k, j, i) for both members of a group, the cell
#  itself otherwise; the volume of the group (the two members' volumes of CELLS
#  summed) for a member, the open volume for a cut cell in no group, the
#  cell's volume otherwise. Exact.
#  The program: test/unit/cut_known_answer_check.f90, mode publics
#  (MOSE_CUT_CHECK_BIN, set by ctest; by hand: build/test/cut_known_answer_check).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

BIN=${MOSE_CUT_CHECK_BIN:-../../../../build/test/cut_known_answer_check}
ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M

status=0
python3 -B ../known-answer/make_case.py || exit 1
"$BIN" INPUT publics || status=1

rm -rf A20
python3 -B ../decks/make_deck.py case A20 1 extrapolation uniform A20 > /dev/null || exit 1
"$BIN" A20/INPUT publics | tee A20/publics.log
[[ ${PIPESTATUS[0]} -eq 0 ]] || status=1
ncc=$(sed -n 's/.* groups, \([0-9]*\) of two cut cells$/\1/p' A20/publics.log)
if [[ ${ncc:-0} -gt 0 ]]; then
  echo "  [ok  ] A20 r1: ${ncc} groups of two cut cells among those checked"
else
  echo "  [FAIL] A20 r1: no group of two cut cells: the leg checks nothing it was added for"
  status=1
fi
exit $status
