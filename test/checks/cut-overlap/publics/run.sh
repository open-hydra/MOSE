#!/usr/bin/env bash
#===============================================================================
#  What MOSE_Lib_Cut gives a coupling on a cut-overlap mesh
#
#  The closed-form pair of Cut.KnownAnswer (make_case.py of
#  test/checks/cut-overlap/known-answer: 24 groups, 8 retired cells), read by
#  MOSE's reader of the cut file. On every cell of both blocks, Cut_Holder and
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

python3 -B ../known-answer/make_case.py || exit 1
"$BIN" INPUT publics
