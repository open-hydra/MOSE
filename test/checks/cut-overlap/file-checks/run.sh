#!/usr/bin/env bash
#===============================================================================
#  Checks of the cut file by MOSE's reader: the merging threshold of cut cells
#  and the group ids
#
#  The preprocessor merges a cut cell into a group when its open fraction is
#  below 0.5 - 1e-12; MOSE recomputes the fraction from the printed volumes
#  with its own round-off, so its checks carry a band of 1e-9: a cut cell in no
#  group is refused only below 0.5 - 1e-9; the small member of a group must be
#  below 0.5 and its partner at 0.5 - 1e-9 or more.
#  The pair of Cut.KnownAnswer (make_case.py) with H = [0.3125, 0.6875]^3: the
#  faces of H lie on mid-planes of the cells of G, and the 24 cut cells next to
#  them are open by exactly one half, in no group. On it:
#    half           the whole known-answer check (the fluxes) passes;
#  and, read and checked only, with open volumes and groups changed in cut.txt:
#    tie            a cell at 0.5 - 1e-13 in no group: accepted
#    band-edge      a cell at 0.5 - 1e-8 in no group: refused
#    below          a cell at 0.45 in no group: refused
#    pair-tie       a group of a cell at 0.45 and one at 0.5 - 1e-13: accepted
#    pair-edge      a group of a cell at 0.45 and one at 0.5 - 1e-8: refused
#    pair-halves    a group of two cells at exactly 0.5: refused
#  The preprocessor numbers the groups over the whole mesh, so the ids of a
#  file need not be 1..n. On the pair of Cut.KnownAnswer:
#    offset-ids     ids 1000, 1003, 1006, ...: the whole known-answer check
#                   passes, with the counts of the ids 1..24
#    negative-id    ids from -30: refused
#  The program: test/unit/cut_known_answer_check.f90 (MOSE_CUT_CHECK_BIN, set
#  by ctest; by hand: build/test/cut_known_answer_check).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

BIN=${MOSE_CUT_CHECK_BIN:-../../../../build/test/cut_known_answer_check}
ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M

MAKE="python3 -B $HERE/../known-answer/make_case.py"
HALF="--box 0.3125 0.6875"
NOGROUP='below 0.5 and no group'
NOPAIR='is not a pair of face neighbours of one block'
fail=0

check() {
  if [[ $1 -eq 0 ]]; then
    echo "  [ok  ] $2"
  else
    echo "  [FAIL] $2"
    fail=1
  fi
}

# leg <name> <mode: full|read> [options of make_case.py]: writes legs/<name>/INPUT, runs the program into
# legs/<name>/check.log, its exit status into legs/<name>/rc
leg() {
  local name=$1 mode=$2
  shift 2
  rm -rf "legs/$name"
  mkdir -p "legs/$name"
  ( cd "legs/$name" && $MAKE "$@" > make.log 2>&1 ) || { echo "  [FAIL] $name: make_case.py failed"; fail=1; return; }
  if [[ $mode == read ]]; then
    "$BIN" "legs/$name/INPUT" read > "legs/$name/check.log" 2>&1
  else
    "$BIN" "legs/$name/INPUT" > "legs/$name/check.log" 2>&1
  fi
  echo $? > "legs/$name/rc"
}
# passed <name>: the whole check passed
passed() {
  [[ "$(< "legs/$1/rc")" -eq 0 ]] && grep -q 'CutKnownAnswer: all checks passed' "legs/$1/check.log"
}
# accepted <name>: exit status 0, the acceptance line, no [ERROR]
accepted() {
  [[ "$(< "legs/$1/rc")" -eq 0 ]] && grep -q -F 'the cut file is accepted' "legs/$1/check.log" && \
    ! grep -q -F '[ERROR]' "legs/$1/check.log"
}
# refused <name> <text>: exit status not 0 and the [ERROR] line with the text
refused() {
  [[ "$(< "legs/$1/rc")" -ne 0 ]] && grep -F '[ERROR]' "legs/$1/check.log" | grep -q -F -- "$2"
}
# said <name>: the lines of a failed leg that matter
said() {
  grep -E 'ERROR|FAILED|accepted|no group:|forrtl|severe' "legs/$1/check.log" | head -4 | sed 's/^ */        /'
}

leg half        full $HALF
leg tie         read $HALF --scale-open 3 4 4 0.9999999999998
leg band-edge   read $HALF --scale-open 3 4 4 0.99999998
leg below       read $HALF --scale-open 3 4 4 0.9
leg pair-tie    read $HALF --scale-open 3 4 4 0.9 --scale-open 3 5 4 0.9999999999998 --pair 3 4 4 3 5 4
leg pair-edge   read $HALF --scale-open 3 4 4 0.9 --scale-open 3 5 4 0.99999998 --pair 3 4 4 3 5 4
leg pair-halves read $HALF --pair 3 4 4 3 5 4
leg offset-ids  full --group-ids 1000 3
leg negative-id read --group-ids -30 1

echo "-- cut cells open by exactly one half, in no group --"
grep -h 'no group:' legs/half/check.log | sed 's/^ */        /'
passed half && grep -q 'open fraction exactly 0.5: 24$' legs/half/check.log
st=$?
check $st "half: 24 cells at exactly 0.5 in no group accepted, the fluxes of the known-answer check exact"
[[ $st -ne 0 ]] && said half

echo "-- a cut cell in no group --"
accepted tie;                    st=$?; check $st "tie: open fraction 0.5 - 1e-13, accepted"
[[ $st -ne 0 ]] && said tie
refused band-edge "$NOGROUP";    st=$?; check $st "band-edge: open fraction 0.5 - 1e-8, refused"
[[ $st -ne 0 ]] && said band-edge
refused below "$NOGROUP";        st=$?; check $st "below: open fraction 0.45, refused"
[[ $st -ne 0 ]] && said below

echo "-- a group --"
accepted pair-tie;               st=$?; check $st "pair-tie: 0.45 with a partner at 0.5 - 1e-13, accepted"
[[ $st -ne 0 ]] && said pair-tie
refused pair-edge "$NOPAIR";     st=$?; check $st "pair-edge: 0.45 with a partner at 0.5 - 1e-8, refused"
[[ $st -ne 0 ]] && said pair-edge
refused pair-halves "$NOPAIR";   st=$?; check $st "pair-halves: two cells at exactly 0.5, refused"
[[ $st -ne 0 ]] && said pair-halves

echo "-- group ids --"
passed offset-ids && grep -q 'groups 24; pieces 384' legs/offset-ids/check.log
st=$?
check $st "offset-ids: ids 1000, 1003, ..., the whole known-answer check passes with 24 groups"
[[ $st -ne 0 ]] && said offset-ids
refused negative-id 'is negative'; st=$?; check $st "negative-id: refused"
[[ $st -ne 0 ]] && said negative-id

if [[ $fail -ne 0 ]]; then
  echo "CutFileChecks: FAILED"
  exit 1
fi
echo "CutFileChecks: all checks passed"
exit 0
