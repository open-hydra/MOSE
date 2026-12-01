#!/usr/bin/env bash
#===============================================================================
#  The class of each cell in the solution files of a cut-overlap mesh
#
#  The pair A20 of test/checks/cut-overlap/decks at level 1 (the owner
#  rotated in the cube), one step: OUTPUT/field.tec ends with the variable
#  cut_class, whose value in each cell is its class in the CELLS section of
#  cut.txt (1 a cut cell, 2 a retired cell, 0 a cell the section does not list
#  or lists with class 0, the partner of a group). The cube alone (G1, no cut
#  file), one step: its solution holds no cut_class.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
DECKS=$HERE/../../cut-overlap/decks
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
mkcase OUTPUT/pair A20 1 symmetry bump rk3:1 && runcase OUTPUT/pair 1 || fail=1
mkcase OUTPUT/one-block G1 2 symmetry vortex rk3:1 && runcase OUTPUT/one-block 1 || fail=1
if [[ $fail -eq 0 ]]; then
  python3 -B - OUTPUT/pair OUTPUT/one-block "$DECKS" <<'EOP' || fail=1
import os
import sys
sys.path.insert(0, sys.argv[3])
import check_cut
pair, one = sys.argv[1], sys.argv[2]
fails = 0

def verdict(ok, text):
    global fails
    print('  [%s] %s' % ('ok  ' if ok else 'FAIL', text))
    fails += 0 if ok else 1

cv, names = check_cut.read_tec(os.path.join(pair, 'OUTPUT', 'field.tec'))
verdict(names[-1:] == ['cut_class'], 'the pair: the last variable is cut_class (variables: %s)' % ' '.join(names))
if names[-1:] == ['cut_class']:
    L = open(os.path.join(pair, 'INPUT', 'cut.txt')).read().split('\n')
    i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
    cls = {}
    for n in range(i + 1, i + 1 + int(L[i].split()[1])):
        t = L[n].split()
        cls[tuple(int(v) for v in t[:4])] = int(t[4])
    wrong = [(k, v['cut_class'], cls.get(k, 0)) for k, v in sorted(cv.items()) if v['cut_class'] != cls.get(k, 0)]
    count = {c: sum(1 for v in cv.values() if v['cut_class'] == c) for c in (0, 1, 2)}
    verdict(not wrong, 'the pair: cut_class of the %d cells against cut.txt: %d differ%s (cells of class 0, 1, 2: '
            '%d, %d, %d)' % (len(cv), len(wrong), ', first %s written %g, cut.txt %d' % wrong[0] if wrong else '',
                             count[0], count[1], count[2]))
_, names1 = check_cut.read_tec(os.path.join(one, 'OUTPUT', 'field.tec'))
verdict('cut_class' not in names1, 'the cube alone: no cut_class (variables: %s)' % ' '.join(names1))
sys.exit(1 if fails else 0)
EOP
fi
if [[ $fail -eq 0 ]]; then
  echo "CutClass: all checks passed"
else
  echo "CutClass: FAILED"
fi
exit $fail
