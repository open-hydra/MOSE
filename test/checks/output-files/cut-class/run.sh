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
#  The wall file: the pair B (walls common to both blocks) with no-slip walls
#  at 300 K (302) on the y and z faces of both blocks, Navier-Stokes (the table
#  of test/2D/viscous/mms), one step: OUTPUT/wall.tec holds zeros on the faces
#  of the retired cells (their records carry no flux) and the wall temperature
#  300 on every other face.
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
TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
if mkcase OUTPUT/walls B 1 symmetry bump rk3:1 "Y:equations = navier-stokes"; then
  awk 'NF == 6 && $6 == 300 && $5 >= 3 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 302
                                         print "300.0, 0.0, 0.0"; next }
       { print }' OUTPUT/walls/INPUT/bc.txt > OUTPUT/walls/INPUT/bc302.txt
  mv OUTPUT/walls/INPUT/bc302.txt OUTPUT/walls/INPUT/bc.txt
  runcase OUTPUT/walls 1 || fail=1
else
  fail=1
fi
unset TRANSPORT
if [[ $fail -eq 0 ]]; then
  python3 -B - OUTPUT/pair OUTPUT/one-block "$DECKS" OUTPUT/walls <<'EOP' || fail=1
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

# the wall file: zones B<b>F<f>, nodes then cell-centred values, i fastest
walls = sys.argv[4]
cells, _ = check_cut.read_tec(os.path.join(walls, 'OUTPUT', 'field.tec'))
dim = {}
for (b, i, j, k) in cells:
    d = dim.setdefault(b, [0, 0, 0])
    dim[b] = [max(d[0], i), max(d[1], j), max(d[2], k)]
L = open(os.path.join(walls, 'INPUT', 'cut.txt')).read().split('\n')
i0 = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
retired = {tuple(int(v) for v in l.split()[:4]) for l in L[i0 + 1:i0 + 1 + int(L[i0].split()[1])] if int(l.split()[4]) == 2}
text = open(os.path.join(walls, 'OUTPUT', 'wall.tec')).read().split('\n')
names = text[0].split('=', 1)[1].split()
nv = len(names) - 3
itw = names.index('Tw') - 3
zones, cur = [], None
for l in text[1:]:
    s = l.strip()
    if s.startswith('ZONE'):
        t = s.split('T =')[1].split(',')[0].strip()
        nd = [int(s.split('%s=' % c)[1].split(',')[0]) for c in ('I', 'J', 'K')]
        cur = [t, nd, []]
        zones.append(cur)
    elif s and cur is not None:
        cur[2].extend(float(v) for v in s.split())
nret = nother = bad = 0
for t, nd, vals in zones:
    b, f = int(t[1:t.index('F')]), int(t[t.index('F') + 1:])
    nn = nd[0] * nd[1] * nd[2]
    nc = [max(n - 1, 1) for n in nd]
    ncell = nc[0] * nc[1] * nc[2]
    v = vals[3 * nn:]
    for a in range(nc[0]):
        for c in range(nc[2] if f in (3, 4) else nc[1]):
            n = a + nc[0] * c
            if f in (3, 4):
                key = (b, a + 1, 1 if f == 3 else dim[b][1], c + 1)
            else:
                key = (b, a + 1, c + 1, 1 if f == 5 else dim[b][2])
            row = [v[q * ncell + n] for q in range(nv)]
            if key in retired:
                nret += 1
                bad += any(x != 0.0 for x in row)
            else:
                nother += 1
                bad += abs(row[itw] - 300.0) > 1e-9
verdict(nret > 0 and bad == 0, 'the walls: %d faces of retired cells hold zeros, %d other faces the wall temperature '
        '300: %d differ' % (nret, nother, bad))
sys.exit(1 if fails else 0)
EOP
fi
if [[ $fail -eq 0 ]]; then
  echo "CutClass: all checks passed"
else
  echo "CutClass: FAILED"
fi
exit $fail
