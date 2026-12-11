#!/usr/bin/env bash
#===============================================================================
#  Cut-overlap meshes: what the set-up refuses
#
#  A mesh with boundary codes 105/106 (cut-overlap) runs with its cut file
#  INPUT/cut.txt, on one grid level and one MPI process (the rank leg is the
#  test MPICutOverlapRanks), without chimera (102) records, and its cut file
#  and records must agree. Anything else stops the
#  run at set-up with exit code 1, its [ERROR] line (the whole line, compared
#  as a string; computed from the files where it names a record, a cell or a
#  figure) and no solution. A leg that runs ends with exit code 0, a solution
#  without NaN or Infinity and no [ERROR] line, after the two steps of its
#  input.ini.
#  Two fixtures:
#  - the coarse Sod shock tube of test/1D/Sod79 (one block of 100 cells), its
#    record of face 1 written with the code and the lines of a chimera record
#    (the counts of the donors of ghost layers 1 and 2, one donor line each);
#  - the closed-form pair of Cut.KnownAnswer (make_case.py of
#    test/checks/cut-overlap/known-answer), one line of a file changed.
#  Legs (tube):
#     1. code 105, no cut.txt                    -> "cut.txt is missing";
#     2. code 106, no cut.txt                    -> the same;
#     3. no 105/106 record, a cut.txt            -> "cut.txt is present";
#     4. code 105, two grid levels (no bc2.txt)  -> the grid-level message;
#     6. the tube as it is                       -> runs (control).
#  Legs (pair):
#     5. the pair with Navier-Stokes (the gas of common/Air-viscous)
#                                                -> runs two steps;
#     7. the pair as written                     -> runs two steps;
#     8. the faces of H on mid-planes of the cells of G: cut cells open by
#        exactly one half and in no group        -> runs two steps;
#     9. as 8, one of them open by 0.45          -> "below 0.5 and no group";
#    10. CUT 2                                   -> the format version;
#    11. a cut cell of block 3                   -> index out of range;
#    12. a piece 1e-8 h^2 longer                 -> "does not close";
#    13. a 106 record with a donor four layers beyond H
#                                                -> the donor message (bc.txt);
#    14. a retired cell with such a donor        -> the donor message (cut.txt);
#    15. a 105 donor that is a retired cell      -> "a retired cell or a group
#                                                    partner";
#    16. a 105 donor that is a group partner     -> the same;
#    17. a 102 record in the place of a 400 one  -> the chimera message;
#    18. [MOSE-Multirate] on                     -> refused by the multirate
#                                                   integrator at its first step
#                                                   (an error stop with a text:
#                                                   its non-zero exit code is the
#                                                   compiler's);
#    19. the comment line of cut.txt (its line 2) 4000 characters long
#                                                -> runs, the solution of 7.
#  Legs (tube):
#    20. code 105, a rotating frame              -> the rotating-frame message.
#  Legs (pair):
#    21. the first piece filed under the neighbouring cell of H on the same
#        face (the cut cell's closure unchanged) -> the 105 record whose
#                                                   pieces do not make up its
#                                                   face (text computed);
#    22. a closed face between a cut cell and a retired cell given an open
#        vector (the cut cell's closure kept)   -> "listed open in FACES";
#    23. a corner cell of G made retired        -> "neither cut nor retired
#                                                   but has a face to the
#                                                   retired cell";
#    24. a closed face between a cut cell and a retired cell left out of
#        FACES (read as a whole open face)       -> the cut cell does not
#                                                   close;
#    25. the corner cell (1, 1, 1) of G retired, its face-1 record and the
#        face-2 record of the cell (8, 1, 1) a periodic pair (201)
#                                                -> "joins the retired cell";
#    26. the weight of the first 105 record's ghost layer 1 halved
#                                                -> "do not sum to 1";
#    27. the first weight of the first retired cell made negative, the
#        second raised so that the sum stays 1   -> "not in [0, 1]";
#    28. a 105 donor beyond the cells of G       -> "is not a cell of block 1";
#    29. a 105 donor in block 3                  -> "is not a cell of a block
#                                                   of the mesh";
#    30. the first 105 record written as an extrapolated face (400)
#                                                -> its first piece "is not a
#                                                   105 record".
#  Leg (the wedge D of test/checks/cut-overlap/decks at level 1, one cell
#  thick):
#    31. the cut block's wedge faces (200) written as extrapolated (400): no
#        cell across them in a least-squares stencil
#                                                -> "does not span three
#                                                   directions".
#  Legs (pair):
#    32. the first donor of the first retired cell made that retired cell
#                                                -> "is a retired cell";
#    33. a 106 record whose donors are a ghost cell of the cut block
#                                                -> "is a ghost cell of the cut
#                                                   block".
#  Legs (the plane T of test/checks/cut-overlap/decks, one cell thick,
#  t = 1e-3 h, 1e4 from the origin, written by ATLAS):
#    34. its first piece moved by 1e-10 h^2, h the cell size ATLAS scales its
#        closure stop with, sqrt(V / t) on such a mesh (ATLAS's stop at this
#        deck's round-off factor ru = 2.1e3 is 5e-10 h^2)
#                                                -> runs two steps (in
#                                                   V^(2/3) the same defect is
#                                                   1e-8: refused);
#    35. the same piece moved by 5e-9 h^2        -> "does not close:
#                                                   5.00E-09 h^2" (the figure
#                                                   in sqrt(V / t); in V^(2/3)
#                                                   it would read 5e-7).
#  Leg (the pair A20 of test/checks/cut-overlap/decks at level 1):
#    36. the first member of a group that is not cut given the volume 0 in
#        CELLS (the group's volume and centroid are built from the file's
#        figures)                                -> "is not cut and its volume
#                                                   0.00000E+00 is not the
#                                                   cell's" (1e-9 relative).
#  Leg (the pair B of test/checks/cut-overlap/decks at level 1):
#    37. the k faces of its cut block joined by 201 (face 5 of (i, j, 1) to
#        face 6 of (i, j, nk)) on the columns where neither end is retired
#                                                -> the first such record on a
#                                                   face of a cut cell that
#                                                   the cut file lists (not
#                                                   whole): "a connection
#                                                   gives both sides the
#                                                   flux through the open
#                                                   area of one side ...".
#  Leg (the pair A20 at level 1, at rest, nu~ linear: make_deck.py's linnut):
#    38. Navier-Stokes with turbulence = SA-RC (its rotation and curvature
#        terms by central differences)          -> the turbulence-model
#                                                   message, naming SA-RC.
#  Legs (pair):
#    39. space-reconstruction = first-order      -> the reconstruction message;
#    40. soot-generation = LIN on two species named C2H2 and O2 (the table of
#        common/Air under both names: the soot set-up asks for the names),
#        the two soot variables zero             -> the soot message.
#  Legs (the pair B of test/checks/cut-overlap/decks at level 1, its outer
#  faces extrapolated; expected.txt: the first record, in the order of bc.txt,
#  that the rule names):
#    41. a periodic pair (201) between the face 4 (y = 1) of the first cut cell
#        whose face 4 is whole and the face 3 of the first cell of the same k
#        plane that is neither cut, grouped nor retired and whose face 3 is
#        whole                                   -> "the cut region may not
#                                                   reach a connection";
#    42. its first record on a cut, grouped or retired cell written as a
#        coupler face (103)                      -> "boundary code 103 on a cut,
#                                                   grouped or retired cell";
#    43. the same record written as an outlet (406)
#                                                -> the same, code 406.
#  Legs (pair):
#    44. riemann-solver = exact (its energy flux takes the total enthalpy
#        with the normal speed only)             -> the Riemann solver message;
#    45. riemann-solver = LMRoe, riemann-options-Mco = 0.1 (no gate holds it
#        under the RELEASE flags)                -> the same, LMRoe.
#  The 200 faces of a 3-D mesh on the cut region (the cut block's k faces a
#  sector or a translation, the cut reaching them): no stored deck has one;
#  the unit check Cut.Connections holds the rule.
#===============================================================================
set -uo pipefail

# sed -i with GNU and BSD (macOS) sed alike: the last argument is the file
sed_i() { sed -i.bak "$@" && rm -f "${@: -1}.bak"; }

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
SOD=$HERE/../../../1D/Sod79/INPUT
COMMON=$HERE/../../../common/Air
VISCOUS_GAS=$HERE/../../../common/Air-viscous
MAKE="python3 -B $HERE/../../cut-overlap/known-answer/make_case.py"

MISSING='[ERROR] MOSE: INPUT/bc.txt holds 105/106 records but INPUT/cut.txt is missing'
PRESENT='[ERROR] MOSE: INPUT/cut.txt is present but INPUT/bc.txt holds no 105/106 record'
LEVELS='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: '\
'[MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is 2'
NOGROUP='[ERROR] MOSE: cut.txt: cut cell (1, 3, 4, 4) has open fraction 0.4500000000 below 0.5 and no group'
VERSION='[ERROR] MOSE: cut.txt: format version 2 is not 1'
DONOR106='[ERROR] MOSE: bc.txt record 1 (106): donor (2, 1, 1, 10) is not a cell of block 2 '\
'or of its first ghost layer across one face'
DONORRET='[ERROR] MOSE: cut.txt retired cell (1, 4, 4, 4): donor (2, 1, 1, 10) is not a cell of block 2 '\
'or of its first ghost layer across one face'
RETDONOR='[ERROR] MOSE: cut.txt retired cell (1, 4, 4, 4): donor (1, 4, 4, 4) is a retired cell'
GHOST106='[ERROR] MOSE: bc.txt record 1 (106): donor (1, 0, 1, 1) is a ghost cell of the cut block'
CHIMERA='[ERROR] MOSE: bc.txt holds 102 (chimera) records beside 105/106 (cut-overlap) records: '\
'a phase uses one of the two (104 is allowed beside either)'
MULTIRATE='[ERROR] [MOSE-Multirate] cut-overlap: boundary code 105/106 (cut-overlap) is not supported by this version'
ROTATING='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) in a rotating frame are not supported by this version'
TURBULENCE='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with turbulence = SA-RC are not supported by this '\
'version: a cut-overlap mesh runs the Euler equations, laminar Navier-Stokes or turbulence = SA'
FIRSTORDER='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with a first-order reconstruction are not supported '\
'by this version: a cut-overlap mesh runs space-reconstruction = MUSCL'
SOOT='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with soot-generation = LIN are not supported by this version'
EXACT='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with riemann-solver = exact are not supported by this version'
LMROE='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with riemann-solver = LMRoe are not supported by this version'

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

mkdir -p bin
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -rf legs

fail=0

# check <status> <description>: status 0 = pass
check() {
  if [[ $1 -eq 0 ]]; then
    echo "  [ok  ] $2"
  else
    echo "  [FAIL] $2"
    fail=1
  fi
}

# ini <file> <time scheme> <equations> [extra lines]: input.ini of a leg
ini() {
  {
    printf '[MOSE-Parameters]\niter-threshold = 2\nnewrun = true\n\n'
    printf '[MOSE-Physics]\nequations = %s\n\n' "$3"
    printf '[MOSE-Numerics]\ncfl = 0.5\ntime-accurate = true\ntime-scheme = %s\n' "$2"
    printf 'integration-variables = cons\nspace-reconstruction = MUSCL\n'
    printf 'flux-limiter = vanleer\nriemann-solver = HLLC\n'
    [[ $# -gt 3 ]] && printf '%s\n' "$4"
  } > "$1"
}

# tube <tag> <code>: legs/<tag>, the Sod tube with its first record (face 1) written with <code> (400: as it is)
tube() {
  local d=legs/$1
  mkdir -p "$d/INPUT" "$d/OUTPUT"
  ln -sf "$COMMON/phase.txt"  "$d/INPUT/phase.txt"
  ln -sf "$COMMON/thermo.dat" "$d/INPUT/thermo.dat"
  ln -sf "$SOD/ic_x1.tec"     "$d/INPUT/ic.tec"
  awk -v c="$2" 'NR == 1 && c != 400 {
                   printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, c
                   printf "%8d%8d\n", 1, 1
                   printf "%8d%8d%8d%8d%24.16E\n", 1, 1, 1, 1, 1.0
                   printf "%8d%8d%8d%8d%24.16E\n", 1, 2, 1, 1, 1.0
                   next }
                 { print }' "$SOD/bc_x1.txt" > "$d/INPUT/bc.txt"
  ini "$d/input.ini" RK3 euler
}

# pair <tag> [make_case.py options]: legs/<tag>, the pair of Cut.KnownAnswer
pair() {
  local d=legs/$1
  shift
  mkdir -p "$d/OUTPUT"
  ( cd "$d" && $MAKE "$@" > make.log 2>&1 ) || echo "  make_case.py failed in $d"
  ln -sf "$COMMON/phase.txt"  "$d/INPUT/phase.txt"
  ln -sf "$COMMON/thermo.dat" "$d/INPUT/thermo.dat"
  rm -f "$d/INPUT/positions.txt"
  ini "$d/input.ini" RK3 euler
}

# run <tag>: the solver in legs/<tag>: output in run.log, exit code in rc
run() {
  ( cd "legs/$1" && "$LOCAL" > run.log 2>&1; echo $? > rc )
}

# refused <tag> <text>: a non-zero exit code, the text on an [ERROR] line, no solution written
refused() {
  [[ "$(< "legs/$1/rc")" -eq 1 ]] && refused_text "$1" "$2"
}
# refused_text <tag> <text>: as refused, with any non-zero exit code
refused_text() {
  [[ "$(< "legs/$1/rc")" -ne 0 && ! -f "legs/$1/OUTPUT/field.tec" ]] && \
    grep -F '[ERROR]' "legs/$1/run.log" | sed 's/^ *//' | grep -q -x -F -- "$2"
}
# ran <tag>: exit code 0, the two steps of input.ini in the residual history, a solution without NaN or Infinity
# written and no [ERROR] printed
ran() {
  [[ "$(< "legs/$1/rc")" -eq 0 && -f "legs/$1/OUTPUT/field.tec" ]] && \
    awk 'END { exit !(NR == 2 && $1 == 2) }' "legs/$1/OUTPUT/residual-history.dat" && \
    ! grep -q -i -E 'nan|infinity' "legs/$1/OUTPUT/field.tec" && ! grep -q -F '[ERROR]' "legs/$1/run.log"
}
# said <tag>: the first error lines of a log, under a failed check
said() {
  grep -m2 -E 'ERROR|STOP|forrtl' "legs/$1/run.log" | sed 's/^ */        /'
}
# verdict <tag> <status> <description>
verdict() {
  check "$2" "$1: $3"
  [[ $2 -ne 0 ]] && said "$1"
}

# refused_as <tag>: refused, with the full text the leg wrote to legs/<tag>/expected.txt
refused_as() {
  refused "$1" "$(< "legs/$1/expected.txt")"
}

# ---- the tube
tube code105 105
tube code106 106
tube present 400;   : > legs/present/INPUT/cut.txt
tube levels 105;    ini legs/levels/input.ini RK3 euler $'\n[MOSE-Multigrid]\nlevels = 2'
                    sed_i 's/^time-accurate = true/time-accurate = false/' legs/levels/input.ini
tube sod 400
tube rotating 105;  ini legs/rotating/input.ini RK3 euler $'\n[MOSE-Rotating-Frame]\nomega = 100.0'
                    awk '{print} /^equations = euler/{print "rotational-frame = rigid-body"}' legs/rotating/input.ini \
                      > legs/rotating/input.ini.new && mv legs/rotating/input.ini.new legs/rotating/input.ini

# ---- the pair
pair pair
pair viscous;       ini legs/viscous/input.ini RK3 navier-stokes
                    for f in phase.txt thermo.dat transport.dat; do ln -sf "$VISCOUS_GAS/$f" "legs/viscous/INPUT/$f"; done
pair half --box 0.3125 0.6875
pair below --box 0.3125 0.6875 --scale-open 3 4 4 0.9
pair version;       sed_i '1s/^CUT 1/CUT 2/' legs/version/INPUT/cut.txt
pair index;         awk 'f == 1 { printf "%8d%s\n", 3, substr($0, 9); f = 2; next }
                         /^CELLS/ && f == 0 { f = 1 } { print }' legs/index/INPUT/cut.txt > legs/index/cut.tmp
                    mv legs/index/cut.tmp legs/index/INPUT/cut.txt
INDEX="[ERROR] MOSE: cut.txt line $(awk '/^CELLS/ { print NR + 1; exit }' legs/index/INPUT/cut.txt): "\
"block, cell or face index out of range ($(awk '/^CELLS/ { getline; print $1, $2, $3, $4; exit }' legs/index/INPUT/cut.txt))"
pair close;         python3 -B - legs/close/INPUT/cut.txt <<'EOP'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
i = next(n for n, l in enumerate(lines) if l.startswith('PIECES')) + 1
l = lines[i]
s = [float(l[72 + 24 * q:96 + 24 * q]) for q in range(3)]
d = max(range(3), key=lambda q: abs(s[q]))
s[d] += (1.0 if s[d] > 0 else -1.0) * 1.0e-8 / 64.0
lines[i] = l[:72] + ''.join(f'{v:24.16E}' for v in s) + l[144:]
open(p, 'w').write('\n'.join(lines))
# the cut cell of the piece, of size h = 1/8: 1e-8 h^2 off
g = [int(l[40 + 8 * q:48 + 8 * q]) for q in range(4)]
open(p.replace('INPUT/cut.txt', 'expected.txt'), 'w').write(
    '[ERROR] MOSE: cut.txt: cut cell (%d, %d, %d, %d) does not close: 1.00E-08 h^2 above 1e-9 h^2' % tuple(g))
EOP
pair donor106;      awk 'NR == 1 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 106
                                   printf "%8d%8d\n", 1, 1
                                   printf "%8d%8d%8d%8d%24.16E\n", 2, 1, 1, 10, 1.0
                                   printf "%8d%8d%8d%8d%24.16E\n", 2, 1, 1, 10, 1.0
                                   next } { print }' legs/donor106/INPUT/bc.txt > legs/donor106/bc.tmp
                    mv legs/donor106/bc.tmp legs/donor106/INPUT/bc.txt
pair donorret;      awk 'f == 2 { printf "%8d%8d%8d%8d%s\n", 2, 1, 1, 10, substr($0, 33); f = 3; next }
                         f == 1 { f = 2 } /^RETIRED/ && f == 0 { f = 1 } { print }' \
                      legs/donorret/INPUT/cut.txt > legs/donorret/cut.tmp
                    mv legs/donorret/cut.tmp legs/donorret/INPUT/cut.txt
pair retdonor;      awk 'f == 2 { printf "%8d%8d%8d%8d%s\n", 1, 4, 4, 4, substr($0, 33); f = 3; next }
                         f == 1 { f = 2 } /^RETIRED/ && f == 0 { f = 1 } { print }' \
                      legs/retdonor/INPUT/cut.txt > legs/retdonor/cut.tmp
                    mv legs/retdonor/cut.tmp legs/retdonor/INPUT/cut.txt
pair ghost106;      awk 'NR == 1 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 106
                                   printf "%8d%8d\n", 1, 1
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 0, 1, 1, 1.0
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 0, 1, 1, 1.0
                                   next } { print }' legs/ghost106/INPUT/bc.txt > legs/ghost106/bc.tmp
                    mv legs/ghost106/bc.tmp legs/ghost106/INPUT/bc.txt
# a5 <tag> <b i j k>: the first donor line of the first 105 record of the pair's bc.txt names that cell
a5() {
  awk -v c="$2" 'BEGIN { split(c, q, " ") }
                 f == 2 { printf "%8d%8d%8d%8d%s\n", q[1], q[2], q[3], q[4], substr($0, 33); f = 3; next }
                 f == 1 { f = 2 } NF == 6 && $6 == 105 && f == 0 { f = 1 } { print }' \
    "legs/$1/INPUT/bc.txt" > "legs/$1/bc.tmp"
  mv "legs/$1/bc.tmp" "legs/$1/INPUT/bc.txt"
}
pair retired105;    a5 retired105 "1 4 4 4"
pair partner105
# the partner of the first group of cut.txt: its second member in the file (the holder, the lowest (k, j, i), is first)
PARTNERCELL=$(awk '/^CELLS/ { f = 1; next } /^FACES/ { f = 0 } f && $6 != 0 { if ($6 in seen) { print $1, $2, $3, $4; exit }
                   seen[$6] = 1 }' legs/partner105/INPUT/cut.txt)
a5 partner105 "$PARTNERCELL"
# donor <tag> <b i j k> <the end of the text>: the expected text of an a5 leg
donor() {
  echo "[ERROR] MOSE: bc.txt record $(first105 "$1") (105): donor ($(echo $2 | sed 's/ /, /g')) $3" > "legs/$1/expected.txt"
}
pair donorblock;    a5 donorblock "1 9 1 1"
pair donormesh;     a5 donormesh "3 1 1 1"
pair pieceoff;      python3 -B - legs/pieceoff <<'EOP'
import sys
d = sys.argv[1]
# the first 105 record written as an extrapolated face (400), its donor lines dropped
B = open(d + '/INPUT/bc.txt').read().split('\n')
n = next(q for q, l in enumerate(B) if len(l.split()) == 6 and l.split()[5] == '105')
h = [int(v) for v in B[n].split()[:5]]
c = [int(v) for v in B[n + 1].split()[:2]]
B[n:n + 2 + c[0] + c[1]] = ['%8d%8d%8d%8d%8d%8d' % (tuple(h) + (400,))]
open(d + '/INPUT/bc.txt', 'w').write('\n'.join(B))
# the first piece on that face of H
L = open(d + '/INPUT/cut.txt').read().split('\n')
i = next(q for q, l in enumerate(L) if l.startswith('PIECES')) + 1
p = next(q for q in range(i, len(L)) if [int(v) for v in L[q].split()[:5]] == h) - i + 1
open(d + '/expected.txt', 'w').write('[ERROR] MOSE: cut.txt: piece %d lies on face %d of cell (%d, %d, %d, %d), which is not '
                                     'a 105 record of bc.txt' % (p, h[4], h[0], h[1], h[2], h[3]))
EOP
pair chimera;       awk 'NR == 1 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 102
                                   printf "%8d%8d\n", 1, 1
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 2, 1, 1, 1.0
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 3, 1, 1, 1.0
                                   next } { print }' legs/chimera/INPUT/bc.txt > legs/chimera/bc.tmp
                    mv legs/chimera/bc.tmp legs/chimera/INPUT/bc.txt
pair multirate;     ini legs/multirate/input.ini RK2 euler $'\n[MOSE-Multirate]\nenabled = .true.'
# retired <tag> <change>: legs/<tag>, the pair with one change at a face of a retired cell (expected text written)
retired() {
  pair "$1"
  python3 -B - "legs/$1" "$2" <<'EOP'
import sys
d, change = sys.argv[1], sys.argv[2]
L = open(d + '/INPUT/cut.txt').read().split('\n')
sec = {name: next(n for n, l in enumerate(L) if l.startswith(name)) for name in ('CELLS', 'FACES', 'PIECES', 'RETIRED')}
cls = {}
for n in range(sec['CELLS'] + 1, sec['FACES']):
    t = L[n].split()
    cls[tuple(int(v) for v in t[1:4])] = int(t[4])
def cell(c):
    return '(1, %d, %d, %d)' % c
# the first closed face, in the file's order, between a cut cell and a retired cell
for n in range(sec['FACES'] + 1, sec['PIECES']):
    t = L[n].split()
    dd, idx = int(t[1]), [int(v) for v in t[2:5]]
    lo, hi = list(idx), list(idx)
    hi[dd - 1] += 1
    lo, hi = tuple(lo), tuple(hi)
    if {cls.get(lo, 0), cls.get(hi, 0)} == {1, 2}:
        break
cut, ret = (lo, hi) if cls[lo] == 1 else (hi, lo)
text = '[ERROR] MOSE: cut.txt: the face between cell %s and the retired cell %s ' % (cell(cut), cell(ret))
if change == 'open':
    # an open vector along the face's axis (outward from the cut cell), the same vector added to a piece of the cut
    # cell: its closure holds
    out = 1.0 if cut == lo else -1.0
    S = [0.0, 0.0, 0.0]
    S[dd - 1] = 1.0e-3 / 64.0 * out
    l = L[n]
    L[n] = l[:40] + ''.join('%24.16E' % v for v in S) + l[112:]
    for m in range(sec['PIECES'] + 1, sec['RETIRED']):
        t = L[m].split()
        if tuple(int(v) for v in t[6:9]) == cut:
            P = [float(L[m][72 + 24 * q:96 + 24 * q]) + out * S[q] for q in range(3)]
            L[m] = L[m][:72] + ''.join('%24.16E' % v for v in P) + L[m][144:]
            break
    text += 'is listed open in FACES: a face of a retired cell is closed'
elif change == 'unlisted':
    del L[n]
    L[sec['FACES']] = 'FACES %8d' % (int(L[sec['FACES']].split()[1]) - 1)
    text = '[ERROR] MOSE: cut.txt: cut cell %s does not close: 1.00E+00 h^2 above 1e-9 h^2' % cell(cut)
else:
    # the corner cell (1, 1, 1) of G retired, first in CELLS and in RETIRED, one donor in H
    L.insert(sec['CELLS'] + 1, '%8d%8d%8d%8d%8d%8d%24.16E%24.16E%24.16E%24.16E'
             % (1, 1, 1, 1, 2, 0, 0.0, 0.0625, 0.0625, 0.0625))
    L[sec['CELLS']] = 'CELLS %8d' % (int(L[sec['CELLS']].split()[1]) + 1)
    r = next(n for n, l in enumerate(L) if l.startswith('RETIRED'))
    L[r] = 'RETIRED %8d' % (int(L[r].split()[1]) + 1)
    L[r + 1:r + 1] = ['%8d%8d%8d%8d%8d' % (1, 1, 1, 1, 1), '%8d%8d%8d%8d%24.16E' % (2, 1, 1, 1, 1.0)]
    text = ('[ERROR] MOSE: cut.txt: cell (1, 2, 1, 1) is neither cut nor retired but has a face to the retired cell '
            '(1, 1, 1, 1) (an internal wall: the cut misses it)')
open(d + '/INPUT/cut.txt', 'w').write('\n'.join(L))
open(d + '/expected.txt', 'w').write(text)
EOP
}
retired listedopen open
retired hole hole
retired unlisted unlisted
retired connection hole
awk 'NR == 1 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 201
               printf "%8d%8d%8d%8d%8d%8d%8d%8d%8d\n", 1, 8, 1, 1, 2, 1, 0, 0, 1; next }
     NF == 6 && $1 == 1 && $2 == 8 && $3 == 1 && $4 == 1 && $5 == 2 {
               printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 201
               printf "%8d%8d%8d%8d%8d%8d%8d%8d%8d\n", 1, 1, 1, 1, 1, 1, 0, 0, 1; next } { print }' \
  legs/connection/INPUT/bc.txt > legs/connection/bc.tmp
mv legs/connection/bc.tmp legs/connection/INPUT/bc.txt
echo '[ERROR] MOSE: bc.txt record 1 (201) joins the retired cell (1, 1, 1, 1): the faces of a connection lie outside the owner' \
  > legs/connection/expected.txt
# first105 <tag>: the number of the first 105 record of the leg's bc.txt (a record's head is the line of six fields)
first105() {
  awk 'NF == 6 { n++ } NF == 6 && $6 == 105 { print n; exit }' "legs/$1/INPUT/bc.txt"
}
# the wedge one cell thick, the 200 faces of the cut block written as 400; the first least-squares cell of G (the
# lowest (k, j, i): its first band cell, regions.txt) stops it
( DECKS=$HERE/../../cut-overlap/decks; source "$DECKS/cases.sh"
  mkcase "$HERE/legs/flatwedge" D 1 extrapolation uniform res ) > /dev/null
awk 'NF == 6 && $1 == 1 && $6 == 200 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 400; next } { print }' \
  legs/flatwedge/INPUT/bc.txt > legs/flatwedge/bc.tmp
mv legs/flatwedge/bc.tmp legs/flatwedge/INPUT/bc.txt
ini legs/flatwedge/input.ini RK3 euler
echo '[ERROR] MOSE: cut-overlap: the least-squares stencil of cell (1, 6, 2, 1) does not span three directions' \
  > legs/flatwedge/expected.txt
# the first member of a group that is not cut (class 0, group not 0), its volume 0 in CELLS (A20 at level 1)
( DECKS=$HERE/../../cut-overlap/decks; source "$DECKS/cases.sh"
  mkcase "$HERE/legs/partnervol" A20 1 extrapolation uniform res ) > /dev/null
ini legs/partnervol/input.ini RK3 euler
python3 - legs/partnervol <<'EOP'
import sys
d = sys.argv[1]
p = d + '/INPUT/cut.txt'
lines = open(p).read().split('\n')
i = next(n for n, l in enumerate(lines) if l.startswith('CELLS')) + 1
n = next(n for n in range(i, len(lines)) if lines[n].split()[4] == '0' and lines[n].split()[5] != '0')
t = lines[n].split()
v = float(t[6])
t[6] = '%.16E' % 0.0
lines[n] = ' '.join(t)
open(p, 'w').write('\n'.join(lines))
open(d + '/expected.txt', 'w').write(
    "[ERROR] MOSE: cut.txt: cell (%s) of group %s is not cut and its volume 0.00000E+00 is not the cell's, %.5E "
    "(tolerance 1e-9 relative)\n" % (', '.join(t[:4]), t[5], v))
EOP
# the k faces of B's cut block (block 2) joined by 201 where neither end is retired; expected.txt: the first record (in
# the order of bc.txt) on a face that the cut file lists, its own side first
( DECKS=$HERE/../../cut-overlap/decks; source "$DECKS/cases.sh"
  mkcase "$HERE/legs/listed" B 1 extrapolation uniform res ) > /dev/null
ini legs/listed/input.ini RK3 euler
python3 - legs/listed <<'EOP'
import sys
d = sys.argv[1]
zones = [l for l in open(d + '/INPUT/ic.tec') if l.lstrip().startswith('ZONE')]
nk = int(zones[1].split('K=')[1].split(',')[0]) - 1
L = open(d + '/INPUT/cut.txt').read().split('\n')
i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
ret = {tuple(int(v) for v in L[n].split()[:4]) for n in range(i + 1, i + 1 + int(L[i].split()[1])) if L[n].split()[4] == '2'}
i = next(n for n, l in enumerate(L) if l.startswith('FACES'))
faces = {tuple(int(v) for v in L[n].split()[:5]) for n in range(i + 1, i + 1 + int(L[i].split()[1]))}
out, r, text = [], 0, None
for l in open(d + '/INPUT/bc.txt').read().split('\n'):
    t = l.split()
    out.append(l)
    if len(t) != 6:
        continue
    r += 1
    b, ci, cj, ck, f, code = (int(v) for v in t)
    if b != 2 or f not in (5, 6) or code != 400 or (2, ci, cj, 1) in ret or (2, ci, cj, nk) in ret:
        continue
    out[-1] = '%8d%8d%8d%8d%8d%8d' % (b, ci, cj, ck, f, 201)
    out.append('%8d%8d%8d%8d%8d%8d%8d%8d%8d' % (2, ci, cj, nk + 1 - ck, 11 - f, 1, 0, 0, 1))
    for (k, ff) in ((ck, f), (nk + 1 - ck, 11 - f)):
        if text is None and (2, 3, ci, cj, k - 1 if ff == 5 else k) in faces:
            text = ('[ERROR] MOSE: bc.txt record %d (201) lies on face %d of the cut cell (2, %d, %d, %d), which the cut '
                    'file lists (FACES): a connection gives both sides the flux through the open area of one '
                    'side, from index stencils that read values at open centroids') % (r, ff, ci, cj, k)
open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
open(d + '/expected.txt', 'w').write((text or 'no record on a listed face') + '\n')
EOP
# the plane one cell thick, its first piece moved along its largest component by 1e-10 h^2 (thin) and by 5e-9 h^2
# (thinref; expected.txt: the line naming its cut cell) (h = 1/12, the side of the square cells of G: sqrt(V / t))
for t in thin:1.0e-10 thinref:5.0e-9; do
  ( DECKS=$HERE/../../cut-overlap/decks; source "$DECKS/cases.sh"
    mkcase "$HERE/legs/${t%%:*}" T 1 extrapolation uniform res ) > /dev/null
  ini legs/${t%%:*}/input.ini RK3 euler
  python3 - legs/${t%%:*} ${t#*:} <<'EOP'
import sys
d, eps = sys.argv[1], float(sys.argv[2])
p = d + '/INPUT/cut.txt'
lines = open(p).read().split('\n')
i = next(n for n, l in enumerate(lines) if l.startswith('PIECES')) + 1
l = lines[i]
s = [float(l[72 + 24 * q:96 + 24 * q]) for q in range(3)]
q = max(range(3), key=lambda q: abs(s[q]))
s[q] += (1.0 if s[q] > 0 else -1.0) * eps / 144.0
lines[i] = l[:72] + ''.join(f'{v:24.16E}' for v in s) + l[144:]
open(p, 'w').write('\n'.join(lines))
g = ', '.join(l.split()[5:9])
open(d + '/expected.txt', 'w').write(
    '[ERROR] MOSE: cut.txt: cut cell (%s) does not close: %.2E h^2 above 1e-9 h^2\n' % (g, eps))
EOP
done
pair weights105
awk 'f == 2 { printf "%s%24.16E\n", substr($0, 1, 32), 0.5; f = 3; next }
     f == 1 { f = 2 } NF == 6 && $6 == 105 && f == 0 { f = 1 } { print }' legs/weights105/INPUT/bc.txt > legs/weights105/bc.tmp
mv legs/weights105/bc.tmp legs/weights105/INPUT/bc.txt
echo "[ERROR] MOSE: bc.txt record $(first105 weights105) (105): the weights of ghost layer 1 do not sum to 1: "\
"sum - 1 = -5.00E-01 (tolerance 1e-12)" \
  > legs/weights105/expected.txt
pair weightsret;    python3 -B - legs/weightsret <<'EOP'
import sys
d = sys.argv[1]
L = open(d + '/INPUT/cut.txt').read().split('\n')
r = next(n for n, l in enumerate(L) if l.startswith('RETIRED')) + 1
c = [int(v) for v in L[r].split()[:4]]
w1, w2 = float(L[r + 1].split()[4]), float(L[r + 2].split()[4])
L[r + 1] = L[r + 1][:32] + '%24.16E' % -w1
L[r + 2] = L[r + 2][:32] + '%24.16E' % (w2 + 2.0 * w1)
open(d + '/INPUT/cut.txt', 'w').write('\n'.join(L))
open(d + '/expected.txt', 'w').write('[ERROR] MOSE: cut.txt retired cell (%d, %d, %d, %d): weight 1 is %.2E, not in [0, 1]'
                                     % (c[0], c[1], c[2], c[3], -w1))
EOP
pair ownerpiece;    python3 -B - legs/ownerpiece <<'EOP'
import sys
d = sys.argv[1]
cut = open(d + '/INPUT/cut.txt').read().split('\n')
i = next(n for n, l in enumerate(cut) if l.startswith('PIECES')) + 1
l = cut[i]
h = [int(l[8 * q:8 * q + 8]) for q in range(5)]
S = [float(l[72 + 24 * q:96 + 24 * q]) for q in range(3)]
# the neighbour along the first direction of the plane of the face that stays in H (5 cells per side)
e = 1 if (h[4] + 1) // 2 != 1 else 2
new = list(h)
new[e] = h[e] + 1 if h[e] < 5 else h[e] - 1
cut[i] = ''.join('%8d' % v for v in new) + l[40:]
open(d + '/INPUT/cut.txt', 'w').write('\n'.join(cut))
# the 105 records of the two cells: the first in the file is named
rec, n, lines, at = 0, 0, open(d + '/INPUT/bc.txt').read().split('\n'), {}
while n < len(lines):
    t = lines[n].split()
    n += 1
    if len(t) != 6:
        continue
    rec += 1
    if t[5] == '105':
        at[tuple(int(v) for v in t[:5])] = rec
        c = lines[n].split()
        n += 1 + int(c[0]) + int(c[1])
first = min((at[tuple(h)], h), (at[tuple(new)], new))
x = sum(v * v for v in S) ** 0.5 / 0.08 ** 2
open(d + '/expected.txt', 'w').write(
    '[ERROR] MOSE: cut.txt: the pieces of 105 record %d (cell (%d, %d, %d, %d), face %d) do not make up its face: '
    '%.2E h^2 above 1e-9 h^2' % (first[0], first[1][0], first[1][1], first[1][2], first[1][3], first[1][4], x))
EOP
# Spalart-Allmaras with its rotation and curvature correction on A20 at level 1 (nu~ linear), the transport table of the
# turbulence closure of Cut.FreeStream
( DECKS=$HERE/../../cut-overlap/decks; TRANSPORT=$HERE/../../../2D/viscous/mms/INPUT/transport.dat
  source "$DECKS/cases.sh"
  mkcase "$HERE/legs/samodel" A20 1 extrapolation linnut res "Y:equations = navier-stokes;Y:turbulence = SA-RC" ) \
  > /dev/null
pair comment;       python3 -B - legs/comment/INPUT/cut.txt <<'EOP'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
lines[1] = '# ' + ', '.join('word %03d = %d' % (n, n) for n in range(300))[:3998]
open(p, 'w').write('\n'.join(lines))
EOP
pair firstorder;    sed_i 's/^space-reconstruction = MUSCL/space-reconstruction = first-order/' legs/firstorder/input.ini
pair exact;         sed_i 's/^riemann-solver = HLLC/riemann-solver = exact/' legs/exact/input.ini
pair lmroe;         awk '/^riemann-solver = HLLC/{print "riemann-solver = LMRoe"; print "riemann-options-Mco = 0.1"; next} {print}' \
                      legs/lmroe/input.ini > legs/lmroe/input.ini.new && mv legs/lmroe/input.ini.new legs/lmroe/input.ini
pair soot;          awk '{print} /^equations = euler/{print "soot-generation = LIN"}' legs/soot/input.ini \
                      > legs/soot/input.ini.new && mv legs/soot/input.ini.new legs/soot/input.ini
                    rm -f legs/soot/INPUT/phase.txt legs/soot/INPUT/thermo.dat
                    python3 -B - legs/soot "$COMMON" <<'EOP'
import sys
d, air = sys.argv[1], sys.argv[2]
names = ('C2H2', 'O2')
mw = open(air + '/phase.txt').read().split('\n')[1].split()[1]
open(d + '/INPUT/phase.txt', 'w').write('ideal-gas phase\n' + ''.join('%s %s\n' % (n, mw) for n in names))
T = open(air + '/thermo.dat').read().split('\n')
z = next(n for n, l in enumerate(T) if l.startswith('ZONE'))
rows = [l for l in T[z + 1:] if l.strip()]
out = T[:z]
for n in names:
    out += ['ZONE T="%s"' % n] + rows
open(d + '/INPUT/thermo.dat', 'w').write('\n'.join(out) + '\n')
# the pair's state split equally between the two species, the soot variables (rho*Yp, rho*Np) zero
L = open(d + '/INPUT/ic.tec').read().split('\n')
out = [L[0].replace('"rho1"', '"rho1" "rho2"').replace('"p"', '"p" "rho*Yp" "rho*Np"')]
n = 1
while n < len(L):
    l = L[n]
    if not l.lstrip().startswith('ZONE'):
        n += 1
        continue
    out.append(l.replace('[4-8]=CELLCENTERED', '[4-11]=CELLCENTERED'))
    ni, nj, nk = (int(l.split(c + '=')[1].split(',')[0]) for c in ('I', 'J', 'K'))
    nn, nc = ni * nj * nk, (ni - 1) * (nj - 1) * (nk - 1)
    v = L[n + 1:n + 1 + 3 * nn + 5 * nc]
    rho = [0.5 * float(x) for x in v[3 * nn:3 * nn + nc]]
    out += v[:3 * nn] + [' %.17E' % x for x in rho] * 2 + v[3 * nn + nc:] + [' %.17E' % 0.0] * (2 * nc)
    n += 1 + 3 * nn + 5 * nc
open(d + '/INPUT/ic.tec', 'w').write('\n'.join(out) + '\n')
EOP
# region <tag> <rule>: legs/<tag>, B at level 1 with its outer faces extrapolated, one change of bc.txt (expected.txt:
# the record the rule names first, in the order of bc.txt)
region() {
  ( DECKS=$HERE/../../cut-overlap/decks; source "$DECKS/cases.sh"
    mkcase "$HERE/legs/$1" B 1 extrapolation uniform res ) > /dev/null
  ini "legs/$1/input.ini" RK3 euler
  python3 -B - "legs/$1" "$2" <<'EOP'
import sys
d, rule = sys.argv[1], sys.argv[2]
zones = [l for l in open(d + '/INPUT/ic.tec') if l.lstrip().startswith('ZONE')]
ni, nj, nk = (int(zones[1].split(x + '=')[1].split(',')[0]) - 1 for x in ('I', 'J', 'K'))
L = open(d + '/INPUT/cut.txt').read().split('\n')
i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
cls = {}
for n in range(i + 1, i + 1 + int(L[i].split()[1])):
    t = L[n].split()
    cls[tuple(int(v) for v in t[:4])] = (int(t[4]), int(t[5]))
i = next(n for n, l in enumerate(L) if l.startswith('FACES'))
faces = {tuple(int(v) for v in L[n].split()[:5]) for n in range(i + 1, i + 1 + int(L[i].split()[1]))}
def region(c):
    k, g = cls.get(c, (0, 0))
    return {1: 'cut', 2: 'retired'}.get(k, 'grouped' if g != 0 else '')
def listed(c, f):
    dd = (f + 1) // 2
    fi = list(c[1:])
    if f % 2 == 1:
        fi[dd - 1] -= 1
    return (c[0], dd) + tuple(fi) in faces
def cell(c):
    return '(%d, %d, %d, %d)' % c
B = open(d + '/INPUT/bc.txt').read().split('\n')
heads = [(n, tuple(int(v) for v in l.split())) for n, l in enumerate(B) if len(l.split()) == 6]
pre = '[ERROR] MOSE: bc.txt record %d '
text, change = None, {}
if rule == 'cutconn':
    at = {h[:5]: (r, n) for r, (n, h) in enumerate(heads, 1) if h[5] == 400}
    a = next(h[:4] for _, h in heads if h[:5] in at and h[4] == 4 and region(h[:4]) == 'cut' and not listed(h[:4], 4))
    s = next((2, ci, 1, a[3]) for ci in range(1, ni + 1) if (2, ci, 1, a[3], 3) in at and
             region((2, ci, 1, a[3])) == '' and not listed((2, ci, 1, a[3]), 3))
    e = (a, 4), (s, 3)
    for (c, f), (o, fo) in (e, e[::-1]):
        change[at[c + (f,)][1]] = ['%8d%8d%8d%8d%8d%8d' % (c + (f, 201)),
                                   '%8d%8d%8d%8d%8d%8d%8d%8d%8d' % (o + (fo, 1, 0, 0, 1))]
    r = min(at[a + (4,)][0], at[s + (3,)][0])
    text = (pre + '(201) joins the cut cell %s: the cut region may not reach a connection of the cut block') % (
        r, cell(a))
else:
    code, extra = {'coupler': (103, None), 'inflow': (406, '  1.0000000000000000E+05,  1.0000000000000000E+00,')}[rule]
    r, (n, h) = next((r, nh) for r, nh in enumerate(heads, 1) if nh[1][5] in (300, 400) and region(nh[1][:4]))
    c = h[:4]
    change[n] = ['%8d%8d%8d%8d%8d%8d' % (h[:5] + (code,))]
    change[n].append(extra if extra else '%8d%8d%8d%8d%8d%8d%8d%8d%8d' % (h[:5] + (1, 0, 0, 1)))
    text = (pre + '(%d) lies on the %s cell %s: boundary code %d on a cut, grouped or retired cell is not supported '
            'by this version') % (r, code, region(c), cell(c), code)
out = []
for n, l in enumerate(B):
    out.extend(change.get(n, [l]))
open(d + '/INPUT/bc.txt', 'w').write('\n'.join(out))
open(d + '/expected.txt', 'w').write((text or 'no record the rule names') + '\n')
EOP
}
region cutconn cutconn
region coupler coupler
region inflow inflow

for d in legs/*/; do run "$(basename "$d")"; done

echo "-- tube --"
refused code105 "$MISSING";   verdict code105 $? "code 105 without cut.txt: refused, \"cut.txt is missing\""
refused code106 "$MISSING";   verdict code106 $? "code 106 without cut.txt: refused, \"cut.txt is missing\""
refused present "$PRESENT";   verdict present $? "a cut.txt without 105/106 records: refused"
refused levels "$LEVELS";     verdict levels $? "two grid levels: refused before the level-2 file is opened"
ran sod;                      verdict sod $? "the tube without a cut-overlap record: runs"

echo "-- pair --"
ran pair;                     verdict pair $? "the pair as written: runs two steps"
ran viscous;                  verdict viscous $? "the pair with Navier-Stokes: runs two steps"
ran half;                     verdict half $? "cut cells open by exactly 0.5 in no group: run two steps"
refused below "$NOGROUP";     verdict below $? "a cut cell open by 0.45 in no group: refused"
refused version "$VERSION";   verdict version $? "CUT 2: refused"
refused index "$INDEX";       verdict index $? "a cell of block 3: refused"
refused_as close;             verdict close $? "a piece 1e-8 h^2 off: refused ($(< legs/close/expected.txt))"
refused donor106 "$DONOR106"; verdict donor106 $? "a 106 donor four layers beyond H: refused"
refused donorret "$DONORRET"; verdict donorret $? "a retired donor four layers beyond H: refused"
refused retdonor "$RETDONOR"; verdict retdonor $? "a retired cell's donor that is a retired cell: refused"
refused ghost106 "$GHOST106"; verdict ghost106 $? "a 106 donor in the ghost layer of the cut block: refused"
donor retired105 "1 4 4 4" "is a retired cell or a group partner (a group is named by its holder)"
donor partner105 "$PARTNERCELL" "is a retired cell or a group partner (a group is named by its holder)"
donor donorblock "1 9 1 1" "is not a cell of block 1"
donor donormesh "3 1 1 1" "is not a cell of a block of the mesh"
refused_as retired105;        verdict retired105 $? "a 105 donor that is retired: refused"
refused_as partner105;        verdict partner105 $? "a 105 donor that is the partner ($PARTNERCELL) of a group: refused"
refused_as donorblock;        verdict donorblock $? "a 105 donor beyond the cells of G: refused"
refused_as donormesh;         verdict donormesh $? "a 105 donor in block 3: refused"
refused_as pieceoff;          verdict pieceoff $? \
  "a piece on a face of H that is not a 105 record: refused ($(< legs/pieceoff/expected.txt))"
refused chimera "$CHIMERA";   verdict chimera $? "a 102 record beside the 105 records: refused"
refused_text multirate "$MULTIRATE"; verdict multirate $? "the multirate integrator: refused at its first step"
refused rotating "$ROTATING"; verdict rotating $? "a rotating frame: refused"
refused_as ownerpiece;        verdict ownerpiece $? \
  "a piece under the neighbouring cell of H: refused ($(< legs/ownerpiece/expected.txt))"
refused_as listedopen;        verdict listedopen $? "an open face of a retired cell: refused ($(< legs/listedopen/expected.txt))"
refused_as hole;              verdict hole $? "an active cell beside a retired one: refused ($(< legs/hole/expected.txt))"
refused_as unlisted;          verdict unlisted $? \
  "a closed face of a retired cell left out of FACES: refused ($(< legs/unlisted/expected.txt))"
refused_as connection;        verdict connection $? "a periodic record on a retired cell: refused"
refused_as weights105;        verdict weights105 $? "a 105 ghost layer whose weights sum to 0.5: refused"
refused_as weightsret;        verdict weightsret $? \
  "a negative weight of a retired cell: refused ($(< legs/weightsret/expected.txt))"
refused_as flatwedge;         verdict flatwedge $? \
  "a wedge one cell thick without its 200 faces: refused ($(< legs/flatwedge/expected.txt))"
ran thin;                     verdict thin $? "a plane one cell thick with a closure of 1e-10 h^2 in ATLAS's scale: runs"
refused_as thinref;           verdict thinref $? \
  "the same plane with a closure of 5e-9 h^2: refused ($(< legs/thinref/expected.txt))"
refused_as partnervol;        verdict partnervol $? \
  "a group's member that is not cut with the volume 0: refused ($(< legs/partnervol/expected.txt))"
refused_as listed;            verdict listed $? \
  "a 201 face of a cut cell that the cut file lists: refused ($(< legs/listed/expected.txt))"
refused samodel "$TURBULENCE"; verdict samodel $? "turbulence = SA-RC: refused"
refused firstorder "$FIRSTORDER"; verdict firstorder $? "space-reconstruction = first-order: refused"
refused soot "$SOOT";         verdict soot $? "soot-generation = LIN: refused"
refused exact "$EXACT";       verdict exact $? "riemann-solver = exact: refused"
refused lmroe "$LMROE";       verdict lmroe $? "riemann-solver = LMRoe: refused"
refused_as cutconn;           verdict cutconn $? \
  "a 201 face of a cut cell, whole: refused ($(< legs/cutconn/expected.txt))"
refused_as coupler;           verdict coupler $? \
  "a coupler face on the cut region: refused ($(< legs/coupler/expected.txt))"
refused_as inflow;            verdict inflow $? \
  "an outlet face on the cut region: refused ($(< legs/inflow/expected.txt))"
ran comment && cmp -s legs/pair/OUTPUT/field.tec legs/comment/OUTPUT/field.tec
                              verdict comment $? "a comment line of 4000 characters: runs, the solution of the pair"

if [[ $fail -ne 0 ]]; then
  echo "CutOverlap: FAILED"
  exit 1
fi
echo "CutOverlap: all checks passed"
exit 0
