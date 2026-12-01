#!/usr/bin/env bash
#===============================================================================
#  Cut-overlap meshes: what the set-up refuses
#
#  A mesh with boundary codes 105/106 (cut-overlap) runs with its cut file
#  INPUT/cut.txt, on one grid level and one MPI process (the rank leg is the
#  test MPICutOverlapRanks), without viscous terms and without chimera (102)
#  records, and its cut file and records must agree. Anything else stops the
#  run at set-up with a non-zero exit code, its [ERROR] line and no solution.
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
#     5. code 105, Navier-Stokes (the gas of common/Air-viscous)
#                                                -> the viscous message;
#     6. the tube as it is                       -> runs (control).
#  Legs (pair):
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
#                                                   integrator at its first step.
#===============================================================================
set -uo pipefail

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
LEVELS='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: [MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is 2'
VISCOUS='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with viscous terms are not supported by this version'
NOGROUP='[ERROR] MOSE: cut.txt: cut cell (1, 3, 4, 4) has open fraction 0.4500000000 below 0.5 and no group'
VERSION='[ERROR] MOSE: cut.txt: format version 2 is not 1'
INDEX='[ERROR] MOSE: cut.txt line 6: block, cell or face index out of range'
CLOSE='h^2 above 1e-9 h^2'
DONOR106='[ERROR] MOSE: bc.txt record 1 (106): donor (2, 1, 1, 10) is not a cell of block 2 or of its first ghost layer across one face'
DONORRET='[ERROR] MOSE: cut.txt retired cell (1, 4, 4, 4): donor (2, 1, 1, 10) is not a cell of block 2 or of its first ghost layer across one face'
PARTNER='is a retired cell or a group partner (a group is named by its holder)'
CHIMERA='[ERROR] MOSE: bc.txt holds 102 (chimera) records beside 105/106 (cut-overlap) records: a phase uses one of the two (104 is allowed beside either)'
MULTIRATE='[ERROR] [MOSE-Multirate] cut-overlap: boundary code 105/106 (cut-overlap) is not supported by this version'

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
  [[ "$(< "legs/$1/rc")" -ne 0 && ! -f "legs/$1/OUTPUT/field.tec" ]] && \
    grep -F '[ERROR]' "legs/$1/run.log" | grep -q -F -- "$2"
}
# ran <tag>: exit code 0, a solution written and no [ERROR] printed
ran() {
  [[ "$(< "legs/$1/rc")" -eq 0 && -f "legs/$1/OUTPUT/field.tec" ]] && ! grep -q -F '[ERROR]' "legs/$1/run.log"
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

# ---- the tube
tube code105 105
tube code106 106
tube present 400;   : > legs/present/INPUT/cut.txt
tube levels 105;    ini legs/levels/input.ini RK3 euler $'\n[MOSE-Multigrid]\nlevels = 2'
                    sed -i 's/^time-accurate = true/time-accurate = false/' legs/levels/input.ini
tube viscous 105;   ini legs/viscous/input.ini RK3 navier-stokes
                    for f in phase.txt thermo.dat transport.dat; do ln -sf "$VISCOUS_GAS/$f" "legs/viscous/INPUT/$f"; done
tube sod 400

# ---- the pair
pair pair
pair half --box 0.3125 0.6875
pair below --box 0.3125 0.6875 --scale-open 3 4 4 0.9
pair version;       sed -i '1s/^CUT 1/CUT 2/' legs/version/INPUT/cut.txt
pair index;         awk 'f == 1 { printf "%8d%s\n", 3, substr($0, 9); f = 2; next }
                         /^CELLS/ && f == 0 { f = 1 } { print }' legs/index/INPUT/cut.txt > legs/index/cut.tmp
                    mv legs/index/cut.tmp legs/index/INPUT/cut.txt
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
pair chimera;       awk 'NR == 1 { printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, 102
                                   printf "%8d%8d\n", 1, 1
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 2, 1, 1, 1.0
                                   printf "%8d%8d%8d%8d%24.16E\n", 1, 3, 1, 1, 1.0
                                   next } { print }' legs/chimera/INPUT/bc.txt > legs/chimera/bc.tmp
                    mv legs/chimera/bc.tmp legs/chimera/INPUT/bc.txt
pair multirate;     ini legs/multirate/input.ini RK2 euler $'\n[MOSE-Multirate]\nenabled = .true.'

for d in legs/*/; do run "$(basename "$d")"; done

echo "-- tube --"
refused code105 "$MISSING";   verdict code105 $? "code 105 without cut.txt: refused, \"cut.txt is missing\""
refused code106 "$MISSING";   verdict code106 $? "code 106 without cut.txt: refused, \"cut.txt is missing\""
refused present "$PRESENT";   verdict present $? "a cut.txt without 105/106 records: refused"
refused levels "$LEVELS";     verdict levels $? "two grid levels: refused before the level-2 file is opened"
refused viscous "$VISCOUS";   verdict viscous $? "Navier-Stokes: refused"
ran sod;                      verdict sod $? "the tube without a cut-overlap record: runs"

echo "-- pair --"
ran pair;                     verdict pair $? "the pair as written: runs"
ran half;                     verdict half $? "cut cells open by exactly 0.5 in no group: run"
refused below "$NOGROUP";     verdict below $? "a cut cell open by 0.45 in no group: refused"
refused version "$VERSION";   verdict version $? "CUT 2: refused"
refused index "$INDEX";       verdict index $? "a cell of block 3: refused"
refused close "$CLOSE";       verdict close $? "a piece 1e-8 h^2 off: refused"
refused donor106 "$DONOR106"; verdict donor106 $? "a 106 donor four layers beyond H: refused"
refused donorret "$DONORRET"; verdict donorret $? "a retired donor four layers beyond H: refused"
refused retired105 "$PARTNER"; verdict retired105 $? "a 105 donor that is retired: refused"
refused partner105 "$PARTNER"; verdict partner105 $? "a 105 donor that is the partner ($PARTNERCELL) of a group: refused"
refused chimera "$CHIMERA";   verdict chimera $? "a 102 record beside the 105 records: refused"
refused multirate "$MULTIRATE"; verdict multirate $? "the multirate integrator: refused at its first step"

if [[ $fail -ne 0 ]]; then
  echo "CutOverlap: FAILED"
  exit 1
fi
echo "CutOverlap: all checks passed"
exit 0
