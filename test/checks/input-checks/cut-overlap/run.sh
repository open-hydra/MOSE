#!/usr/bin/env bash
#===============================================================================
#  Cut-overlap boundary codes
#
#  The boundary codes 105 and 106 (cut-overlap) are not read by this version
#  of MOSE. A bc.txt that holds one must stop the run at set-up with a
#  non-zero exit code, the message
#    [ERROR] MOSE: boundary code 105/106 (cut-overlap) is not supported by this version
#  and no solution, not read the lines that follow the record as records.
#  The coarse Sod shock tube of test/1D/Sod79 (one block of 100 cells), the
#  record of face 1 written with the code and the lines of a chimera record
#  (the counts of the donors of ghost layers 1 and 2, one donor line each):
#    1. code 105                         -> refused at set-up;
#    2. code 106                         -> refused at set-up;
#    3. code 105, [MOSE-Multirate] on    -> refused at set-up, before the
#                                           multirate integrator checks the
#                                           boundary types at its first step;
#    4. the tube as it is                -> runs (control).
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=./bin/MOSE
SOD=../../../1D/Sod79
COMMON=../../../common/Air
TEXT='[ERROR] MOSE: boundary code 105/106 (cut-overlap) is not supported by this version'

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

mkdir -p bin OUTPUT INPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
ln -sf "../$COMMON/phase.txt"    INPUT/phase.txt
ln -sf "../$COMMON/thermo.dat"   INPUT/thermo.dat
ln -sf "../$SOD/INPUT/ic_x1.tec" INPUT/ic.tec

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

# write_bc <code>: INPUT/bc.txt, the Sod one with its first record (face 1) written with <code>; a code other than
# 400 is followed by the counts 1 1 and one donor line per ghost layer
write_bc() {
  rm -f INPUT/bc.txt
  awk -v c="$1" 'NR == 1 && c != 400 {
                   printf "%8d%8d%8d%8d%8d%8d\n", $1, $2, $3, $4, $5, c
                   printf "%8d%8d\n", 1, 1
                   printf "%8d%8d%8d%8d%24.16E\n", 1, 1, 1, 1, 1.0
                   printf "%8d%8d%8d%8d%24.16E\n", 1, 2, 1, 1, 1.0
                   next }
                 { print }' "$SOD/INPUT/bc_x1.txt" > INPUT/bc.txt
}

# run_case <tag> <code> <multirate: true|false>
#   solver output in OUTPUT/<tag>.log, exit code in OUTPUT/<tag>.rc; final field (if any) kept as OUTPUT/<tag>.tec
run_case() {
  local tag="$1" code="$2" mr="$3"
  write_bc "$code"
  {
    printf '[MOSE-Parameters]\ntime-threshold = 0.04\n\n'
    printf '[MOSE-Physics]\nequations = euler\n\n'
    printf '[MOSE-Numerics]\ncfl = 0.5\ntime-accurate = true\ntime-scheme = %s\n' "$([[ $mr == true ]] && echo RK2 || echo RK3)"
    printf 'integration-variables = cons\nspace-reconstruction = MUSCL\n'
    printf 'flux-limiter = vanleer\nriemann-solver = HLLC\n'
    if [[ "$mr" == true ]]; then
      printf '\n[MOSE-Multirate]\nenabled = .true.\n'
    fi
  } > input.ini
  rm -f OUTPUT/field.tec "OUTPUT/$tag.tec"
  "$LOCAL" > "OUTPUT/$tag.log" 2>&1
  echo $? > "OUTPUT/$tag.rc"
  if [[ -f OUTPUT/field.tec ]]; then
    mv OUTPUT/field.tec "OUTPUT/$tag.tec"
  fi
}

# refused <tag>: a non-zero exit code, the message, no solution written
refused() {
  [[ "$(< "OUTPUT/$1.rc")" -ne 0 && ! -f "OUTPUT/$1.tec" ]] && grep -q -F -- "$TEXT" "OUTPUT/$1.log"
}
# ran <tag>: exit code 0, a solution written and no [ERROR] printed
ran() {
  [[ "$(< "OUTPUT/$1.rc")" -eq 0 && -f "OUTPUT/$1.tec" ]] && ! grep -q -F '[ERROR]' "OUTPUT/$1.log"
}
# said <tag>: the first error line of a log, under a failed check
said() {
  grep -m1 -E 'ERROR|STOP|forrtl' "OUTPUT/$1.log" | sed 's/^ */        /'
}

run_case code105     105 false
run_case code106     106 false
run_case code105-mr  105 true
run_case sod         400 false

echo "-- cut-overlap records in bc.txt: refused at set-up --"
for tag in code105 code106 code105-mr; do
  refused "$tag"
  st=$?
  check $st "$tag: exit code $(< "OUTPUT/$tag.rc"), the cut-overlap message, no solution written"
  [[ $st -ne 0 ]] && said "$tag"
done

echo "-- control --"
ran sod
st=$?
check $st "the tube without a cut-overlap record: runs"
[[ $st -ne 0 ]] && said sod

if [[ $fail -ne 0 ]]; then
  echo "CutOverlap: FAILED"
  exit 1
fi
echo "CutOverlap: all checks passed"
exit 0
