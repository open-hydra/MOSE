#!/usr/bin/env bash
#===============================================================================
#  A cut-overlap mesh on two MPI ranks
#
#  Boundary codes 105/106 (cut-overlap) run on one MPI process: a piece joins
#  two blocks, and no routine writes the residuals of two blocks of two ranks.
#  The closed-form pair of Cut.KnownAnswer (two blocks, make_case.py of
#  test/checks/cut-overlap/known-answer) on 2 ranks must end within 60 s with
#  exit code 1 and the message
#    [ERROR] MOSE: boundary codes 105/106 (cut-overlap) run on one MPI process: this run has 2
#  and no solution. The other refusals of a cut-overlap mesh: the test
#  InputChecks.CutOverlap.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../bin/MOSE
LOCAL=./bin/MOSE
COMMON=$HERE/../../common/Air
MPIEXEC=${MOSE_MPIEXEC:-mpiexec}
NPFLAG=${MOSE_MPIEXEC_NUMPROC_FLAG:--n}
TEXT='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) run on one MPI process: this run has 2'

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

mkdir -p bin OUTPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -rf INPUT OUTPUT/*
python3 -B ../../checks/cut-overlap/known-answer/make_case.py > OUTPUT/make.log 2>&1 || { echo "make_case.py failed"; exit 1; }
rm -f INPUT/positions.txt
ln -sf "$COMMON/phase.txt"  INPUT/phase.txt
ln -sf "$COMMON/thermo.dat" INPUT/thermo.dat
cat > input.ini <<EOI
[MOSE-Parameters]
iter-threshold = 2
newrun = true

[MOSE-Physics]
equations = euler

[MOSE-Numerics]
cfl = 0.5
time-accurate = true
time-scheme = RK3
integration-variables = cons
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC
EOI

# limit <s> <command>: timeout(1) of GNU coreutils; macOS has it as gtimeout (Homebrew) or not at all, then perl's
# alarm (no second signal)
limit() {
  if command -v timeout > /dev/null 2>&1; then timeout -k 10 "$@"
  elif command -v gtimeout > /dev/null 2>&1; then gtimeout -k 10 "$@"
  else perl -e 'alarm shift; exec @ARGV or die "exec: $!\n"' "$@"; fi
}
limit 60 "$MPIEXEC" "$NPFLAG" 2 "$LOCAL" > OUTPUT/ranks.log 2>&1
rc=$?
if [[ $rc -eq 1 && ! -f OUTPUT/field.tec ]] && grep -a -q -F -- "$TEXT" OUTPUT/ranks.log; then
  echo "  [ok  ] the pair on 2 ranks: exit code 1, the message, no solution"
  echo "CutOverlapRanks: all checks passed"
  exit 0
fi
found=missing
grep -a -q -F -- "$TEXT" OUTPUT/ranks.log && found=found
echo "  [FAIL] the pair on 2 ranks: exit code $rc (required 1), message $found (see OUTPUT/ranks.log)"
grep -a -m2 -E 'ERROR|STOP' OUTPUT/ranks.log | sed 's/^ */        /'
echo "CutOverlapRanks: FAILED"
exit 1
