#!/usr/bin/env bash
#===============================================================================
#  Run of a diffusion case: 10 ms on 50, 100 and 200 cells, each grid in
#  OUTPUT/n<N> of the case, against the reference of reference_lowmach.py
#
#  run.sh <test> <tol T [K]> <tol p [Pa]>, in the folder of the case
#===============================================================================
set -uo pipefail

TEST=$1 TOL_T=$2 TOL_P=$3
TOOLS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MOSE="$TOOLS/../../../bin/MOSE"
GRIDS="50 100 200"

ulimit -s unlimited
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

for N in $GRIDS; do
  rm -rf "OUTPUT/n$N"
  python3 -B "$TOOLS/build_case.py" "OUTPUT/n$N" "$N" 0.010 0.010 || { echo "$TEST: FAIL - no case for N=$N"; exit 1; }
  if ! (cd "OUTPUT/n$N" && "$MOSE" > solve.log 2>&1) || [[ ! -f OUTPUT/n$N/OUTPUT/field.tec ]]; then
    echo "$TEST: FAIL - the run with N=$N failed"
    tail -20 "OUTPUT/n$N/solve.log"
    exit 1
  fi
done

python3 -B "$TOOLS/verify.py" "$TEST" "$TOL_T" "$TOL_P" $GRIDS
