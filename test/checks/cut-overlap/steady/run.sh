#!/usr/bin/env bash
#===============================================================================
#  A steady flow through a cut-overlap mesh converges as the one block does
#
#  The deck B of test/checks/cut-overlap/decks at level 1 (README.md there):
#  G the box [0, 0.6] x [0, 1]^2, the owner from the sheared plane
#  x = 0.3 + 0.2 y + 0.1 z to x = 1, slip walls y, z = 0, 1 common to both; a
#  sheared inflow rho(y, z), u(y, z) through x = 0 (410, the table inflow.dat),
#  the back pressure 1e5 Pa at x = 1 (406). And the cube G1 alone with the
#  same faces. RK2, each cell's own step, cfl 0.4, minmod, HLLC, from a uniform
#  start. The one block runs 30200 steps: its floor is the median of the last
#  2000 relative density residuals (MOSE's norm, relative to the first step).
#  The pair then runs with res-threshold = 10 x that floor and must stop on it
#  before 30200 steps.
#  The same pair with the primitive update (integration-variables = prim) and
#  with implicit residual smoothing (irs-beta = 0.5): each stops on the same
#  threshold, and its field matches the pair's (check_cut.py same: per region
#  the largest difference over the largest rho, |u| and rho |u|^2 / 2) to
#  1.5e-13 and 5e-11 (5.0e-14 and 4.3e-12 measured, gfortran 12 TESTING). The
#  difference of the primitive update is what the stop leaves of the
#  convergence: 1.7e-14 when both stop on a third of the threshold, 8.7e-15
#  when both run on until their residual is zero.
#  Preconditioning (integration-variables = prec, HLLC-PC, the reference
#  velocity smoothed twice over the face neighbours): the cube alone gives its
#  own floor, the pair must stop on 10 x that floor before 30200 steps.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
DECKS=$HERE/../decks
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

# hist <residual-history.dat>: steps, the last relative residual, the median of the last 2000
hist() {
  python3 -B - "$1" <<'EOP'
import sys
r = [float(l.split()[2]) for l in open(sys.argv[1]) if l.strip()]
rel = sorted(x / r[0] for x in r[-2000:])
print(len(r), r[-1] / r[0], rel[len(rel) // 2])
EOP
}

KEYS="time-scheme = RK2;flux-limiter = minmod"
fail=0
mkcase OUTPUT/one-block G1 1 steady shear0 loc:30200 "$KEYS;P:res-threshold = 1e-30" && runcase OUTPUT/one-block 1 || fail=1
if [[ $fail -eq 0 ]]; then
  read -r n last floor < <(hist OUTPUT/one-block/OUTPUT/residual-history.dat)
  thr=$(python3 -c "print('%.6e' % (10.0 * $floor))")
  echo "  one block: $n steps, floor (median of the last 2000) $floor, last $last -> res-threshold $thr"
  mkcase OUTPUT/pair B 1 steady shear0 loc:30200 "$KEYS;P:res-threshold = $thr" && runcase OUTPUT/pair 1 || fail=1
  if [[ $fail -eq 0 ]]; then
    read -r n last floor2 < <(hist OUTPUT/pair/OUTPUT/residual-history.dat)
    if [[ $n -lt 30200 ]] && python3 -c "import sys; sys.exit(0 if $last <= $thr else 1)"; then
      echo "  [ok  ] the pair stops on res-threshold $thr after $n steps (last relative residual $last)"
    else
      echo "  [FAIL] the pair: $n steps, last relative residual $last (res-threshold $thr, before 30200 steps)"
      fail=1
    fi
  fi
fi

# stops <case> <threshold>: the run stopped on its threshold before 30200 steps
stops() {
  local n last fl
  read -r n last fl < <(hist $1/OUTPUT/residual-history.dat)
  if [[ $n -lt 30200 ]] && python3 -c "import sys; sys.exit(0 if $last <= $2 else 1)"; then
    echo "  [ok  ] $(basename $1) stops on res-threshold $2 after $n steps (last relative residual $last)"
  else
    echo "  [FAIL] $(basename $1): $n steps, last relative residual $last (res-threshold $2, before 30200 steps)"
    return 1
  fi
}

# the same pair with the primitive update and with implicit residual smoothing: the same threshold, the same field
if [[ $fail -eq 0 ]]; then
  for vb in prim:1.5e-13 irs:5e-11; do   # <variant>:<bound of check_cut.py same>
    v=${vb%%:*}
    extra="integration-variables = prim"
    [[ $v == irs ]] && extra="irs-beta = 0.5"
    mkcase OUTPUT/pair-$v B 1 steady shear0 loc:30200 "$KEYS;$extra;P:res-threshold = $thr" && \
      runcase OUTPUT/pair-$v 1 && stops OUTPUT/pair-$v $thr && \
      python3 -B "$DECKS/check_cut.py" same ${vb#*:} OUTPUT/pair-$v OUTPUT/pair || fail=1
  done
fi

# preconditioning (the preconditioned flux, the reference velocity smoothed twice): the one block's own floor
PKEYS="$KEYS;integration-variables = prec;riemann-solver = HLLC-PC;preconditioning-Ur-smooth = 2"
mkcase OUTPUT/one-block-prec G1 1 steady shear0 loc:30200 "$PKEYS;P:res-threshold = 1e-30" && \
  runcase OUTPUT/one-block-prec 1 || fail=1
if [[ -f OUTPUT/one-block-prec/OUTPUT/residual-history.dat ]]; then
  read -r n last floor < <(hist OUTPUT/one-block-prec/OUTPUT/residual-history.dat)
  pthr=$(python3 -c "print('%.6e' % (10.0 * $floor))")
  echo "  one block, preconditioned: $n steps, floor $floor, last $last -> res-threshold $pthr"
  mkcase OUTPUT/pair-prec B 1 steady shear0 loc:30200 "$PKEYS;P:res-threshold = $pthr" && \
    runcase OUTPUT/pair-prec 1 && stops OUTPUT/pair-prec $pthr || fail=1
fi
if [[ $fail -eq 0 ]]; then
  echo "CutSteady: all checks passed"
else
  echo "CutSteady: FAILED"
fi
exit $fail
