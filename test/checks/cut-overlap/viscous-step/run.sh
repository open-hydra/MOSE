#!/usr/bin/env bash
#===============================================================================
#  The viscous step of the cut cells
#
#  The closed-form pair of Cut.KnownAnswer (make_case.py), the box of H from
#  0.312625 to 0.687375 in 3 cells per side (about the size of the 8 per side of
#  G): the cut cells next to a face of H are open by 0.501 across one direction
#  and in no group. A box closed by slip walls, a bump of density and pressure
#  at rest; Navier-Stokes with a viscosity of 100 Pa s (a flat table written
#  here), so that the viscous rate sets the step (cell Reynolds number below
#  1); time-accurate RK2 (Heun) at cfl 0.5 and vnn 0.44, 2000 steps. The run
#  ends with exit code 0 after its 2000 steps and a finite solution.
#  A cell open by one half across one direction is half as wide as its whole
#  cell: the sum of |grad xi_d|^2 of the open cell is 6 / h^2 against the whole
#  cell's 3 / h^2; its step takes the viscous rate of its open geometry,
#  (sum |S|)^2 / (12 V^2) = 5.33 / h^2. The step: one steady forward-Euler step
#  of the uniform state at rest, the same gas and numbers: the smallest step of
#  the cut cells open by 0.501 over the smallest step of the whole cells of G at
#  most 0.75. At this state the convective rate is 0.19 of the whole cell's
#  rate (cfl 0.5, c 347 m/s, h 1/8, a diffusivity of 162 m^2/s at vnn 0.44), and
#  the open cell's convective rate, 4 c / h against 3 c / h: the open geometry
#  gives 0.59, the whole cell's metric 0.94 (the 2000 steps above hold with it
#  too up to vnn 0.5: the half-open layer is less stiff than its sum of
#  |grad xi_d|^2 says).
#  The stability of the step of the groups and of the smallest cut cells: the
#  deck A0e1e-6 at level 1 (a layer of cut cells open by 1e-6, grouped, and
#  cut cells in no group), slip walls, the shear u = cos(2 pi y) m/s at rest
#  density and pressure (make_deck.py shearv), a viscosity of 1000 Pa s (cell
#  Reynolds number 1e-4: the viscous rate is 0.97 of each cell's rate), 300
#  steady RK2 steps of each cell's own step (Heun) at vnn 0.49, its limit
#  being 0.5, so that every cell, group and cut cell runs at its own limit;
#  the solution every 50 steps. The largest |u| of the mesh and of each region
#  never grows from one solution to the next (check_cut.py stable): measured,
#  it falls by 0.67 or more every 50 steps. The leg sees the viscous rate of
#  the step of the cut cells and groups: without it in the step of the groups,
#  or with half of it in the step of the cut cells and groups, the run stops at
#  its first step (p < 0 in a group). It does not see the maxima over the
#  members of a group: they hold one state and the step's diffusivity is the
#  state's, so on this deck the figures are the same without them; the maxima
#  act through the wedge term (members at different radii on a wedge) and the
#  turbulence model's stiffness (a time-accurate run, members at different
#  distances from a wall), which no leg covers.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=$HERE/bin/MOSE
COMMON=$HERE/../../../common/Air
MAKE="python3 -B $HERE/../known-answer/make_case.py"
DECKS=$HERE/../decks

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
mkdir -p bin
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -rf run
mkdir -p run/OUTPUT

fail=0
# vcase <folder> <state> <steps> <time-accurate> <scheme>: the pair, the gas of 100 Pa s, input.ini
vcase() {
  mkdir -p $1/OUTPUT
  ( cd $1 && $MAKE --box 0.312625 0.687375 --cells 8 3 --bc 300 --state $2 > make.log 2>&1 ) || {
    echo "  [FAIL] make_case.py"; cat $1/make.log; exit 1; }
  ln -sf "$COMMON/phase.txt"  $1/INPUT/phase.txt
  ln -sf "$COMMON/thermo.dat" $1/INPUT/thermo.dat
  rm -f $1/INPUT/positions.txt
  python3 -B - $1/INPUT/transport.dat <<'EOP'
import sys
mu, cp, pr = 100.0, 1004.5, 0.72
with open(sys.argv[1], 'w') as f:
    f.write('TITLE = "Transport Properties"\nVARIABLES = "Temperature", "Viscosity", "Conductivity"\n'
            'ZONE T="Air"\nI=10000, F=POINT\n')
    for t in range(1, 10001):
        f.write('%.1f %.10f %.6f\n' % (t, mu, mu * cp / pr))
EOP
  {
    printf '[MOSE-Parameters]\niter-threshold = %s\nnewrun = true\n\n' $3
    printf '[MOSE-Physics]\nequations = navier-stokes\n\n'
    printf '[MOSE-Numerics]\ncfl = 0.5\nvnn = 0.44\ntime-accurate = %s\ntime-scheme = %s\n' $4 $5
    printf 'integration-variables = cons\nspace-reconstruction = MUSCL\n'
    printf 'flux-limiter = vanleer\nriemann-solver = HLLC\n'
  } > $1/input.ini
}

vcase run bump 2000 true RK2
( cd run && "$LOCAL" > run.log 2>&1; echo $? > rc )
rc=$(< run/rc)
steps=$(awk 'END { print $1 }' run/OUTPUT/residual-history.dat 2>/dev/null)
if [[ $rc -eq 0 && "$steps" == 2000 ]]; then
  echo "  [ok  ] the run ends with exit code 0 after 2000 steps"
else
  echo "  [FAIL] the run: exit code $rc after ${steps:-no} steps (2000)"
  grep -a -m3 -E 'ERROR|STOP|forrtl' run/run.log | sed 's/^ */        /'
  fail=1
fi
python3 -B "$DECKS/check_cut.py" finite run || fail=1

# the stability leg
source "$DECKS/cases.sh"
rm -rf stable
mkdir -p stable
TRANSPORT=$HERE/stable/transport-1000.dat
python3 -B - "$TRANSPORT" <<'EOP'
import sys
mu, cp, pr = 1000.0, 1004.5, 0.72
with open(sys.argv[1], 'w') as f:
    f.write('TITLE = "Transport Properties"\nVARIABLES = "Temperature", "Viscosity", "Conductivity"\n'
            'ZONE T="Air"\nI=10000, F=POINT\n')
    for t in range(1, 10001):
        f.write('%.1f %.10f %.6f\n' % (t, mu, mu * cp / pr))
EOP
if mkcase stable/A0e1e-6-shearv A0e1e-6 1 symmetry shearv loc:300 \
     "Y:equations = navier-stokes;time-scheme = RK2;cfl = 0.5;vnn = 0.49"; then
  printf '\n[MOSE-IO]\nsol-diter = 50\nsol-overwrite = false\n' >> stable/A0e1e-6-shearv/input.ini
  runcase stable/A0e1e-6-shearv 1 || fail=1
  python3 -B "$DECKS/check_cut.py" stable stable/A0e1e-6-shearv || fail=1
else
  fail=1
fi
unset TRANSPORT

rm -rf step
vcase step uniform 1 false euler
( cd step && "$LOCAL" > run.log 2>&1; echo $? > rc )
if [[ $(< step/rc) -ne 0 ]]; then
  echo "  [FAIL] the step: exit code $(< step/rc)"
  fail=1
else
  python3 -B - "$DECKS" step <<'EOP' || fail=1
import os
import sys
sys.path.insert(0, sys.argv[1])
import check_cut
dt, _ = check_cut.read_tec(os.path.join(sys.argv[2], 'OUTPUT', 'diagnostic.tec'))
L = open(os.path.join(sys.argv[2], 'INPUT', 'cut.txt')).read().split('\n')
i = next(n for n, l in enumerate(L) if l.startswith('CELLS'))
listed, half = set(), []
for l in L[i + 1:i + 1 + int(L[i].split()[1])]:
    t = l.split()
    key = tuple(int(v) for v in t[:4])
    listed.add(key)
    if int(t[4]) == 1 and int(t[5]) == 0 and 0.5 < float(t[6]) / 0.125 ** 3 < 0.51:
        half.append(key)
whole = [k for k in dt if k[0] == 1 and k not in listed]
ratio = min(dt[k]['dt'] for k in half) / min(dt[k]['dt'] for k in whole)
ok = ratio <= 0.75
print('  [%s] the step of the %d cut cells open by 0.501 over that of the whole cells of G: %.4f (bound 0.75)'
      % ('ok  ' if ok else 'FAIL', len(half), ratio))
sys.exit(0 if ok else 1)
EOP
fi
if [[ $fail -eq 0 ]]; then
  echo "CutViscousStep: all checks passed"
else
  echo "CutViscousStep: FAILED"
fi
exit $fail
