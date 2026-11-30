#!/usr/bin/env bash
#===============================================================================
#  One flux per face between blocks, whatever the order of bc.txt
#
#  Two 2-D blocks cut at y = 0.5 with their index directions permuted across
#  the cut, so that the connection pairs face 4 of one block with face 2 of
#  the other: two faces of the same parity (make_case.py). Of the two records
#  of such a face, the one that computes its flux must not depend on the order
#  of the records in bc.txt: with the shock sensor each side reads the switch
#  of its own cell, so another choice gives other bits. The same case with
#  the records of bc.txt sorted and in reverse order, Navier-Stokes with
#  HLLC+Tramel and a shock leaving the cut, 20 RK3 steps: the two solutions
#  must be the same bit for bit. The ghost cells of a connection face are
#  the first two cells of the block across it: with block 1 one cell thick
#  across the cut (thin), or two cells thick with two multigrid levels, one
#  at level 2 (thinmg), the second ghost cell repeats the only cell of block
#  1: the run must go on to the end, with a warning that names the record,
#  the block across and its cells. With a block one cell thick between two
#  connections (layer), the sorted and reversed records, on one and on four
#  threads, must give the same solution bit for bit.
#  Gas: test/common/Air-viscous.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../../bin/MOSE
LOCAL=./bin/MOSE
VISC=../../../common/Air-viscous

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M
export OMP_NUM_THREADS=1

mkdir -p bin INPUT runs
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -f INPUT/phase.txt INPUT/thermo.dat INPUT/transport.dat
ln -sf "../$VISC/phase.txt"     INPUT/phase.txt
ln -sf "../$VISC/thermo.dat"    INPUT/thermo.dat
ln -sf "../$VISC/transport.dat" INPUT/transport.dat

cat > input.ini <<'EOT'
[MOSE-Parameters]
iter-threshold = 20
newrun = true
res-threshold = 1e-300

[MOSE-Physics]
equations = navier-stokes
schmidt = 0.7

[MOSE-Numerics]
cfl = 0.5
vnn = 0.3
time-accurate = true
time-scheme = RK3
integration-variables = cons
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC+Tramel

[MOSE-IO]
sol-format = vtk raw
sol-diter = 1000000000
shell-diter = 1000000000
ini-diter = 1000000000
EOT

# run <case> [<threads> <label>]: solve the case, keep OUTPUT as runs/<label> (the name of the case by default)
run() {
  local label="${3:-$1}"
  python3 -B make_case.py case "$1" > /dev/null || exit 1
  rm -rf OUTPUT "runs/$label"
  mkdir -p OUTPUT/vtk
  OMP_NUM_THREADS="${2:-1}" "$LOCAL" > "runs/$label.log" 2>&1
  if [[ ! -f OUTPUT/field.vtm ]] || grep -a -qE 'NaN|Integration failed|ERROR' "runs/$label.log"; then
    echo "  [FAIL] the run $label did not complete (see runs/$label.log)"
    echo "ConnectionOrder: FAILED"
    exit 1
  fi
  mv OUTPUT "runs/$label"
}

# same <label-a> <label-b> <blocks>: the block files byte-identical
same() {
  local f n=0 bad=0
  for f in runs/"$1"/vtk/*.vts; do
    n=$((n + 1))
    cmp -s "$f" "runs/$2/${f#runs/$1/}" || { echo "  [FAIL] ${f#runs/$1/} differs ($1 vs $2)"; bad=1; }
  done
  [[ $n -eq $3 ]] || { echo "  [FAIL] $n block files, $3 expected"; bad=1; }
  [[ $bad -eq 0 ]] && echo "  [ok  ] $1 = $2 bit for bit ($n block files)"
  return $bad
}

run sorted
run reversed
echo "-- two blocks with permuted indices, records of bc.txt sorted and reversed --"
fail=0
same sorted reversed 2 || fail=1

echo "-- a block one cell thick between two connections: order of the records, threads --"
run layer-sorted
run layer-reversed
run layer-sorted 4 layer-sorted-4
run layer-reversed 4 layer-reversed-4
for label in layer-reversed layer-sorted-4 layer-reversed-4; do
  same layer-sorted "$label" 3 || fail=1
done

# thin <case> <level>: block 1 has one cell across the cut (at the multigrid level), fewer than the two ghost cells of
# a connection read from it; the run must complete, with the warning that names it
thin() {
  python3 -B make_case.py case "$1" > /dev/null || exit 1
  rm -rf OUTPUT
  mkdir -p OUTPUT/vtk
  "$LOCAL" > "runs/$1.log" 2>&1
  local rc=$?
  local want="block 1 across it has 1 cell across its face 4$2, fewer than the 2 ghost cells of a connection"
  if [[ $rc -eq 0 && -f OUTPUT/field.vtm ]] && grep -a -qF "[WARNING]" "runs/$1.log" && \
     grep -a -qF "$want" "runs/$1.log" && ! grep -a -qE 'NaN|Integration failed|ERROR' "runs/$1.log"; then
    echo "  [ok  ] $1: completed, \"$want\""
  else
    echo "  [FAIL] $1: exit code $rc, the run did not complete with the warning (see runs/$1.log)"
    fail=1
  fi
}
echo "-- block 1 one cell thick across the cut, on the mesh and at multigrid level 2 --"
thin thin ''
printf '%s\n' '' '[MOSE-Multigrid]' 'levels = 2' 'level1-iter = 20' 'level2-iter = 10' >> input.ini
thin thinmg ' at multigrid level 2'

if [[ $fail -ne 0 ]]; then
  echo "ConnectionOrder: FAILED"
  exit 1
fi
echo "ConnectionOrder: all checks passed"
exit 0
