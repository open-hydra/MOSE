#!/usr/bin/env bash
#===============================================================================
#  Serial vs OpenMP equivalence (I5)
#
#  Runs the same coarse Sod shock tube with OMP_NUM_THREADS=1 and =4 and asserts
#  the two solution files are bit-for-bit identical.  Catches threading bugs
#  (races, non-deterministic reductions, unguarded shared state).  Reuses the
#  coarse Sod inputs (test/1D/Sod79); no new mesh/IC data is stored here.
#
#  Chimera: a block of 40 x 40 cells overset on a background block of 48 x 48
#  (make_case.py), whose four side faces are chimera boundaries meeting at its
#  edges, air of test/common/Air-viscous in a smooth state, Navier-Stokes, 10
#  RK3 steps, with OMP_NUM_THREADS=1 and =4: the two solution files must be
#  bit-for-bit identical. Where two chimera faces of a block meet, both write
#  the ghost cell of their common edge and read it back for the viscous
#  stencil of their face; in one parallel loop those would be unordered writes
#  of one location by different threads.
#
#  Cut-overlap: the pairs A20 (the owner rotated in the cube) and D (the wedge)
#  of test/checks/cut-overlap/decks at level 1 in a box closed by slip walls,
#  and B (the box with walls: the cut block's 106 faces, retired cells on the
#  walls) with its walls and its faces x = 0, 1 extrapolated (400), a bump at
#  rest, 10 RK3 steps, with OMP_NUM_THREADS=1 and =4: the two solution files
#  must be bit-for-bit identical (the band faces and pieces summed in an order
#  that does not depend on the threads; on B the limiter's bounds from the 106
#  ghost cells and the boundary records whose ghost cells read a retired cell,
#  filled after the retired cells, in their parallel loops too). The decks take
#  the linear fill of the 105 ghosts (the default); B again with the convex
#  fill (cut-overlap-fill = convex: the mean of the donors, the ghosts of the
#  106 faces and the retired cells filled as in every case); A20 again with
#  Navier-Stokes (the transport table of test/2D/viscous/mms): the viscous
#  fluxes of the band faces and of the pieces, from quadratic fits evaluated in
#  parallel loops of their own.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

MASTER=../../../bin/MOSE
LOCAL=./bin/MOSE
SOD=../../1D/Sod79
COMMON=../../common/Air
TRANSPORT_NS=../../2D/viscous/mms/INPUT/transport.dat

ulimit -s unlimited 2>/dev/null || true
export KMP_STACKSIZE=100M

mkdir -p bin OUTPUT INPUT
if [[ ! -x "$LOCAL" || "$MASTER" -nt "$LOCAL" ]]; then
  cp "$MASTER" "$LOCAL"
fi
rm -f INPUT/*
ln -sf "../$COMMON/phase.txt"     INPUT/phase.txt
ln -sf "../$COMMON/thermo.dat"    INPUT/thermo.dat
ln -sf "../$SOD/INPUT/ic_x4.tec"  INPUT/ic.tec
ln -sf "../$SOD/INPUT/bc_x4.txt"  INPUT/bc.txt

cat > input.ini <<'EOF'
[MOSE-Parameters]
time-threshold = 0.10

[MOSE-Physics]
equations = euler

[MOSE-Numerics]
cfl = 0.9
time-accurate = true
time-scheme = RK3
integration-variables = cons
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC
EOF

run_threads() {
  local n="$1" dest="$2"
  rm -f OUTPUT/field.tec
  OMP_NUM_THREADS="$n" "$LOCAL" > "OUTPUT/solve_omp$n.log" 2>&1
  if [[ ! -f OUTPUT/field.tec ]]; then
    echo "OpenMP-equiv: FAIL — no field.tec for OMP=$n"; exit 1
  fi
  cp OUTPUT/field.tec "$dest"
}

run_threads 1 OUTPUT/field_omp1.tec
run_threads 4 OUTPUT/field_omp4.tec

status=0
if cmp -s OUTPUT/field_omp1.tec OUTPUT/field_omp4.tec; then
  echo "OpenMP-equiv: ok — 1 vs 4 threads bit-identical"
else
  echo "OpenMP-equiv: FAIL — 1 vs 4 threads differ"
  status=1
fi

# --- chimera: four chimera faces of a block meeting at its edges ------------
rm -f INPUT/*
for f in phase.txt thermo.dat transport.dat; do
  ln -sf "../../../common/Air-viscous/$f" "INPUT/$f"
done
python3 -B make_case.py chimera || exit 1
cat > input.ini <<'EOF'
[MOSE-Parameters]
iter-threshold = 10
newrun = true

[MOSE-Physics]
equations = navier-stokes

[MOSE-Numerics]
cfl = 0.5
time-accurate = true
time-scheme = RK3
integration-variables = cons
space-reconstruction = MUSCL
flux-limiter = vanleer
riemann-solver = HLLC

[MOSE-IO]
sol-format = tecplot ascii
EOF
run_threads 1 OUTPUT/chimera_omp1.tec
run_threads 4 OUTPUT/chimera_omp4.tec
if cmp -s OUTPUT/chimera_omp1.tec OUTPUT/chimera_omp4.tec; then
  echo "OpenMP-equiv: ok — chimera, 1 vs 4 threads bit-identical"
else
  echo "OpenMP-equiv: FAIL — chimera, 1 vs 4 threads differ"
  status=1
fi

# --- cut-overlap: the pairs A20 and D of test/checks/cut-overlap/decks --------
for c in A20:bump:symmetry D:bumpw:symmetry B:bump:extrapolation B-convex:bump:extrapolation A20-ns:bump:symmetry; do
  IFS=: read -r tag st faces <<< "$c"
  extra=
  transport=
  [[ $tag == *-convex ]] && extra="cut-overlap-fill = convex"
  [[ $tag == *-ns ]] && { extra="Y:equations = navier-stokes"; transport=$HERE/$TRANSPORT_NS; }
  ( DECKS=$HERE/../cut-overlap/decks; COMMON=$HERE/$COMMON; TRANSPORT=$transport; source "$DECKS/cases.sh"
    mkcase "$HERE/OUTPUT/cut-$tag" ${tag%%-*} 1 $faces $st rk3:10 "$extra" ) || { status=1; continue; }
  for n in 1 4; do
    ( cd "OUTPUT/cut-$tag" && OMP_NUM_THREADS=$n "$HERE/$LOCAL" > "solve_omp$n.log" 2>&1 )
    if [[ ! -f "OUTPUT/cut-$tag/OUTPUT/field.tec" ]]; then
      echo "OpenMP-equiv: FAIL — no field.tec for cut-overlap $tag, OMP=$n"; status=1; continue 2
    fi
    mv "OUTPUT/cut-$tag/OUTPUT/field.tec" "OUTPUT/cut_${tag}_omp$n.tec"
  done
  if cmp -s "OUTPUT/cut_${tag}_omp1.tec" "OUTPUT/cut_${tag}_omp4.tec"; then
    echo "OpenMP-equiv: ok — cut-overlap $tag, 1 vs 4 threads bit-identical"
  else
    echo "OpenMP-equiv: FAIL — cut-overlap $tag, 1 vs 4 threads differ"
    status=1
  fi
done
exit $status
