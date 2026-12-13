#!/usr/bin/env bash
#===============================================================================
#  A flow along x only stays one-dimensional across the cut
#
#  The deck C of test/checks/cut-overlap/decks (README.md there): a channel
#  along x, the owner H flush with the end of the cut block G, the cut H's
#  face x = 2 on a node plane of G, so that 12 of the 16 columns of G's band
#  lie on its outer faces y, z = 0, 1, four on two of them (an edge). An
#  exactly one-dimensional flow along x has v = w = 0 at every time: the one
#  block keeps it to round-off. Two states (make_deck.py): pulse1d (a pulse
#  of density and pressure at rest, RK3, cfl 0.4: one step to t = 1e-5 s,
#  and to t = 8e-3 s, its right half through the cut) and quadx (at rest, the
#  pressure quadratic in x about the cut: one forward-Euler step,
#  time-accurate, cfl 0.4); the lateral faces y, z = 0, 1 symmetry planes
#  (300, the deck's) and extrapolated (400, make_deck.py extrapolation), the
#  ends x = 0, 4 symmetry planes. Per run max(|v|, |w|) / max |u| over the
#  cells, retired cells left out: at most 1e-12 (check_cut.py onedim).
#  The same legs on CT, C one cell thick (a plane, 1e-3 h thick): its faces
#  across the thickness as BCB writes them (0) with extrapolated lateral
#  faces, as symmetry planes (300, make_deck.py kfaces: a planar case) with
#  extrapolated lateral faces, and 0 with symmetry lateral faces.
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

fail=0
list=()
for var in C:symmetry C:extrapolation CT:extrapolation CT:extrapolation-k300 CT:symmetry; do
  deck=${var%%:*}
  lat=${var#*:}
  for leg in step end quadx; do
    c=OUTPUT/$deck-r1-$lat-$leg
    case $leg in
      step)  st=pulse1d; kind=rk3s:1;      extra="P:time-threshold = 1.0e-5" ;;
      end)   st=pulse1d; kind=rk3s:100000; extra="P:time-threshold = 8.0e-3" ;;
      quadx) st=quadx;   kind=rk3s:1;      extra="P:time-threshold = 1.0;time-scheme = euler" ;;
    esac
    mkcase $c $deck 1 symmetry $st $kind "$extra" || { fail=1; continue; }
    if [[ $lat == extrapolation* ]]; then
      python3 -B "$DECKS/make_deck.py" extrapolation $c lateral > $c/lateral.log 2>&1 || { cat $c/lateral.log; fail=1; continue; }
    fi
    if [[ $lat == *-k300 ]]; then
      python3 -B "$DECKS/make_deck.py" kfaces $c 300 > $c/kfaces.log 2>&1 || { cat $c/kfaces.log; fail=1; continue; }
    fi
    runcase $c 1 && list+=($c) || fail=1
  done
done
python3 -B "$DECKS/check_cut.py" onedim 1e-12 ${list[@]+"${list[@]}"} || fail=1

if [[ $fail -eq 0 ]]; then
  echo "CutOneDimensional: all checks passed"
else
  echo "CutOneDimensional: FAILED"
fi
exit $fail
