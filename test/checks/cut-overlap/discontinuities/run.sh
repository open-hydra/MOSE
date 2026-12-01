#!/usr/bin/env bash
#===============================================================================
#  Contacts and shocks across the cut of a cut-overlap pair, the two fills
#
#  The deck A20 of test/checks/cut-overlap/decks (README.md there) at level 2,
#  the outer faces of G extrapolated, RK3 at cfl 0.4. The fronts of
#  make_deck.py, each across a plane one h_G before the centre of H's lower x
#  face: normal to H's x axis (cn, sn, ss) or to x (co, so: oblique to every
#  face of H); cn, co a contact (rho 2.4 | 1.2 carried at 100 m/s), sn, so a
#  shock of Mach 1.5, ss one of Mach 2.95 (pressure ratio 10). Each run until
#  the front has moved 1.5 h_G and 3 h_G, with the linear fill of the 105 ghosts
#  (the default) and with the convex one. Over the cells next to the cut (G
#  band, cut and grouped cells, all of H) three or more from G's outer faces,
#  the overshoot of rho and p, (largest - the exact upper bound) / the jump
#  (check_cut.py fronts):
#    contacts  where the convex fill does not overshoot (at most 1e-12), the
#              linear fill does not either;
#    shocks    the linear fill's overshoot at most 1.15 times the convex fill's
#              (plus 1e-12), a bound over the MEASURED ratio (2026-12-02, on
#              f796644: at most 1.10, sn at 3 h_G, rho; 1.06, ss at 3 h_G, p;
#              0.97 to 1.05 elsewhere): the cut overshoots a shock with either
#              fill, where the one block does not; the linear fill's correction
#              doubled reached 1.21 there (44a8a0f);
#    ss        finite, at its time, rho and p positive (check_cut.py positive).
#  The undershoots are printed: the linear fill undershoots the oblique contact
#  by about 1e-4 of the jump (the convex fill by less than 1e-5), within the
#  values of its donors and their stencils.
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
r=2
pairs=()
strong=()
for st in cn co sn so ss; do
  for k in 1.5 3; do
    t=$(python3 -B -c "import sys; sys.path.insert(0, '$DECKS'); import make_deck as m; \
print('%.10e' % ($k / (12 * $r) / m.front_speed('$st')))")
    ok=1
    for fill in convex linear; do
      c=OUTPUT/$st-r$r-$k-$fill
      mkcase $c A20 $r extrapolation $st rk3s:100000 "P:time-threshold = $t;cut-overlap-fill = $fill" \
        && runcase $c 1 || { fail=1; ok=0; }
      [[ $st == ss ]] && strong+=($c)
    done
    [[ $ok -eq 1 ]] && pairs+=(OUTPUT/$st-r$r-$k-convex OUTPUT/$st-r$r-$k-linear)
  done
done
[[ ${#pairs[@]} -gt 0 ]] && { python3 -B "$DECKS/check_cut.py" fronts 1.15 "${pairs[@]}" || fail=1; }
python3 -B "$DECKS/check_cut.py" positive "${strong[@]}" || fail=1
if [[ $fail -eq 0 ]]; then
  echo "CutDiscontinuities: all checks passed"
else
  echo "CutDiscontinuities: FAILED"
fi
exit $fail
