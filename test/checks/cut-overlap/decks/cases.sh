#!/usr/bin/env bash
#===============================================================================
#  Helpers of the cut-overlap gates (sourced by their run.sh): a case folder of
#  make_deck.py with the gas of test/common/Air and its input.ini, and its run.
#  The caller sets DECKS (this folder), COMMON (test/common/Air) and LOCAL (the
#  MOSE binary); for a viscous case TRANSPORT, a transport table linked as
#  INPUT/transport.dat.
#
#  mkcase <folder> <deck> <r> <faces> <state> <kind> [extra lines]
#    kind  res     one steady forward-Euler step (the residual, diagnostic.tec)
#          rk3:N   N time-accurate RK3 steps at cfl 0.5
#          rk3s:N  the same at cfl 0.4, to the time-threshold of the extra lines
#          loc:N   N steady RK3 steps of each cell's own step at cfl 0.4
#    Euler, conservative update, MUSCL, van Leer, HLLC; an extra line
#    "key = value" replaces the key in [MOSE-Numerics], "P:key = value" in
#    [MOSE-Parameters], "Y:key = value" in [MOSE-Physics], "T:key = value" in
#    [MOSE-Turbulence], "C:key = value" in [MOSE-Chemistry] (the key added when
#    absent, the section too).
#  runcase <folder> <threads>   MOSE in the folder: run.log, the exit status in rc
#===============================================================================

mkcase() {
  local d=$1 deck=$2 r=$3 faces=$4 st=$5 kind=$6 extra=${7:-}
  local n=${kind#*:} ta ts cfl
  rm -rf "$d"
  mkdir -p "$d/OUTPUT"
  python3 -B "$DECKS/make_deck.py" case "$deck" "$r" "$faces" "$st" "$d" > "$d/make.log" 2>&1 || {
    echo "  make_deck.py failed for $d"; cat "$d/make.log"; return 1; }
  ln -sf "$COMMON/phase.txt"  "$d/INPUT/phase.txt"
  ln -sf "$COMMON/thermo.dat" "$d/INPUT/thermo.dat"
  [[ -n "${TRANSPORT:-}" ]] && ln -sf "$TRANSPORT" "$d/INPUT/transport.dat"
  case $kind in
    res)    ta=false; ts=euler; cfl=0.5; n=1 ;;
    rk3:*)  ta=true;  ts=RK3;   cfl=0.5 ;;
    rk3s:*) ta=true;  ts=RK3;   cfl=0.4 ;;
    loc:*)  ta=false; ts=RK3;   cfl=0.4 ;;
  esac
  printf '[MOSE-Parameters]\niter-threshold = %s\nnewrun = true\n\n' "$n" > "$d/input.ini"
  printf '[MOSE-Physics]\nequations = euler\n\n' >> "$d/input.ini"
  printf '[MOSE-Numerics]\ncfl = %s\ntime-accurate = %s\ntime-scheme = %s\n' "$cfl" "$ta" "$ts" >> "$d/input.ini"
  printf 'integration-variables = cons\nspace-reconstruction = MUSCL\nflux-limiter = vanleer\n' >> "$d/input.ini"
  printf 'riemann-solver = HLLC\n' >> "$d/input.ini"
  if [[ -n "$extra" ]]; then
    python3 -B - "$d/input.ini" "$extra" <<'EOP'
import sys
lines = open(sys.argv[1]).read().split('\n')
for kv in sys.argv[2].split(';'):
    sec = '[MOSE-Numerics]'
    if kv.startswith('P:'):
        sec, kv = '[MOSE-Parameters]', kv[2:]
    elif kv.startswith('Y:'):
        sec, kv = '[MOSE-Physics]', kv[2:]
    elif kv.startswith('T:'):
        sec, kv = '[MOSE-Turbulence]', kv[2:]
    elif kv.startswith('C:'):
        sec, kv = '[MOSE-Chemistry]', kv[2:]
    if sec not in lines:
        lines += ['', sec]
    key = kv.split('=')[0].strip()
    if any(l.split('=')[0].strip() == key for l in lines):
        lines = [l if l.split('=')[0].strip() != key else kv.strip() for l in lines]
    else:
        lines.insert(lines.index(sec) + 1, kv.strip())
open(sys.argv[1], 'w').write('\n'.join(lines))
EOP
  fi
}

runcase() {
  ( cd "$1" && OMP_NUM_THREADS=$2 "$LOCAL" > run.log 2>&1; echo $? > rc )
  if [[ "$(< "$1/rc")" -ne 0 ]]; then
    echo "  [FAIL] $(basename "$1"): exit code $(< "$1/rc")"
    grep -a -m3 -E 'ERROR|STOP|forrtl' "$1/run.log" | sed 's/^ */        /'
    return 1
  fi
}
