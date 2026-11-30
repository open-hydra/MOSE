#!/usr/bin/env bash
#===============================================================================
#  Input checks
#
#  How MOSE reads its input and stops on it: the values, files and maps it
#  reads, and the exit codes and messages of the error stops.
#
#  One part per folder, each with its own case and checks, described at
#  the head of its run.sh; each part runs in its folder, as CTest runs a
#  test:
#    ExitCodes (exit-codes): exit codes and messages of the error stops
#    LimiterDefaults (limiter-defaults): limiter defaults and the declared
#      reconstruction
#    IRSTimeAccurate (irs-time-accurate): implicit residual smoothing in
#      time-accurate runs
#    PrecScope (prec-scope): integration-variables = prec and HLLC-PC, steady
#      runs only
#    CutOverlap (cut-overlap): boundary codes 105 and 106, refused at set-up
#    DecompositionMap (decomposition-map): block-to-rank map of
#      INPUT/decomposition.map
#    RuntimeInput (runtime-input): input.ini read again during a run
#  ./run.sh runs every part; ./run.sh <part> ... runs those parts only.
#===============================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PARTS=(exit-codes limiter-defaults irs-time-accurate prec-scope cut-overlap decomposition-map runtime-input)
if [[ $# -gt 0 ]]; then
  PARTS=("$@")
fi

status=0
for part in "${PARTS[@]}"; do
  echo "=== $part"
  if (cd "$HERE/$part" && ./run.sh); then
    echo "=== $part: PASS"
  else
    echo "=== $part: FAIL"
    status=1
  fi
done
exit $status
