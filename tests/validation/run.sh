#!/bin/bash
# Run the validation tests of the user manual (docs/BEShydro_User_Manual.pdf, Sec. 5).
#
#   tests/validation/run.sh <beshydro-binary> <results-dir> [test ...]
#   python3 tests/validation/validate.py <results-dir>
#
# Must be run from the repository root.
BIN=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
OUT=$2
shift 2
HERE=$(cd "$(dirname "$0")" && pwd)
TESTS=("$@")
[ ${#TESTS[@]} -eq 0 ] && TESTS=(riemann bjorken gubser longitudinal music)
for t in "${TESTS[@]}"; do
  rm -rf "$OUT/$t"; mkdir -p "$OUT/$t"
  printf "%-13s ... " "$t"
  start=$(date +%s)
  if "$BIN" --config "$HERE/$t" --output "$OUT/$t" --hydro > "$OUT/$t/log.txt" 2>&1; then
    echo "ok ($(( $(date +%s) - start ))s)"
  else
    echo "FAILED (see $OUT/$t/log.txt)"
  fi
done
