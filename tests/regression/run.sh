#!/bin/bash
# Run every regression case with a given executable.
#
#   tests/regression/run.sh <beshydro-binary> <results-dir> [case ...]
#
# Must be run from the repository root (the code reads eos/, tables/, tests/ relative to it).
# Each case directory holds lattice/ic/hydro .properties files.

set -e
BIN=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
OUT=$2
shift 2
HERE=$(cd "$(dirname "$0")" && pwd)

CASES=("$@")
if [ ${#CASES[@]} -eq 0 ]; then
  for d in "$HERE"/*/; do CASES+=("$(basename "$d")"); done
fi

for c in "${CASES[@]}"; do
  rm -rf "$OUT/$c"; mkdir -p "$OUT/$c"
  printf "%-14s ... " "$c"
  start=$(date +%s)
  if "$BIN" --config "$HERE/$c" --output "$OUT/$c" --hydro > "$OUT/$c/log.txt" 2>&1; then
    echo "ok ($(( $(date +%s) - start ))s)"
  else
    echo "FAILED (see $OUT/$c/log.txt)"
  fi
done
