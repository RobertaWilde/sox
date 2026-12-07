#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$SCRIPT_DIR/.." && pwd)
CC=${CC:-cc}
PYTHON=${PYTHON:-python3}
TEST_BIN=${PHASEALIGN_TEST_BIN:-/tmp/phasealign_test_$$}
STUB_DIR=$(mktemp -d /tmp/phasealign-config.XXXXXX)
trap 'rm -rf "$STUB_DIR"' EXIT
: > "$STUB_DIR/soxconfig.h"

echo "[build] phasealign C boundary and performance tests"
"$CC" -std=c11 -O2 -Wall -Wextra -Wshadow -Wpointer-arith \
  -fopenmp -I"$ROOT/src" -I"$STUB_DIR" \
  "$ROOT/test/phasealign_test.c" \
  "$ROOT/src/phasealign.c" \
  "$ROOT/src/fft4g.c" \
  -lm -o "$TEST_BIN"

echo "[test] track-frame-phase-reference table, boundaries, and 5 s budget"
OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$TEST_BIN" --perf

if [[ -x "$ROOT/src/sox" ]]; then
  echo "[e2e] built SoX phasealign command"
  "$PYTHON" "$ROOT/test/phasealign_e2e.py"
else
  echo "[skip] $ROOT/src/sox is not built; run ./configure && make first"
fi

echo "phasealign check suite passed"
