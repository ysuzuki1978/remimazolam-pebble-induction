#!/usr/bin/env bash
#
# run_validation.sh — regenerate golden values from the JS engine, then build
# and run the host C validation test against them.
#
# Usage:  bash validation/run_validation.sh
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
SRC="$ROOT/src/c"
OUT="${TMPDIR:-/tmp}/remi_pk_validation"

echo "[1/3] Generating reference data from original JS engine..."
# The frozen reference calculator prints verbose console.log to stdout; suppress
# it but keep reference_gen.js's own status line (written to stderr).
node "$HERE/reference_gen.js" 1>/dev/null

echo "[2/3] Compiling C port + test (clang)..."
cc -std=c11 -O2 -Wall -Wextra \
   -I "$SRC" -I "$HERE" \
   "$HERE/test_pk_model.c" "$SRC/pk_model.c" \
   -lm -o "$OUT"

echo "[3/4] Running validation..."
echo
"$OUT"

echo
echo "[4/4] Checking bisection bracket validity across input space..."
node "$HERE/bracket_check.js"
