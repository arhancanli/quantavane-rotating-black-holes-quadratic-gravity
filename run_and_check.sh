#!/bin/sh
# Compiles and runs both programs and checks the result lines. Exit code 1 if anything is wrong. Needs a C compiler and Python 3 with numpy.
cd "$(dirname "$0")/programs" || exit 1
PY=${PYTHON:-python3}
cc -O2 -o rotation rotation.c -lm || { echo "SOMETHING IS WRONG"; exit 1; }
OUT=$(echo "--- rotation.c"; ./rotation; echo "--- polar.py"; $PY polar.py ./rotation)
echo "$OUT"
[ "$(echo "$OUT" | grep -c '^RESULT')" -eq 2 ] && [ "$(echo "$OUT" | grep -c '^RESULT ALL CHECKS PASSED$')" -eq 2 ] && [ "$(echo "$OUT" | grep -c 'FAILED')" -eq 0 ] && { echo "ALL PASSED"; exit 0; }
echo "SOMETHING IS WRONG"; exit 1
