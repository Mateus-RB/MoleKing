#!/bin/bash
# Run exercise.py against a MoleKing build under ASan+UBSan.
# Usage: ./run_exercise.sh <dir containing an ASan-built MoleKing .so>
SO_DIR=$1
PY=/home/lmsc/micromamba/envs/mk-dev/bin/python
GCCLIB=/usr/lib/gcc/x86_64-linux-gnu/13
# setarch -R: GCC 13 ASan cannot start with this kernel's full address randomisation.
setarch "$(uname -m)" -R env PYTHONPATH="$SO_DIR" PYTHONMALLOC=malloc \
  LD_PRELOAD="$GCCLIB/libasan.so $GCCLIB/libubsan.so" \
  ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1 \
  "$PY" "$(dirname "$0")/exercise.py"
