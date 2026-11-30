#!/bin/bash
# Build the working tree into the mk-dev environment (from a copy: the repo's build/ has a stale CMake cache).
set -e
SRC=/tmp/claude-1000/-media-lmsc-Data-MoleKing/d8420ed4-cef4-493b-afa5-0be8ba8ad12b/scratchpad/mk_src
rm -rf "$SRC"
rsync -a --exclude build --exclude '*.egg-info' --exclude .git --exclude .pytest_cache --exclude .claude --exclude perf_audit /media/lmsc/Data/MoleKing/ "$SRC/"
cd "$SRC" && micromamba run -n mk-dev python -m pip install . > "$SRC.pip.log" 2>&1 || { grep -E "error" "$SRC.pip.log" | head -30; exit 1; }
echo "installed into mk-dev"
