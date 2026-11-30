#!/bin/bash
# Build the working tree with AddressSanitizer + UBSan into the scratch folder given as $1.
set -e
OUT=$1; SRC=$OUT.src
rm -rf "$SRC" "$OUT"
rsync -a --exclude build --exclude '*.egg-info' --exclude .git --exclude .pytest_cache --exclude .claude --exclude perf_audit /media/lmsc/Data/MoleKing/ "$SRC/"
micromamba run -n mk-dev bash -c "cmake -S '$SRC' -B '$OUT' -G Ninja -DCMAKE_CXX_COMPILER=/usr/bin/g++ -DBuild_Python=ON -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS='-fsanitize=address,undefined -fno-omit-frame-pointer -g' -DPython3_EXECUTABLE=\$(which python) > /dev/null && cmake --build '$OUT' -j4 > '$OUT.log' 2>&1" || { grep error "$OUT.log" | head; exit 1; }
echo "ASan build in $OUT"
