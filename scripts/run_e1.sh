#!/usr/bin/env bash
# E1: build core + tools, run unit tests, then core BA vs Ceres reference on the VINS
# window dumps, plus op counts with and without stored W.
#
#   scripts/run_e1.sh [DUMP_ROOT]     # default results/E0/vins_mono_r4 (needs windows/)
#
# Output: results/E1/{e1_core.csv, e1_ops.csv, e1_ops_storew.csv, summary.md}
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
DUMPS="${1:-results/E0/vins_mono_r4}"
OUT=results/E1
mkdir -p "$REPO/$OUT"
"$REPO"/docker/ros2/run.sh "
set -e
cmake -S /vio_test -B /vio_test/build -DCMAKE_BUILD_TYPE=Release > /dev/null
cmake --build /vio_test/build -j3 > /dev/null
(cd /vio_test/build && ctest --output-on-failure)
/vio_test/build/tools/e1/e1_run /vio_test/$DUMPS /vio_test/$OUT/e1_core.csv
/vio_test/build/tools/e1/e1_ops /vio_test/$DUMPS /vio_test/$OUT/e1_ops.csv --no-ref
/vio_test/build/tools/e1/e1_ops /vio_test/$DUMPS /vio_test/$OUT/e1_ops_storew.csv --no-ref --store-w
python3 /vio_test/tools/e1_summary.py /vio_test/$OUT > /vio_test/$OUT/summary.md
cat /vio_test/$OUT/summary.md
"
