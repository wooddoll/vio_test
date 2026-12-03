#!/usr/bin/env bash
# E2: real-time policy for the core BA on the E1 window dumps.
#   - Ceres reference once per loss (cap-independent)
#   - iteration caps 4 / 8 / 16 / 50, without loss and with Huber (VINS-equivalent 1.5 px);
#     cap 50 also without the predicted-decrease stop (BaOptions.model_stop = 0, as in E1),
#     with stored W, and with linearization reuse after rejected steps (reuse_linearization)
#   - op-cost model fit data: 1- and 2-iteration op counts with 3..11 keyframes and
#     gauge keyframe 0 / 5 / 10 (results/E2/opmodel)
#   - op-budget early stop (BaOptions.max_ops), without and with linearization reuse
#   - summary (tools/e2_summary.py)
#
#   scripts/run_e2.sh [DUMP_ROOT]      # default results/E0/vins_mono_r4
#   STAGES="ref caps model budget summary" BUDGETS="3e6 5e6 1e7 2e7" scripts/run_e2.sh
#
# Output: results/E2/{ref_<loss>.csv, ops_<loss>_it<N>.csv, ops_<loss>_budget<B>.csv,
#         opmodel/*.csv, summary.md}
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
DUMPS="${1:-results/E0/vins_mono_r4}"
OUT=results/E2
HUBER=0.0032608696   # 1.5 / 460
STAGES="${STAGES:-ref caps model budget summary}"
BUDGETS="${BUDGETS:-3e6 5e6 1e7 2e7}"
mkdir -p "$REPO/$OUT/opmodel"
"$REPO"/docker/ros2/run.sh "
set -e
cmake -S /vio_test -B /vio_test/build -DCMAKE_BUILD_TYPE=Release -DVIO_BUILD_TOOLS=ON > /dev/null
cmake --build /vio_test/build -j1 > /dev/null
(cd /vio_test/build && ctest --output-on-failure > /dev/null)
B=/vio_test/build/tools/e1
D=/vio_test/$DUMPS
O=/vio_test/$OUT
has() { case ' $STAGES ' in *\" \$1 \"*) return 0;; esac; return 1; }
run2() {  # run2 <exe> <out-stem> <args...>: no loss and Huber
  local exe=\$1 stem=\$2; shift 2
  \$exe \$D \${stem/LOSS/none}.csv \"\$@\" 2>/dev/null
  \$exe \$D \${stem/LOSS/huber}.csv \"\$@\" --huber $HUBER 2>/dev/null
}
if has ref; then run2 \$B/e1_run \$O/ref_LOSS; fi
if has caps; then
  for it in 4 8 16 50; do run2 \$B/e1_ops \$O/ops_LOSS_it\$it --no-ref --max-iter \$it; done
  run2 \$B/e1_ops \$O/ops_LOSS_it50_nomstop --no-ref --no-model-stop
  run2 \$B/e1_ops \$O/ops_LOSS_it50_storew --no-ref --store-w
  run2 \$B/e1_ops \$O/ops_LOSS_it50_reuse --no-ref --reuse
fi
if has model; then
  for it in 1 2; do
    run2 \$B/e1_ops \$O/opmodel/ops_LOSS_it\$it --no-ref --max-iter \$it
    for k in 3 5 7 9; do run2 \$B/e1_ops \$O/opmodel/kf_LOSS_k\${k}_it\$it --no-ref --max-iter \$it --keep-kf \$k; done
    for fk in 5 10; do run2 \$B/e1_ops \$O/opmodel/kf_LOSS_f\${fk}_it\$it --no-ref --max-iter \$it --fixed-kf \$fk; done
  done
fi
if has budget; then
  for b in $BUDGETS; do
    run2 \$B/e1_ops \$O/ops_LOSS_budget\$b --no-ref --max-ops \$b
    run2 \$B/e1_ops \$O/ops_LOSS_budget\${b}_reuse --no-ref --max-ops \$b --reuse
  done
fi
if has summary; then python3 /vio_test/tools/e2_summary.py \$O > \$O/summary.md; fi
"
