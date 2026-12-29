#!/bin/sh
# The receiver's edge check on clustered against uniform points, with the fixed schedule (the default)
# and with the earlier one (edge=fast), in alternating processes: every round runs the four
# configurations, each in its own process, in an order that rotates from round to round, on one
# pinned CPU and with fresh inputs per round (seed=). Section 10.11 ("Timing") of the paper.
#
#   sh tools/edge_alternate.sh [rounds] [sessions per process]     (defaults: 10 and 3; 12 minutes on the paper's machine)
#   CPU=4 sh tools/edge_alternate.sh                                (another CPU; default 2)
#   QUICK=1 sh tools/edge_alternate.sh                              (2^8 points, 2 rounds: a test of the script)
#
# Writes results/edge_alternate.txt (raw output; RESULTS=dir for another directory) and prints the
# summary of tools/edge_alternate.py. run_benchmarks.sh ends with this experiment; on its own, run it
# alone: other programs on the machine change the times it compares.
set -e
cd "$(dirname "$0")/.."
R=${1:-10}; S=${2:-3}; CPU=${CPU:-2}
N=2^12
if [ "${QUICK:-0}" = 1 ]; then R=2; S=2; N=2^8; fi
# IN_RUN=1: called by run_benchmarks.sh, which runs nothing else meanwhile
if [ "${IN_RUN:-0}" != 1 ] && { pgrep -x bench_protocol > /dev/null || pgrep -x bench_net > /dev/null || pgrep -f 'sh run_benchmarks.sh|sh tools/run_net.sh|sh tools/radii.sh' > /dev/null; }; then
  echo "another benchmark is running (see: ps aux | grep -E 'bench_|run_benchmarks|run_net'); stop it first" >&2; exit 1
fi
make -s build/bench_protocol
PIN=""
if command -v taskset > /dev/null; then
  if ! taskset -c "$CPU" true 2> /dev/null; then   # e.g. fewer than three CPUs: take the last one
    echo "cannot pin to CPU $CPU; trying CPU $(( $(nproc) - 1 ))" >&2; CPU=$(( $(nproc) - 1 ))
  fi
  if taskset -c "$CPU" true 2> /dev/null; then PIN="taskset -c $CPU"; else echo "cannot pin; running unpinned" >&2; fi
fi
RESULTS=${RESULTS:-results}; mkdir -p "$RESULTS"; OUT=$RESULTS/edge_alternate.txt
{ echo "# edge_alternate: d=2 u=32 delta=32 N=M=$N, one thread, $R rounds, $S sessions per process, pinned: ${PIN:-no}"
  date -u; } > $OUT
START=$(date +%s)
r=0
while [ $r -lt $R ]; do
  for k in 0 1 2 3; do
    c=$(( (k + r) % 4 ))
    case $c in
      0) E=fixed; D=uniform;; 1) E=fixed; D=clustered;; 2) E=fast; D=uniform;; 3) E=fast; D=clustered;;
    esac
    SEED=$((100000 + 100 * r))
    echo "## round $r edge=$E dist=$D seed=$SEED" >> $OUT
    $PIN ./build/bench_protocol 2 32 32 $N $N 1 $S edge=$E dist=$D seed=$SEED >> $OUT 2>&1 || echo "# this run failed" >> $OUT
    echo "round $((r + 1))/$R: edge=$E dist=$D done ($(( ($(date +%s) - START) / 60 )) min)"
  done
  r=$((r + 1))
done
echo "# done in $(( ($(date +%s) - START) / 60 )) minutes" >> $OUT
python3 tools/edge_alternate.py $OUT
