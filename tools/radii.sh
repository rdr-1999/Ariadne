#!/bin/sh
# A radius per sender point (bench_protocol's radii= and rchoice= options), into results/radii.txt.
# The headline setting (d = 2, u = 32, delta = 32, N = M = 2^12, one thread, 5 sessions each) with
# one radius, delta, for every point; with all radii 1..delta, each point's drawn uniformly; with
# every point at delta but all radii allowed (same matches as one radius, the padding of all radii);
# with the menu {8, 16, 32}; with every point at the smallest radius and at the radius with the
# largest cover (the sender's table should take the same time); with clustered points; and in the
# semi-honest variant. Then d = 2 at 2^12 points with all radii for delta = 16, 64, 128, 256
# (3 sessions each; one radius: zc_2e12.txt).
#   sh tools/radii.sh          (5 minutes on the paper's machine; run it alone)
#   QUICK=1 sh tools/radii.sh  (2^8 points, one session each: a test of the script)
# run_benchmarks.sh runs this step too (IN_RUN=1, RESULTS=its output folder).
set -e
cd "$(dirname "$0")/.."
RESULTS=${RESULTS:-results}
if [ "${IN_RUN:-0}" != 1 ] && { pgrep -x bench_protocol > /dev/null || pgrep -x bench_net > /dev/null || pgrep -f 'sh run_benchmarks.sh|sh tools/run_net.sh|sh tools/edge_alternate.sh' > /dev/null; }; then
  echo "another benchmark is running (see: ps aux | grep -E 'bench_|run_benchmarks|run_net|edge_alternate'); stop it first" >&2; exit 1
fi
[ "${IN_RUN:-0}" = 1 ] || make -s build/bench_protocol
mkdir -p "$RESULTS"; OUT=$RESULTS/radii.txt; rm -f "$OUT"
if [ "${QUICK:-0}" = 1 ]; then N=2^8; P=1; G=1; else N=2^12; P=5; G=3; fi
START=$(date +%s)
run() { ./build/bench_protocol "$@" >> "$OUT" || echo "bench_protocol $* exited with an error" | tee -a "$OUT"; }
H="2 32 32 $N $N 1 $P"
run $H
run $H radii=all
run $H radii=all rchoice=max
run $H radii=8,16,32
run $H radii=all rchoice=min
run $H radii=all rchoice=worst
run $H radii=all dist=clustered
run $H radii=all mode=semi
for dl in 16 64 128 256; do run 2 32 $dl $N $N 1 $G radii=all; done
echo "# done in $(( ($(date +%s) - START) / 60 )) minutes" >> "$OUT"
echo "radii: results in $OUT"
