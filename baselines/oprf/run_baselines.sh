#!/bin/sh
# The two simpler designs of the paper's Section 9.2 (bench_baselines.cpp), on volePSI's RR22 OPRF.
# Run from the artifact's root, with the volePSI that ZC26 uses (baselines/zc26/README.md):
#   sh baselines/oprf/run_baselines.sh /path/to/libvolepsi [reps]
# Writes results/baselines.txt. One thread throughout; the largest run (expansion at d = 3,
# delta = 16: 147 million table entries) needs about 24 GB of memory and is skipped without it.
set -e
VP=${1:?usage: sh baselines/oprf/run_baselines.sh /path/to/libvolepsi [reps]}
REPS=${2:-3}
OUT=${OUT:-results}
cmake -S baselines/oprf -B build-oprf -DCMAKE_BUILD_TYPE=Release -DvolePSI_DIR="$(cd "$VP/lib/cmake/volePSI" && pwd)"
cmake --build build-oprf --parallel
mkdir -p $OUT
F=$OUT/baselines.txt
rm -f $F
B=./build-oprf/bench_baselines
memgb() { awk '/MemAvailable/ { print int($2 / 1048576) }' /proc/meminfo; }
run() {
  need=$1; shift
  if [ "$(memgb)" -lt "$need" ]; then echo "skipped (needs about $need GB of free memory): bench_baselines $*" | tee -a $F
  else $B "$@" >> $F || echo "bench_baselines $* exited with an error" | tee -a $F; fi
}
# d = 2, N = M = 2^12: the setting of the paper's Tables 2 and 10
for dl in 4 8 16 32; do run 2 covers 2 32 $dl 2^12 2^12 $REPS; done
for dl in 4 8 16; do run 4 expand 2 32 $dl 2^12 2^12 $REPS; done
run 6 expand 2 32 32 2^12 2^12 1
# 64-bit coordinates, as in ZC26's code
run 2 covers 2 64 32 2^12 2^12 $REPS
# the semi-honest design at 2^16, where van Baarsen et al. estimate 0.15 GB
run 4 covers 2 32 32 2^16 2^16 1
# three dimensions
run 2 covers 3 32 16 2^12 2^12 $REPS
run 2 covers 3 32 32 2^12 2^12 $REPS
run 24 expand 3 32 16 2^12 2^12 1
# clustered inputs, where cells and balls pile up
run 2 covers 2 32 32 2^12 2^12 $REPS dist=clustered
run 4 expand 2 32 8 2^12 2^12 $REPS dist=clustered
if grep -q -E "MISMATCH|exited with an error" $F; then echo "ERROR: a run reported a mismatch or an error; see $F"; exit 1; fi
grep RESULT $F | sed 's/RESULT //'
echo "results in $F"
