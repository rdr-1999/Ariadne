#!/bin/sh
# Reproduces every number in results/.
#   sh run_benchmarks.sh [threads]           full run (the configuration behind the paper's numbers)
#   sh run_benchmarks.sh [threads] --quick   smoke test in a few minutes; NOT the paper's numbers
# The comparison with Zhang et al. (ZC26) runs on one thread, as their numbers do; [threads] is used
# by the multi-threaded runs (threads.txt, unbalanced.txt, grs23.txt and one headline line).
# Every run checks the receiver's output against the exact answer and prints "check=MISMATCH" if
# they differ. The slowest cells (d = 4 at 2^12, d = 3 at 2^16) come near the end, so an interrupted
# run keeps everything before them. Runs that need more memory than the machine has are skipped.
# A radius per sender point is measured by tools/radii.sh (radii.txt) before the slowest cells. The
# run ends with the timing experiment of the edge check (tools/edge_alternate.sh, 12 minutes on the
# paper's machine), which needs the machine to itself.
set -e
START=$(date +%s)
T=${1:-32}
QUICK=0
for a in "$@"; do [ "$a" = "--quick" ] && QUICK=1; done
make -j"$T" all
make test
if [ $QUICK = 1 ]; then OUT=results-quick; P=1; G=1; else OUT=results; P=5; G=3; fi
mkdir -p $OUT
{ lscpu; free -g; g++ --version | head -1; openssl version; systemd-detect-virt 2>&1 || true; } > $OUT/machine.txt
./build/bench_core > $OUT/core.txt
./build/bench_simd > $OUT/simd.txt
B=./build/bench_protocol
memgb() { awk '/MemAvailable/ { print int($2 / 1048576) }' /proc/meminfo; }
# run NEEDED_GB FILE ARGS...: one benchmark, appended to FILE, skipped if memory is short
run() {
  need=$1; f=$2; shift 2
  if [ "$(memgb)" -lt "$need" ]; then
    echo "skipped (needs about $need GB of free memory): bench_protocol $*" | tee -a "$f"
  else
    $B "$@" >> "$f" || echo "bench_protocol $* exited with an error" | tee -a "$f"
  fi
}
rm -f $OUT/headline.txt $OUT/headline_u64.txt $OUT/edge.txt $OUT/table.txt $OUT/smalldelta.txt $OUT/keys.txt $OUT/levels.txt $OUT/zc_2e8.txt $OUT/zc_2e12.txt $OUT/zc_2e16.txt $OUT/threads.txt $OUT/unbalanced.txt $OUT/grs23.txt $OUT/radii.txt $OUT/edge_alternate.txt

# headline: d = 2, u = 32, delta = 32, N = M = 2^12 (the setting of the paper's Table 5). Defaults:
# the LPN-based VOLE with noise weight 128, key groups of w = 16 bits (4 VOLE keys)
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P vole=dealer
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P w=1
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P lpn_t=64
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P dist=clustered
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 1 $P mode=semi
run 2 $OUT/headline.txt 2 32 32 2^12 2^12 $T $P
# 64-bit coordinates, as in ZC26's implementation (its cost does not depend on u; ours does)
run 2 $OUT/headline_u64.txt 2 64 32 2^12 2^12 1 $P

# the receiver's edge check: the default schedule does the same work for every input; edge=fast is
# the earlier schedule, which follows the classes (its duration depends on how the points spread)
run 2 $OUT/edge.txt 2 32 32 2^12 2^12 1 $P edge=fast
run 2 $OUT/edge.txt 2 32 32 2^12 2^12 1 $P edge=fast dist=clustered

# the sender's table: the default build does the same work for every input; table=fast is the
# earlier build, which follows the covers (9 to 49 cells per point here). dist=aligned and
# dist=misaligned put every sender coordinate where its cover has the fewest or the most cells
run 2 $OUT/table.txt 2 32 32 2^12 2^12 1 $P dist=aligned
run 2 $OUT/table.txt 2 32 32 2^12 2^12 1 $P dist=misaligned
run 2 $OUT/table.txt 2 32 32 2^12 2^12 1 $P table=fast
run 2 $OUT/table.txt 2 32 32 2^12 2^12 1 $P table=fast dist=aligned
run 2 $OUT/table.txt 2 32 32 2^12 2^12 1 $P table=fast dist=misaligned

# small distances, against sender-side ball expansion (baselines/oprf): the default level sets, and
# the single level 0, which is ball expansion with Ariadne's OPRF
for dl in 4 5 6 7 8; do run 2 $OUT/smalldelta.txt 2 32 $dl 2^12 2^12 1 $G; done
for dl in 4 8 16; do run 4 $OUT/smalldelta.txt 2 32 $dl 2^12 2^12 1 $G lam=0; done

# the key-group knob: w = 1 needs DDH only; w > 1 needs (2^w - 1)-power DDH and has d ceil(u / w) VOLE keys
for W in 1 4 8 16 32; do run 2 $OUT/keys.txt 2 32 32 2^12 2^12 1 $G w=$W; done
if [ $QUICK = 0 ]; then for W in 1 16; do for K in 8 16; do run 4 $OUT/keys.txt 2 32 32 2^$K 2^$K 1 1 w=$W; done; done; fi

# level sets: the default drops the top level; fewer levels trade receiver work for table size
for L in 0,1,2,3,4,5 0,1,2,3,4 0,1,3,5 0,2,4 0,3; do run 2 $OUT/levels.txt 2 32 32 2^12 2^12 1 $G lam=$L; done
if [ $QUICK = 0 ]; then
  for L in 0,2,4 0,3; do run 4 $OUT/levels.txt 3 32 32 2^12 2^12 1 1 lam=$L; done
fi

# the grid of ZC26 (Table 2 of Zhang et al., CCS 2026): N = M, one thread
if [ $QUICK = 1 ]; then
  for d in 2 3; do for dl in 16 32; do run 2 $OUT/zc_2e8.txt $d 32 $dl 2^8 2^8 1 1; done; done
else
  for d in 2 3 4; do for dl in 16 32 64 128 256; do run 2 $OUT/zc_2e8.txt $d 32 $dl 2^8 2^8 1 $G; done; done
  for d in 2 3; do for dl in 16 32 64 128 256; do run 4 $OUT/zc_2e12.txt $d 32 $dl 2^12 2^12 1 $G; done; done
  for dl in 16 32 64 128 256; do run 8 $OUT/zc_2e16.txt 2 32 $dl 2^16 2^16 1 1; done
fi

# multi-threaded
if [ $QUICK = 1 ]; then
  run 2 $OUT/threads.txt 2 32 32 2^12 2^12 $T 1
else
  run 8 $OUT/threads.txt 2 32 32 2^16 2^16 $T 3
  run 8 $OUT/threads.txt 2 32 32 2^16 2^16 $T 3 vole=dealer
  run 16 $OUT/threads.txt 3 32 32 2^16 2^16 $T 1
  run 16 $OUT/threads.txt 2 32 32 2^18 2^18 $T 1
  run 48 $OUT/threads.txt 2 32 32 2^20 2^20 $T 1
fi

# unbalanced sets (N: receiver's points, M: sender's points)
if [ $QUICK = 1 ]; then
  run 2 $OUT/unbalanced.txt 2 32 32 2^8 2^12 $T 1
  run 2 $OUT/unbalanced.txt 2 32 32 2^12 2^8 $T 1
else
  run 4 $OUT/unbalanced.txt 2 32 32 2^10 2^16 $T 3
  run 4 $OUT/unbalanced.txt 2 32 32 2^16 2^10 $T 3
fi

# the setting of GRS23's cost estimate: 2,700 L-infinity balls of radius 30 in a universe of 2^32 per
# coordinate and 10^6 points in the plane. In GRS23 the party holding the balls learns the output,
# so our receiver holds the 2,700 centres and the sender the 10^6 points
if [ $QUICK = 0 ]; then
  run 20 $OUT/grs23.txt 2 32 30 2700 1000000 $T 1
fi

# a radius per sender point (tools/radii.sh): the headline setting with one radius against all radii
# 1..delta, a menu of radii, the extremes of the radius choice, clustered points and the semi-honest
# variant; then all radii for other delta
QUICK=$QUICK RESULTS=$OUT IN_RUN=1 sh tools/radii.sh

# the slowest cells of the grid: one repetition each
if [ $QUICK = 0 ]; then
  for dl in 16 32 64 128 256; do run 16 $OUT/zc_2e12.txt 4 32 $dl 2^12 2^12 1 1; done
  for dl in 16 32 64 128 256; do run 24 $OUT/zc_2e16.txt 3 32 $dl 2^16 2^16 1 1; done
fi

# the timing experiment (Section 10.11 of the paper, "Timing"): both schedules of the edge check on uniform
# and clustered points, in ten rounds of four processes on one pinned core; it comes last, so that
# nothing else runs meanwhile
QUICK=$QUICK RESULTS=$OUT IN_RUN=1 sh tools/edge_alternate.sh || echo "the timing experiment exited with an error" | tee -a $OUT/edge_alternate.txt

python3 tools/summarize.py $OUT > $OUT/summary.md || true
if grep -q -E "MISMATCH|exited with an error|this run failed" $OUT/*.txt; then echo "ERROR: a benchmark reported a mismatch or an error; see $OUT/"; exit 1; fi
MIN=$(( ($(date +%s) - START) / 60 ))
echo "the run took $MIN minutes" > $OUT/runtime.txt
echo "done in $MIN minutes: results in $OUT/ (tables in $OUT/summary.md)"
