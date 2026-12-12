#!/bin/sh
# Runs the OPPRF-based protocol of ZC26 (Zhang et al., CCS 2026) on this machine, as in Section 9:
# N = M = 2^12, d = 2, delta = 16..256, 10 sessions each, one thread per party, each party on its
# own core, no network emulation. Run from ZC26's build directory:
#   cd /path/to/SK-Apart-FPSI/build && sh /path/to/ariadne/baselines/zc26/run_zc26.sh
# Outputs p0_d<delta>_<i>.txt (party 0, empty) and p1_d<delta>_<i>.txt ("Comm cost" and "end" time).
set -e
[ -x ./l_infty_opprf_based_proto ] || { echo "run this from ZC26's build directory"; exit 1; }
export OMP_NUM_THREADS=1
for dl in 16 32 64 128 256; do
  for i in 1 2 3 4 5 6 7 8 9 10; do
    taskset -c 0 ./l_infty_opprf_based_proto -r 0 -mm 12 -d 2 -delta $dl > p0_d${dl}_$i.txt 2>&1 &
    taskset -c 2 ./l_infty_opprf_based_proto -r 1 -mm 12 -d 2 -delta $dl > p1_d${dl}_$i.txt 2>&1
    wait
  done
done
echo "done; summarize with: python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py ."
