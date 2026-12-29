#!/bin/sh
# ZC26's code on its whole benchmark grid (its Table 2) on this machine, so that every cell of the
# paper's Table 7 compares runs on one machine: N = M = 2^8, 2^12, 2^16; d = 2, 3, 4; delta = 16..256;
# one thread per party, each party on its own core, over localhost without network emulation.
# Run from ZC26's build directory (about 1.5 hours with the default repetitions):
#   cd /path/to/SK-Apart-FPSI/build && sh /path/to/ariadne/baselines/zc26/run_zc26_grid.sh [reps8] [reps12] [reps16]
# Outputs grid_mm<k>_d<d>_<delta>_<i>.txt (party 1); summarize with
#   python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py . grid
set -e
[ -x ./l_infty_opprf_based_proto ] || { echo "run this from ZC26's build directory"; exit 1; }
R8=${1:-10}; R12=${2:-5}; R16=${3:-3}
export OMP_NUM_THREADS=1
for mm in 8 12 16; do
  case $mm in 8) R=$R8 ;; 12) R=$R12 ;; *) R=$R16 ;; esac
  for d in 2 3 4; do
    for dl in 16 32 64 128 256; do
      for i in $(seq 1 $R); do
        taskset -c 0 ./l_infty_opprf_based_proto -r 0 -mm $mm -d $d -delta $dl > grid_mm${mm}_d${d}_${dl}_p0_$i.txt 2>&1 &
        taskset -c 2 ./l_infty_opprf_based_proto -r 1 -mm $mm -d $d -delta $dl > grid_mm${mm}_d${d}_${dl}_$i.txt 2>&1
        wait
      done
    done
  done
done
echo "done; summarize with: python3 $(dirname "$0")/summarize_zc26.py . grid"
