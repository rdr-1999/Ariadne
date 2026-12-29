#!/bin/sh
# ZC26's code behind the same emulated LAN and WAN as Ariadne's two-process runs (tools/run_net.sh):
# N = M = 2^8 and 2^12, d = 2, delta = 32, one thread per party, each party on its own core. Needs root
# for tc. Run from ZC26's build directory:
#   cd /path/to/SK-Apart-FPSI/build && sudo sh /path/to/ariadne/baselines/zc26/run_zc26_net.sh [reps]
# Outputs net_<lan|wan>_mm<8|12>_<i>.txt (party 1: "Comm cost" and "end"); summarize with
#   python3 /path/to/ariadne/baselines/zc26/summarize_zc26.py . net
set -e
[ -x ./l_infty_opprf_based_proto ] || { echo "run this from ZC26's build directory"; exit 1; }
[ "$(id -u)" = 0 ] || { echo "run with sudo (tc needs root)"; exit 1; }
REPS=${1:-10}
NETEM=$(dirname "$0")/../../tools/netem.sh
trap 'sh $NETEM off >/dev/null 2>&1 || true' EXIT INT TERM
export OMP_NUM_THREADS=1
for NET in lan wan; do
  sh $NETEM $NET >/dev/null
  for mm in 8 12; do
    for i in $(seq 1 $REPS); do
      taskset -c 0 ./l_infty_opprf_based_proto -r 0 -mm $mm -d 2 -delta 32 > net_${NET}_mm${mm}_p0_$i.txt 2>&1 &
      taskset -c 2 ./l_infty_opprf_based_proto -r 1 -mm $mm -d 2 -delta 32 > net_${NET}_mm${mm}_$i.txt 2>&1
      wait
    done
  done
done
sh $NETEM off >/dev/null
[ -n "$SUDO_USER" ] && chown "$SUDO_USER" net_*.txt 2>/dev/null || true
echo "done; summarize with: python3 $(dirname "$0")/summarize_zc26.py . net"
