#!/bin/sh
# Two-process runs of Ariadne behind the emulated LAN and WAN (tools/netem.sh), to check the network
# model of bench_protocol against TCP. Needs root for tc; writes results/net.txt.
#   sudo sh tools/run_net.sh [reps]
# Each party is its own process on its own core (cpus=0:2), one thread, as in the runs of ZC26's code
# (baselines/zc26/run_zc26_net.sh), which should run under the same emulation.
set -e
REPS=${1:-5}
OUT=${OUT:-results}
mkdir -p $OUT
[ -x ./build/bench_net ] || { echo "run make first"; exit 1; }
[ "$(id -u)" = 0 ] || { echo "run with sudo (tc needs root)"; exit 1; }
F=$OUT/net.txt
rm -f $F
trap 'sh tools/netem.sh off >/dev/null 2>&1 || true' EXIT INT TERM
for NET in lan wan; do
  sh tools/netem.sh $NET >/dev/null
  if [ $NET = lan ]; then MODEL="bw=10e9 rtt=0.00002"; else MODEL="bw=400e6 rtt=0.08"; fi
  echo "# network: $NET (tc netem on lo)" >> $F
  for S in 2^8 2^12; do
    ./build/bench_net 2 32 32 $S $S 1 $REPS cpus=0:2 $MODEL >> $F
  done
  ./build/bench_net 2 32 32 2^12 2^12 1 $REPS cpus=0:2 vole=dealer $MODEL >> $F
done
sh tools/netem.sh off >/dev/null
[ -n "$SUDO_USER" ] && chown -R "$SUDO_USER" "$OUT" 2>/dev/null || true
grep RESULT $F | sed 's/.*N=\([0-9]*\).*vole=\([a-z]*\).*comm_mb=\([0-9.]*\).*measured_s=\([0-9.]*\).*model_s=\([0-9.]*\).*model_bw=\([0-9]*\).*check=\([a-z]*\)/N=\1 vole=\2 MB=\3 measured=\4 s model=\5 s bw=\6 \7/'
echo "results in $F"
