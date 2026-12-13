#!/bin/sh
# Emulate the networks of ZC26 (Zhang et al., CCS 2026) on the loopback device, for bench_net and
# for ZC26's own code (baselines/zc26/run_zc26_net.sh). Needs root.
#   sudo sh tools/netem.sh lan    10 Gbit/s, 0.02 ms round trip
#   sudo sh tools/netem.sh wan    400 Mbit/s, 80 ms round trip
#   sudo sh tools/netem.sh off    remove the emulation and restore the TCP buffer limits
#   sh tools/netem.sh show
# Every packet on lo passes the qdisc once, so a delay of half the round trip gives the round trip;
# both directions share the rate. The emulation slows every program that uses localhost, so run it
# on an otherwise idle machine and turn it off afterwards.
set -e
SAVE=/tmp/ariadne-netem-sysctl.txt
case "$1" in
  lan) D=0.01ms; R=10gbit ;;
  wan) D=40ms; R=400mbit ;;
  off)
    tc qdisc del dev lo root 2>/dev/null || true
    if [ -f $SAVE ]; then sysctl -q -p $SAVE; rm -f $SAVE; fi
    echo "netem removed"; exit 0 ;;
  show) tc qdisc show dev lo; sysctl net.core.rmem_max net.core.wmem_max net.ipv4.tcp_rmem net.ipv4.tcp_wmem; exit 0 ;;
  *) echo "usage: sudo sh tools/netem.sh lan|wan|off|show"; exit 2 ;;
esac
[ "$(id -u)" = 0 ] || { echo "run with sudo"; exit 1; }
if [ ! -f $SAVE ]; then
  for k in net.core.rmem_max net.core.wmem_max net.ipv4.tcp_rmem net.ipv4.tcp_wmem; do echo "$k = $(sysctl -n $k)"; done > $SAVE
fi
# the WAN's bandwidth-delay product is 400 Mbit/s x 80 ms = 4 MB: allow TCP windows well above it
sysctl -q -w net.core.rmem_max=268435456 net.core.wmem_max=268435456
sysctl -q -w net.ipv4.tcp_rmem="4096 131072 268435456" net.ipv4.tcp_wmem="4096 131072 268435456"
tc qdisc del dev lo root 2>/dev/null || true
tc qdisc add dev lo root netem delay $D rate $R limit 1000000
echo "netem on lo: delay $D each way, rate $R"
tc qdisc show dev lo
