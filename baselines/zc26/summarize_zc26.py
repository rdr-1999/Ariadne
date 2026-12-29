#!/usr/bin/env python3
"""Medians of ZC26's runs, next to the values that ZC26 reports.
   python3 summarize_zc26.py [dir] [grid]   the whole grid of run_zc26_grid.sh (grid_mm<k>_d<d>_<delta>_<i>.txt)
   python3 summarize_zc26.py [dir] net      the emulated-network runs of run_zc26_net.sh (net_<lan|wan>_mm<k>_<i>.txt)
dir defaults to results/ next to this script, which holds the outputs behind the paper."""
import os, re, statistics, sys

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
NET = len(sys.argv) > 2 and sys.argv[2] == "net"
GRID = not NET
# ZC26's Table 2 (LAN, one thread): (MB, s) for delta = 16, 32, 64, 128, 256
TABLE2 = {
    (8, 2): [(1.914, .385), (2.060, .387), (2.237, .401), (2.389, .421), (2.569, .439)],
    (8, 3): [(3.411, .426), (3.856, .452), (4.499, .565), (4.919, .616), (5.387, .642)],
    (8, 4): [(7.089, .659), (8.202, .695), (9.361, .755), (10.92, .894), (11.91, .937)],
    (12, 2): [(17.29, 1.609), (20.35, 1.805), (23.30, 2.016), (26.27, 2.206), (29.37, 2.418)],
    (12, 3): [(41.73, 3.036), (49.19, 3.577), (56.85, 4.144), (64.69, 4.651), (72.51, 5.302)],
    (12, 4): [(98.62, 6.901), (117.3, 8.091), (135.4, 9.477), (155.1, 10.87), (173.7, 12.36)],
    (16, 2): [(264.9, 23.58), (312.6, 27.50), (360.6, 32.96), (409.0, 36.69), (456.8, 40.11)],
    (16, 3): [(657.6, 55.64), (778.4, 68.78), (899.6, 78.20), (1025, 90.56), (1149, 102.3)],
    (16, 4): [(1568, 140.3), (1866, 170.0), (2166, 200.9), (2467, 233.9), (2767, 268.9)],
}


def read(path):
    t = open(path).read()
    mb = float(re.search(r"Comm cost = ([0-9.]+) MB", t).group(1))
    s = float(re.search(r"^end\s+([0-9.]+)", t, re.M).group(1)) / 1000
    return mb, s


def runs(pattern):
    mb, s = [], []
    i = 1
    while os.path.exists(os.path.join(D, pattern % i)):
        a, b = read(os.path.join(D, pattern % i))
        mb.append(a); s.append(b); i += 1
    return mb, s


if GRID:
    print("| N = M | d | delta | runs | MB (median) | s (median) | reported MB | reported s |")
    print("|---|---|---|---|---|---|---|---|")
    for (mm, d), cells in sorted(TABLE2.items()):
        for i, dl in enumerate((16, 32, 64, 128, 256)):
            mb, s = runs("grid_mm%d_d%d_%d_%%d.txt" % (mm, d, dl))
            if mb:
                print("| 2^%d | %d | %d | %d | %.2f | %.3f | %.2f | %.3f |" % (mm, d, dl, len(mb), statistics.median(mb), statistics.median(s), *cells[i]))
elif NET:
    # ZC26's Table 4 (WAN, 400 Mbit/s, 80 ms) and Table 2 (LAN) at d = 2, delta = 32
    REPORTED = {("lan", 8): (2.060, 0.387), ("lan", 12): (20.35, 1.805), ("wan", 8): (2.060, 2.135), ("wan", 12): (20.35, 4.321)}
    print("| network | N = M | runs | MB (median) | s (median) | reported MB | reported s |")
    print("|---|---|---|---|---|---|---|")
    for (net, mm), rep in sorted(REPORTED.items()):
        mb, s = runs("net_%s_mm%d_%%d.txt" % (net, mm))
        if mb:
            print("| %s | 2^%d | %d | %.2f | %.3f | %.2f | %.3f |" % (net, mm, len(mb), statistics.median(mb), statistics.median(s), *rep))
