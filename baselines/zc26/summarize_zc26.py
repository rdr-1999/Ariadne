#!/usr/bin/env python3
"""Medians of ZC26's runs: python3 summarize_zc26.py [dir with p1_d<delta>_<i>.txt] (default: results/)."""
import os, re, statistics, sys

D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
REPORTED = {16: (17.29, 1.609), 32: (20.35, 1.805), 64: (23.30, 2.016), 128: (26.27, 2.206), 256: (29.37, 2.418)}
print("| delta | runs | MB (median) | s (median) | reported MB | reported s |")
print("|---|---|---|---|---|---|")
for dl in sorted(REPORTED):
    mb, s = [], []
    i = 1
    while os.path.exists(os.path.join(D, "p1_d%d_%d.txt" % (dl, i))):
        t = open(os.path.join(D, "p1_d%d_%d.txt" % (dl, i))).read()
        mb.append(float(re.search(r"Comm cost = ([0-9.]+) MB", t).group(1)))
        s.append(float(re.search(r"^end\s+([0-9.]+)", t, re.M).group(1)) / 1000)
        i += 1
    if mb:
        print("| %d | %d | %.2f | %.3f | %.2f | %.3f |" % (dl, len(mb), statistics.median(mb), statistics.median(s), *REPORTED[dl]))
