#!/usr/bin/env python3
"""Collect the RESULT lines of results/*.txt into the markdown tables of README.md.
   python3 tools/summarize.py [results-dir]
Communication is in MB = 2^20 bytes; times are seconds. "LAN" and "WAN" add the network model of
bench_protocol (10 Gbps / 0.02 ms RTT and 400 Mbps / 80 ms RTT) to the measured computation."""
import os, re, sys
from collections import OrderedDict

R = sys.argv[1] if len(sys.argv) > 1 else "results"
DELTAS = (16, 32, 64, 128, 256)
# Zhang and Cao, CCS 2026 (Pi^opprf, semi-honest), single thread, LAN: (MB, s) for delta = 16..256
ZC26 = {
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


def results(name):
    """RESULT lines of one file, as dicts (numbers converted)."""
    p = os.path.join(R, name)
    out = []
    if not os.path.exists(p):
        return out
    for line in open(p):
        if not line.startswith("RESULT "):
            continue
        r = {}
        for kv in line.split()[1:]:
            k, v = kv.split("=", 1)
            try:
                r[k] = int(v)
            except ValueError:
                try:
                    r[k] = float(v)
                except ValueError:
                    r[k] = v
        out.append(r)
    return out


def find(rows, **kw):
    for r in rows:
        if all(r.get(k) == v for k, v in kw.items()):
            return r
    return None


def lg(n):
    return n.bit_length() - 1 if n & (n - 1) == 0 else None


f2 = lambda v: "–" if v is None else ("%.2f" % v if v < 100 else "%.0f" % v)
f3 = lambda v: "–" if v is None else ("%.3f" % v if v < 10 else ("%.2f" % v if v < 100 else "%.0f" % v))
ratio = lambda a, b: "–" if a is None or b is None or b == 0 else "%.2f×" % (a / b)
out = []
emit = out.append

# 1. headline
H = results("headline.txt") + results("headline_u64.txt")
if H:
    emit("### Headline: d = 2, u = 32, δ = 32, N = M = 2^12\n")
    emit("| Variant | Threads | Protocol MB | VOLE MB | Total MB | Sender s | Receiver s | Compute s | LAN s | WAN s | Peak MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|")
    names = OrderedDict([
        (("lpn", "full", "uniform"), "Ariadne, LPN-based VOLE"),
        (("dealer", "full", "uniform"), "Ariadne, ideal F_bVOLE (no VOLE cost)"),
        (("lpn", "full", "clustered"), "Ariadne, clustered points"),
        (("lpn", "semi", "uniform"), "Semi-honest variant (no proofs, no edge check)"),
    ])
    for r in H:
        label = names.get((r["vole"], r["mode"], r["dist"]), "%s/%s/%s" % (r["vole"], r["mode"], r["dist"]))
        label += " (w=%d, %d keys%s)" % (r["w"], r["keys"], ", t=%d" % r["lpn_t"] if r["vole"] == "lpn" else "")
        if r["u"] != 32:
            label += ", u=%d" % r["u"]
        emit("| %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %d |" % (
            label, r["threads"], f3(r["proto_mb"]), f3(r["vole_mb"]), f3(r["comm_mb"]), f3(r["sender_s"]),
            f3(r["receiver_s"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"]), r["rss_mb"]))
    zc = ZC26[(12, 2)][1]
    emit("| ZC26, semi-honest (reported) | 1 | | | %s | | | | %s | | |" % (f3(zc[0]), f3(zc[1])))
    emit("")

# 2. the grid of Zhang and Cao
grid_rows = []
for k in (8, 12, 16):
    grid_rows += results("zc_2e%d.txt" % k)
if grid_rows:
    emit("### Against ZC26 (semi-honest), one thread, N = M, u = 32\n")
    emit("Each cell: Ariadne / ZC26, then the ratio. Ariadne's time is the LAN model (computation + 10 Gbps, 0.02 ms RTT).\n")
    emit("| N = M | d | δ | Ariadne MB | ZC26 MB | MB ratio | Ariadne LAN s | ZC26 s | time ratio | Ariadne WAN s | protocol MB + VOLE MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|")
    for k in (8, 12, 16):
        for d in (2, 3, 4):
            for i, dl in enumerate(DELTAS):
                r = find(grid_rows, N=1 << k, M=1 << k, d=d, delta=dl, threads=1)
                if r is None:
                    continue
                zm, zt = ZC26[(k, d)][i]
                emit("| 2^%d | %d | %d | %s | %s | %s | %s | %s | %s | %s | %s + %s |" % (
                    k, d, dl, f3(r["comm_mb"]), f3(zm), ratio(r["comm_mb"], zm), f3(r["lan_s"]), f3(zt),
                    ratio(r["lan_s"], zt), f3(r["wan_s"]), f3(r["proto_mb"]), f3(r["vole_mb"])))
    emit("")

# 2b. key groups
KG = results("keys.txt")
if KG:
    emit("### Key groups w (u = 32, δ = 32, d = 2, one thread)\n")
    emit("w = 1: one VOLE key per position, DDH only. w > 1: d·⌈u/w⌉ keys, (2^w − 1)-power DDH.\n")
    emit("| N = M | w | VOLE keys | Protocol MB | VOLE MB | Total MB | Compute s | LAN s | WAN s |")
    emit("|---|---|---|---|---|---|---|---|---|")
    for r in KG:
        n = lg(r["N"])
        emit("| %s | %d | %d | %s | %s | %s | %s | %s | %s |" % ("2^%d" % n if n is not None else r["N"], r["w"], r["keys"], f3(r["proto_mb"]),
             f3(r["vole_mb"]), f3(r["comm_mb"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"])))
    emit("")

# 3. level sets
L = results("levels.txt")
if L:
    emit("### Level sets Λ (d = 2, u = 32, δ = 32, N = M = 2^12, one thread)\n")
    emit("| Λ | Protocol MB | VOLE MB | Total MB | Compute s | LAN s | WAN s |")
    emit("|---|---|---|---|---|---|---|")
    for r in L:
        emit("| {%s} | %s | %s | %s | %s | %s | %s |" % (r["lam"], f3(r["proto_mb"]), f3(r["vole_mb"]), f3(r["comm_mb"]),
                                                     f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"])))
    emit("")

# 4. threads
T = results("threads.txt")
if T:
    emit("### Multi-threaded runs\n")
    emit("| d | δ | N = M | Threads | Total MB | Sender s | Receiver s | Compute s | LAN s | WAN s | Peak MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in T:
        n = lg(r["N"])
        emit("| %d | %d | %s | %d | %s | %s | %s | %s | %s | %s | %d |" % (
            r["d"], r["delta"], "2^%d" % n if n is not None else r["N"], r["threads"], f3(r["comm_mb"]),
            f3(r["sender_s"]), f3(r["receiver_s"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"]), r["rss_mb"]))
    emit("")

# 5. unbalanced sets, including the setting of GRS23
U = results("unbalanced.txt") + results("grs23.txt")
if U:
    emit("### Unbalanced sets (N = receiver's points, M = sender's points)\n")
    emit("| d | u | δ | N | M | Threads | Protocol MB | VOLE MB | Total MB | Compute s | LAN s | WAN s | Peak MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in U:
        emit("| %d | %d | %d | %d | %d | %d | %s | %s | %s | %s | %s | %s | %d |" % (
            r["d"], r["u"], r["delta"], r["N"], r["M"], r["threads"], f3(r["proto_mb"]), f3(r["vole_mb"]),
            f3(r["comm_mb"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"]), r["rss_mb"]))
    emit("")

bad = [n for n in sorted(os.listdir(R)) if n.endswith(".txt") and re.search(r"MISMATCH|check=MISMATCH", open(os.path.join(R, n)).read())] if os.path.isdir(R) else []
if bad:
    emit("**WARNING: a mismatch was reported in %s.**" % ", ".join(bad))
print("\n".join(out) if out else "no results in %s/" % R)
