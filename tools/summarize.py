#!/usr/bin/env python3
"""Collect the RESULT lines of results/*.txt into the markdown tables of README.md.
   python3 tools/summarize.py [results-dir] [zc26-dir]
Communication is in MB = 2^20 bytes; times are seconds. "LAN" and "WAN" add the network model of
bench_protocol (10 Gbps / 0.02 ms RTT and 400 Mbps / 80 ms RTT) to the measured computation.
With zc26-dir, the outputs of baselines/zc26/run_zc26_grid.sh and run_zc26_net.sh on the same machine
(for paper-results/: baselines/zc26/results), ZC26's columns are the medians of its own code;
without it, they are the values that ZC26 reports, measured on another machine."""
import os, re, statistics, sys
from collections import OrderedDict

R = sys.argv[1] if len(sys.argv) > 1 else "results"
ZD = sys.argv[2] if len(sys.argv) > 2 else None
DELTAS = (16, 32, 64, 128, 256)
# Zhang et al., CCS 2026 (Pi^opprf, semi-honest), single thread, LAN: (MB, s) for delta = 16..256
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


# ZC26 on the same machine: medians over the sessions of its code (party 1 prints "Comm cost" and "end")
def zc_runs(pattern):
    mb, s, i = [], [], 1
    while ZD and os.path.exists(os.path.join(ZD, pattern % i)):
        t = open(os.path.join(ZD, pattern % i)).read()
        mb.append(float(re.search(r"Comm cost = ([0-9.]+) MB", t).group(1)))
        s.append(float(re.search(r"^end\s+([0-9.]+)", t, re.M).group(1)) / 1000)
        i += 1
    return (statistics.median(mb), statistics.median(s), len(mb)) if mb else None


ZC_SAME = {}
for (k, d) in ZC26:
    for dl in DELTAS:
        m = zc_runs("grid_mm%d_d%d_%d_%%d.txt" % (k, d, dl))
        if m:
            ZC_SAME[(k, d, dl)] = m
ZC_NET = {}
for net in ("lan", "wan"):
    for k in (8, 12):
        m = zc_runs("net_%s_mm%d_%%d.txt" % (net, k))
        if m:
            ZC_NET[(net, k)] = m
ZC_SRC = "its code on this machine, median" if ZC_SAME else "reported"


def zc_cell(k, d, i):
    """(MB, s) of ZC26 for N = M = 2^k, dimension d and the i-th delta: same machine if available."""
    m = ZC_SAME.get((k, d, DELTAS[i]))
    return (m[0], m[1]) if m else ZC26[(k, d)][i]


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


def grid_src():
    rows = []
    for k in (8, 12, 16):
        rows += results("zc_2e%d.txt" % k)
    return rows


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
    zc = zc_cell(12, 2, 1)
    lan, wan = ZC_NET.get(("lan", 12)), ZC_NET.get(("wan", 12))
    if ZC_SAME:
        emit("| ZC26, semi-honest (its code on this machine%s) | 1 | | | %s | | | | %s | %s | |" % (
            "; LAN and WAN emulated" if lan and wan else "", f3(zc[0]), f3(lan[1] if lan else zc[1]), f3(wan[1]) if wan else ""))
    else:
        emit("| ZC26, semi-honest (reported) | 1 | | | %s | | | | %s | | |" % (f3(zc[0]), f3(zc[1])))
    emit("")

# 1b. the edge check's schedule (Section 7, M4): the fixed schedule (default) against the earlier one
E = [r for r in H if r["vole"] == "lpn" and r["mode"] == "full" and r["w"] == 16 and r["lpn_t"] == 128 and r["threads"] == 1 and r["u"] == 32] + results("edge.txt")
if any(r.get("edge") == "fast" for r in E):
    emit("### The receiver's edge check (d = 2, δ = 32, N = M = 2^12, one thread)\n")
    emit("fixed: the same work for every input (default); fast: jobs follow the classes, so M4's duration depends on the input.\n")
    emit("| Edge check | Points | Edge check s | Receiver s | Compute s | LAN s |")
    emit("|---|---|---|---|---|---|")
    for r in E:
        emit("| %s | %s | %s | %s | %s | %s |" % (r.get("edge", "fast"), r["dist"], f3(r.get("edge_s")), f3(r["receiver_s"]), f3(r["compute_s"]), f3(r["lan_s"])))
    emit("")

# 1b'. the sender's table (Section 7, M5): the fixed-work build (default) against the earlier one
TB = [r for r in H if r["vole"] == "lpn" and r["mode"] == "full" and r["w"] == 16 and r["lpn_t"] == 128 and r["threads"] == 1 and r["u"] == 32 and r["dist"] == "uniform"] + results("table.txt")
if any(r.get("table") == "fast" for r in TB):
    emit("### The sender's table (d = 2, δ = 32, N = M = 2^12, one thread)\n")
    emit("fixed: f_max^d slots per point, the same work for every input (default); fast: the work follows the covers, "
         "so M5's duration depends on how the sender's points sit on the dyadic grid. aligned / misaligned: every sender "
         "coordinate where its cover has the fewest / the most cells.\n")
    emit("| Table | Sender's points | M5 s | Sender s | Compute s | LAN s |")
    emit("|---|---|---|---|---|---|")
    for r in TB:
        emit("| %s | %s | %s | %s | %s | %s |" % (r.get("table", "fixed"), r["dist"], f3(r.get("m5_s")), f3(r["sender_s"]), f3(r["compute_s"]), f3(r["lan_s"])))
    emit("")

# 1c. small distances, and the two simpler designs of baselines/oprf (results/baselines.txt)
S = results("smalldelta.txt")
BL = results("baselines.txt")
if S or BL:
    emit("### Small distances and two simpler designs (d = 2, u = 32, N = M = 2^12, one thread)\n")
    emit("Ariadne with Λ = {0} is ball expansion with Ariadne's OPRF; expand and covers come from baselines/oprf (volePSI's RR22 OPRF).\n")
    emit("| Design | δ | Λ | MB | Compute s | LAN s | WAN s |")
    emit("|---|---|---|---|---|---|---|")
    rows = [("Ariadne", r) for r in S] + [("Ariadne", r) for r in grid_src() if r["d"] == 2 and r["N"] == 4096 and r["delta"] in (16, 32)] if S else []
    for name, r in sorted(rows, key=lambda x: (str(x[1]["lam"]) == "0", x[1]["delta"])):
        emit("| %s | %d | {%s} | %s | %s | %s | %s |" % (name, r["delta"], r["lam"], f3(r["comm_mb"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"])))
    for r in BL:
        if r["d"] == 2 and r["N"] == 4096 and r["u"] == 32 and r["dist"] == "uniform":
            emit("| %s | %d | %s | %s | %s | %s | %s |" % ("expansion, malicious OPRF" if r["design"] == "expand" else "covers, semi-honest OPRF", r["delta"],
                 "–" if r["design"] == "expand" else "{%s}" % r["lam"], f3(r["comm_mb"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"])))
    emit("")
if BL:
    emit("### All runs of baselines/oprf\n")
    emit("| Design | d | u | δ | N | M | Points | OPRF queries | Table entries | MB | Flights | Sender s | Receiver s | Compute s | LAN s | WAN s | Peak MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in BL:
        emit("| %s | %d | %d | %d | %d | %d | %s | %d | %d | %s | %d | %s | %s | %s | %s | %s | %d |" % (r["design"], r["d"], r["u"], r["delta"], r["N"], r["M"], r["dist"],
             r["queries"], r["entries"], f3(r["comm_mb"]), r["flights"], f3(r["sender_s"]), f3(r["receiver_s"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"]), r["rss_mb"]))
    emit("")

# 2. the grid of Zhang et al. (ZC26)
grid_rows = []
for k in (8, 12, 16):
    grid_rows += results("zc_2e%d.txt" % k)
if grid_rows:
    emit("### Against ZC26 (semi-honest), one thread, N = M, u = 32\n")
    emit("Each cell: Ariadne / ZC26, then the ratio. Ariadne's time is the LAN model (computation + 10 Gbps, 0.02 ms RTT); ZC26's values are %s.\n" % ZC_SRC)
    emit("| N = M | d | δ | Ariadne MB | ZC26 MB | MB ratio | Ariadne LAN s | ZC26 s | time ratio | Ariadne WAN s | protocol MB + VOLE MB |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|")
    for k in (8, 12, 16):
        for d in (2, 3, 4):
            for i, dl in enumerate(DELTAS):
                r = find(grid_rows, N=1 << k, M=1 << k, d=d, delta=dl, threads=1)
                if r is None:
                    continue
                zm, zt = zc_cell(k, d, i)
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

# 5b. a radius per sender point (tools/radii.sh)
RA = results("radii.txt")
if RA:
    emit("### A radius per sender point (d = 2, u = 32, N = M = 2^12, one thread)\n")
    emit("R: the allowed radii (δ = max R). Each point's radius is drawn uniformly from R, or is the same for every point "
         "(min, max, or worst: the radius with the largest cover). f: the largest cover per side over R; every point "
         "fills f^2 table slots (f = 7 for one radius, δ = 32).\n")
    emit("| δ | R | Radius per point | Points | f | Protocol MB | Total MB | Sender s | M5 s | Receiver s | Compute s | LAN s | WAN s |")
    emit("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in RA:
        pts = r["dist"] + (", semi-honest" if r["mode"] == "semi" else "")
        emit("| %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            r["delta"], "{%s}" % r["radii"] if "radii" in r else "δ only", r.get("rchoice", "–"), pts, r.get("f", "–"),
            f3(r["proto_mb"]), f3(r["comm_mb"]), f3(r["sender_s"]), f3(r["m5_s"]) if r["mode"] == "full" else "–",
            f3(r["receiver_s"]), f3(r["compute_s"]), f3(r["lan_s"]), f3(r["wan_s"])))
    emit("")

# 6. two processes over TCP behind tc netem (tools/run_net.sh): measured against the model
NT = results("net.txt")
if NT:
    emit("### Two processes over TCP, emulated network (tc netem on lo), one thread per party\n")
    emit("Model: the computation of this run plus bytes/bandwidth and RTT/2 per flight (bench_protocol's model).\n")
    if ZC_NET:
        emit("ZC26: its code under the same emulation (baselines/zc26/run_zc26_net.sh), median.\n")
    emit("| Network | N = M | VOLE | MB | Flights | Measured s | Model s | Measured / model |%s" % (" ZC26 MB | ZC26 s |" if ZC_NET else ""))
    emit("|---|---|---|---|---|---|---|---|%s" % ("---|---|" if ZC_NET else ""))
    for r in NT:
        n = lg(r["N"])
        net = "LAN" if r["model_bw"] >= 1e9 else "WAN"
        z = ZC_NET.get((net.lower(), n))
        emit("| %s | %s | %s | %s | %d | %s | %s | %s |%s" % (net, "2^%d" % n if n is not None else r["N"], r["vole"], f3(r["comm_mb"]), r["flights"],
             f3(r["measured_s"]), f3(r["model_s"]), ratio(r["measured_s"], r["model_s"]),
             (" %s | %s |" % (f3(z[0]), f3(z[1])) if z else " | |") if ZC_NET else ""))
    emit("")

bad = [n for n in sorted(os.listdir(R)) if n.endswith(".txt") and re.search(r"MISMATCH|check=MISMATCH", open(os.path.join(R, n)).read())] if os.path.isdir(R) else []
if bad:
    emit("**WARNING: a mismatch was reported in %s.**" % ", ".join(bad))
print("\n".join(out) if out else "no results in %s/" % R)
