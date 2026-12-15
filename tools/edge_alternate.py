#!/usr/bin/env python3
# Summary of tools/edge_alternate.sh: the edge check and the whole of M4 (which the sender can time), on
# clustered against uniform points, for the fixed schedule and the earlier one (edge=fast).
#   python3 tools/edge_alternate.py results/edge_alternate.txt
# For each schedule: medians and ranges over all sessions; per round, the gap between the clustered and
# the uniform process (medians of their sessions); and a permutation test on the process medians
# (two-sided, 20,000 relabellings, fixed seed).
import random, re, statistics, sys

def parse(path):
    runs = []  # (round, edge, dist, edge-check times, M4 times, all sessions checked)
    text = open(path).read()
    for part in re.split(r"^## ", text, flags=re.M)[1:]:
        m = re.match(r"round (\d+) edge=(\w+) dist=(\w+) seed=(\d+)", part)
        if not m: continue
        edge = [float(x) for x in re.findall(r"edge check ([\d.]+) s\n", part)]
        m4 = [float(x) for x in re.findall(r"M4 \(R\)\s+wall\s+([\d.]+) s", part)]
        res = re.findall(r"^RESULT .*", part, flags=re.M)
        ok = len(res) == 1 and "check=ok" in res[0] and len(edge) == len(m4) and len(edge) > 0
        runs.append((int(m.group(1)), m.group(2), m.group(3), edge, m4, ok))
    return runs

def perm_p(a, b, n=20000, seed=1):
    obs = abs(statistics.mean(a) - statistics.mean(b)); pool = a + b; k = len(a); rng = random.Random(seed); hit = 0
    for _ in range(n):
        rng.shuffle(pool)
        if abs(statistics.mean(pool[:k]) - statistics.mean(pool[k:])) >= obs - 1e-12: hit += 1
    return (hit + 1) / (n + 1)

def main():
    runs = parse(sys.argv[1] if len(sys.argv) > 1 else "results/edge_alternate.txt")
    bad = [r for r in runs if not r[5]]
    rounds = sorted({r[0] for r in runs})
    print("%d processes in %d rounds; %d failed or incomplete%s" % (len(runs), len(rounds), len(bad), "" if not bad else ": " + ", ".join("round %d %s %s" % r[:3] for r in bad)))
    for edge, name in (("fixed", "fixed schedule (default)"), ("fast", "earlier schedule (edge=fast)")):
        for idx, what in ((3, "edge check"), (4, "M4, which the sender can time")):
            sel = {d: [r for r in runs if r[1] == edge and r[2] == d and r[5]] for d in ("clustered", "uniform")}
            if not sel["clustered"] or not sel["uniform"]: continue
            allv = {d: [x for r in sel[d] for x in r[idx]] for d in sel}
            med = {d: [statistics.median(r[idx]) for r in sel[d]] for d in sel}
            print("\n%s, %s:" % (what, name))
            for d in ("clustered", "uniform"):
                print("  %-9s median %.3f s, %.3f-%.3f s over %d sessions in %d processes" % (d, statistics.median(allv[d]), min(allv[d]), max(allv[d]), len(allv[d]), len(sel[d])))
            gaps = []
            for rd in rounds:
                c = [statistics.median(r[idx]) for r in sel["clustered"] if r[0] == rd]
                u = [statistics.median(r[idx]) for r in sel["uniform"] if r[0] == rd]
                if c and u: gaps.append(100 * (c[0] / u[0] - 1))
            up = sum(g > 0 for g in gaps)
            print("  clustered / uniform - 1 per round: %s" % ", ".join("%+.1f%%" % g for g in gaps))
            print("  clustered slower in %d of %d rounds; median gap %+.2f%% (%+.2f%% to %+.2f%%); overall medians differ by %+.2f%%" % (
                up, len(gaps), statistics.median(gaps), min(gaps), max(gaps), 100 * (statistics.median(allv["clustered"]) / statistics.median(allv["uniform"]) - 1)))
            print("  permutation test on the process medians: p = %.3f" % perm_p(med["clustered"], med["uniform"]))

if __name__ == "__main__":
    main()
