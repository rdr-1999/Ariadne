#!/usr/bin/env python3
"""Compare the C++ Params structure with the reference model's for many parameter sets."""
import itertools, subprocess, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "ref"))
from mfpsi_ref import Params

def py_dump(d, u, delta, N, M, full, beta, lam, Lam, R=None):
    P = Params(d, u, delta, N, M, Lam=Lam or None, beta=beta or None, lam_link=None if lam < 0 else lam, full=full, radii=R)
    out = ["beta %d lam_link %d n_c %d f_max %d M_prime %d n_nodes %d classes %d dleq %d" % (P.beta, P.lam_link, P.n_c, P.f_max, P.M_prime, P.n_nodes, len(P.classes), len(P.dleq))]
    out.append("segs" + "".join(" %d,%d" % s for s in P.segs))
    for plen, parent, edge in P.nodes:
        par = -2 if parent is None else parent
        ej, ek = (-1, -1) if edge is None else edge
        out.append("node" + "".join(" %d" % x for x in plen) + " | %d | %d %d" % (par, ej, ek))
    out.append("fine" + "".join(" (%s)%d" % ("".join(str(x) for x in r), P.fine_id[r]) for r in P.ranks))
    out.append("enc " + P.enc().hex())
    return "\n".join(out)

exe = sys.argv[1] if len(sys.argv) > 1 else "build/dump_params"
cfgs = [(2, 10, 3, 6, 6, 1, 3, 8, []), (2, 10, 5, 5, 5, 1, 2, 6, [0, 2]), (2, 9, 6, 4, 5, 1, 4, 4, [0, 1, 3]),
        (3, 6, 2, 4, 4, 1, 2, 4, []), (2, 10, 3, 6, 6, 0, 3, -1, []),
        (2, 32, 32, 4096, 4096, 1, 0, -1, [0, 1, 2, 3, 4, 5]), (2, 32, 32, 4096, 4096, 1, 0, -1, []),
        (2, 32, 16, 256, 256, 1, 0, -1, []), (3, 32, 32, 4096, 4096, 1, 0, -1, [0, 2, 4]),
        (2, 33, 30, 1000000, 2700, 1, 0, -1, [0, 3]), (2, 32, 256, 65536, 65536, 1, 0, -1, [0, 2, 4, 6, 8]),
        (1, 16, 7, 10, 10, 1, 0, -1, [0, 3]), (4, 20, 9, 100, 100, 1, 0, -1, [0, 2, 4]),
        # a radius per sender point, from R
        (2, 10, 5, 6, 6, 1, 3, 8, [], list(range(1, 6))), (3, 6, 3, 6, 4, 1, 2, 4, [], list(range(0, 4))),
        (2, 32, 32, 4096, 4096, 1, 0, -1, [0, 1, 2, 3, 4, 5], list(range(1, 33))),
        (2, 32, 32, 4096, 4096, 1, 0, -1, [0, 1, 2, 3, 4, 5], [8, 16, 32]), (2, 10, 5, 6, 6, 0, 3, -1, [], [1, 3, 5]),
        (2, 32, 256, 4096, 4096, 1, 0, -1, [0, 2, 4, 6, 8], [16, 64, 256])]
ok = 0
for c in cfgs:
    args = [str(x) for x in c[:8]] + [str(x) for x in c[8]] + (["R=" + ",".join(map(str, c[9]))] if len(c) > 9 else [])
    a = subprocess.run([exe] + args, capture_output=True, text=True, check=True).stdout.strip()
    b = py_dump(*c)
    if a != b:
        print("MISMATCH", c)
        for la, lb in zip(a.split("\n"), b.split("\n")):
            if la != lb: print(" c++:", la[:200]); print(" py :", lb[:200]); break
    else:
        ok += 1
print("%d/%d parameter sets agree with the reference model" % (ok, len(cfgs)))
sys.exit(0 if ok == len(cfgs) else 1)
