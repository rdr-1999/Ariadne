#!/usr/bin/env python3
"""Run the C++ parties against the reference model's parties (tools/ref/mfpsi_ref.py):
C++ sender vs Python receiver and Python sender vs C++ receiver, on several parameter sets.
Every session must complete and output exactly the pairs within distance delta (or within each sender
point's own radius, when the radii vary).
Usage: python3 tools/interop.py [build/party]   (needs gmpy2, like the reference model)"""
import os, random, subprocess, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref"))
from mfpsi_ref import *

exe = sys.argv[1] if len(sys.argv) > 1 else "build/party"

def gen_sets(prm, rng):
    U = 1 << prm.u
    Q = {tuple([0] * prm.d), tuple([U - 1] * prm.d)}
    while len(Q) < prm.M: Q.add(tuple(rng.randrange(U) for _ in range(prm.d)))
    Q = sorted(Q)
    if prm.var:                                    # a radius per sender point; plant within it
        Q = [q_ + (rng.choice(prm.radii),) for q_ in Q]
    W = set()
    for qv in rng.sample(Q, min(len(Q), max(1, prm.N // 2))):
        r = qv[prm.d] if prm.var else prm.delta
        W.add(tuple(min(U - 1, max(0, x + rng.randint(-r, r))) for x in qv[:prm.d]))
    while len(W) < prm.N: W.add(tuple(rng.randrange(U) for _ in range(prm.d)))
    return sorted(W)[:prm.N], Q

def config(prm, sid, role, pts, vals):
    R = prm.radii if prm.var else []
    lines = ["%d %d %d %d %d %d %d %d %d %s %d %s" % (prm.d, prm.u, prm.delta, prm.N, prm.M, int(prm.full), prm.beta, prm.lam_link,
                                                    len(prm.Lam), " ".join(map(str, prm.Lam)), len(R), " ".join(map(str, R))),
             sid.hex(), role, str(len(pts))]
    lines += [" ".join(map(str, p)) for p in pts]
    lines += [i2b(v, 32).hex() for v in vals]
    return "\n".join(lines) + "\n"

def run_pair(prm, seed, cpp_role):
    rng = random.Random(seed)
    W, Q = gen_sets(prm, rng)
    R = Receiver(prm, W, random.Random(seed + 1))
    S = Sender(prm, Q, random.Random(seed + 2))
    sid = H("sid", prm.enc() + bytes(rng.getrandbits(8) for _ in range(32)), 32)
    X = R.vole_inputs()
    (Dl, K), Mv = vole_dealer(prm, X, rng)
    with tempfile.NamedTemporaryFile("w", suffix=".cfg", delete=False) as f:
        if cpp_role == "S":
            f.write(config(prm, sid, "S", Q, Dl + [x for row in K for x in row]))
        else:
            f.write(config(prm, sid, "R", W, [x for row in X for x in row] + [x for row in Mv for x in row]))
        path = f.name
    p = subprocess.Popen([exe, path], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    send = lambda b: (p.stdin.write(b.hex() + "\n"), p.stdin.flush())
    def recv():
        l = p.stdout.readline().strip()
        if l.startswith("ABORT"): raise Abort("C++ " + l)
        return bytes.fromhex(l)
    try:
        if cpp_role == "S":                       # Python receiver
            m1 = recv(); m2 = R.msg2(sid, m1, Mv); send(m2)
            m3 = recv()
            if prm.full:
                send(R.msg4(m3)); out = R.finish(recv())
            else:
                R.msg4(m3); out = R.finish(b"")
        else:                                     # Python sender
            S.keygen(Dl, K)
            send(S.msg1(sid)); m2 = recv(); send(S.msg3(m2))
            if prm.full:
                m4 = recv(); send(S.msg5(m4))
            out = set()
            while True:
                l = p.stdout.readline().strip()
                if l == "END": break
                if l.startswith("ABORT"): raise Abort("C++ " + l)
                v = list(map(int, l.split()[1:])); out.add((v[0], tuple(v[1:])))
    finally:
        p.stdin.close(); p.wait(); os.unlink(path)
    return out == brute_force(prm, W, Q), len(brute_force(prm, W, Q))

cfgs = [dict(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=8), dict(d=2, u=10, delta=5, N=5, M=5, Lam=[0, 2], beta=2, lam_link=6),
        dict(d=3, u=6, delta=2, N=4, M=4, beta=2, lam_link=4), dict(d=2, u=10, delta=3, N=6, M=6, beta=3, full=False),
        dict(d=2, u=16, delta=9, N=5, M=7, Lam=[0, 2, 3], lam_link=5), dict(d=1, u=20, delta=40, N=6, M=6, Lam=[0, 3, 6], lam_link=4),
        dict(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=8, w=4), dict(d=2, u=16, delta=9, N=5, M=7, Lam=[0, 2, 3], lam_link=5, w=16),
        # a radius per sender point
        dict(d=2, u=10, delta=5, N=6, M=6, beta=3, lam_link=8, radii=[1, 2, 3, 4, 5]),
        dict(d=2, u=16, delta=9, N=5, M=7, Lam=[0, 2, 3], lam_link=5, radii=[2, 5, 9]),
        dict(d=2, u=10, delta=5, N=6, M=6, beta=3, full=False, radii=[1, 3, 5])]
ok = tot = 0
for i, kw in enumerate(cfgs):
    prm = Params(**kw)
    for role in ("S", "R"):
        good, nm = run_pair(prm, 1000 + i, role)
        tot += 1; ok += good
        print("[interop] %-62s C++ %s vs Python %s: %s (%d matches)" % (str(kw), "sender" if role == "S" else "receiver",
              "receiver" if role == "S" else "sender", "ok" if good else "MISMATCH", nm))
print("%d/%d interop sessions agree" % (ok, tot))
sys.exit(0 if ok == tot else 1)
