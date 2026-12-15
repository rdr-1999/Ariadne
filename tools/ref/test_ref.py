"""Tests for the mFPSI v1 reference model: covers, honest sessions vs brute force, attacks."""
import random, time, itertools
from mfpsi_ref import *

t_start = time.time()

# ------------------------------------------------------------------ S4 cover algorithm
def dp_min(a, b, Lam):
    best = {b + 1: 0}
    for x in range(b, a - 1, -1):
        best[x] = min(1 + best[x + (1 << l)] for l in Lam
                      if x % (1 << l) == 0 and x + (1 << l) - 1 <= b)
    return best[a]

rng = random.Random(11)
u = 10
n_int = 0
for Lam in ([0], [0, 1], [0, 2], [0, 1, 3], [0, 2, 3], [0, 1, 2, 3, 4], [0, 3, 5]):
    for _ in range(1500):
        a = rng.randrange(1 << u); b = min((1 << u) - 1, a + rng.randrange(0, 70))
        C = min_cover(a, b, Lam)
        pts = [x for l, v in C for x in range(v << l, (v + 1) << l)]
        assert sorted(pts) == list(range(a, b + 1)), (a, b, Lam)      # partition
        assert all(l in Lam for l, _ in C)
        assert len(C) == dp_min(a, b, Lam), (a, b, Lam)               # minimal
        n_int += 1
print(f"[cover] {n_int} random intervals: partition, levels in Lam, minimal (= exact DP)")

n_um = 0
for delta, Lam in ((3, None), (5, [0, 2]), (6, [0, 1, 3]), (7, [0, 3]), (2, [0])):
    prm = Params(d=1, u=8, delta=delta, N=1, M=1, Lam=Lam, beta=1, lam_link=1)
    worst = 0
    for qv in range(1 << 8):
        C = set(min_cover(max(0, qv - delta), min(255, qv + delta), prm.Lam))
        worst = max(worst, len(C))
        for w in range(1 << 8):
            path = {(l, w >> l) for l in prm.Lam}
            assert len(C & path) == (1 if abs(w - qv) <= delta else 0)
            n_um += 1
    assert worst <= prm.f_max, (delta, Lam, worst, prm.f_max)
    print(f"[cover] delta={delta} Lam={prm.Lam}: unique match for all (q,w) in [0,256)^2; "
          f"max cover over all q = {worst}, f_max formula = {prm.f_max}")

# ------------------------------------------------------------------ honest sessions
def gen_sets(prm, rng):
    U = 1 << prm.u
    Q = {tuple([0] * prm.d), tuple([U - 1] * prm.d)}
    while len(Q) < prm.M:
        Q.add(tuple(rng.randrange(U) for _ in range(prm.d)))
    Q = sorted(Q)
    W = set()
    for qv in rng.sample(Q, min(len(Q), max(1, prm.N // 2))):     # planted near matches
        W.add(tuple(min(U - 1, max(0, x + rng.randint(-prm.delta, prm.delta))) for x in qv))
    qv = rng.choice(Q)                                              # near miss at distance delta+1
    W.add(tuple(min(U - 1, x + prm.delta + 1) for x in qv))
    while len(W) < prm.N:
        W.add(tuple(rng.randrange(U) for _ in range(prm.d)))
    W = sorted(W)[:prm.N]
    return W, Q

configs = [
    ("d=2 u=10 delta=3 all levels", dict(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=8), 12),
    ("d=2 u=10 delta=5 Lam={0,2}", dict(d=2, u=10, delta=5, N=5, M=5, Lam=[0, 2], beta=2, lam_link=6), 8),
    ("d=2 u=9 delta=6 Lam={0,1,3}", dict(d=2, u=9, delta=6, N=4, M=5, Lam=[0, 1, 3], beta=4, lam_link=4), 6),
    ("d=3 u=6 delta=2 all levels", dict(d=3, u=6, delta=2, N=4, M=4, beta=2, lam_link=4), 6),
    ("d=2 u=10 delta=3 semi-honest S", dict(d=2, u=10, delta=3, N=6, M=6, beta=3, full=False), 8),
]
for name, kw, reps in configs:
    prm = Params(**kw)
    ok = 0; matches = 0
    for r in range(reps):
        W, Q = gen_sets(prm, random.Random(100 + r))
        out, sizes = run(prm, W, Q, seed=200 + r)
        truth = brute_force(prm, W, Q)
        assert out == truth, (name, r, out, truth)
        ok += 1; matches += len(truth)
    print(f"[honest] {name}: {ok}/{reps} sessions == brute force ({matches} matches total); "
          f"nodes/inst {prm.n_nodes}, classes {len(prm.classes)}, M' {prm.M_prime}, sizes {sizes}")

# ------------------------------------------------------------------ radii: each sender point with its own radius from R
def add_radii(prm, Q, rng):
    return [q_ + (rng.choice(prm.radii),) for q_ in Q] if prm.var else Q

for delta, Lam, R in ((5, None, range(0, 6)), (7, [0, 3], (2, 5, 6, 7))):
    prm = Params(d=1, u=8, delta=delta, N=1, M=1, Lam=Lam, beta=1, lam_link=1, radii=list(R))
    worst = 0
    for r in prm.radii:
        for qv in range(1 << 8):
            C = set(min_cover(max(0, qv - r), min(255, qv + r), prm.Lam))
            worst = max(worst, len(C))
            for w in range(1 << 8):
                path = {(l, w >> l) for l in prm.Lam}
                assert len(C & path) == (1 if abs(w - qv) <= r else 0)
    assert worst == prm.f_max, (delta, Lam, R, worst, prm.f_max)
    print(f"[radii] delta={delta} Lam={prm.Lam} R={prm.radii}: unique match for every radius; max cover {worst} = f_max")

for name, kw, reps in (("d=2 u=10 delta=5 R=1..5", dict(d=2, u=10, delta=5, N=6, M=6, beta=3, lam_link=8, radii=list(range(1, 6))), 4),
                       ("d=2 u=10 delta=5 R=1..5 semi-honest", dict(d=2, u=10, delta=5, N=6, M=6, beta=3, full=False, radii=list(range(1, 6))), 3),
                       ("d=2 u=9 delta=6 Lam={0,1,3} R={1,3,6}", dict(d=2, u=9, delta=6, N=6, M=5, Lam=[0, 1, 3], beta=4, lam_link=4, radii=[1, 3, 6]), 3)):
    prm = Params(**kw)
    matches = 0
    for r_ in range(reps):
        rng = random.Random(300 + r_)
        W, Q = gen_sets(prm, rng)
        Q = add_radii(prm, Q, rng)
        extra = []                                 # at exactly a sender point's radius, and one past it
        for qr in Q[:2]:
            q_, rad = prm.split(qr)
            if q_[0] + rad + 1 < (1 << prm.u):
                extra += [(q_[0] + rad,) + q_[1:], (q_[0] + rad + 1,) + q_[1:]]
        W = list(dict.fromkeys(extra + W))[:prm.N]
        out, sizes = run(prm, W, Q, seed=400 + r_)
        truth = brute_force(prm, W, Q)
        assert out == truth, (name, r_, out, truth)
        matches += len(truth)
    print(f"[radii] {name}: {reps}/{reps} sessions == brute force ({matches} matches); f_max {prm.f_max}, M' {prm.M_prime}")

prmR = Params(d=2, u=10, delta=5, N=6, M=6, beta=3, lam_link=8, radii=[1, 2, 4, 5])
rng = random.Random(7)
W, Q = gen_sets(prmR, rng)
Q = add_radii(prmR, Q, rng)
w0 = W[0]
sgn = 1 if w0[0] + 6 <= 1023 else -1
e1, e2, e3, e4 = [(w0[0] + sgn * dx, w0[1], r) for dx, r in ((2, 2), (3, 2), (3, 3), (6, 6))]
out, _ = run(prmR, W, Q[:-1], seed=1, s_tamper={"extra_entries": [((0, 0), w0, e) for e in (e1, e2, e3, e4)]})
truth = brute_force(prmR, W, Q[:-1])
assert not isinstance(out, tuple), out
assert (0, e1) in out and all((0, e) not in out for e in (e2, e3, e4)) and out - {(0, e1)} == truth
print("[attack] S (R={1,2,4,5}): entries on w0's cell: in-radius point output (allowed by F); "
      "point outside its radius, radius 3 and radius 6 ignored, no abort")

# ------------------------------------------------------------------ attacks (corrupt sender / receiver)
base = dict(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=8)
prm = Params(**base)
W, Q = gen_sets(prm, random.Random(7))

def expect_abort(label, out, must_contain):
    assert isinstance(out, tuple) and out[0] == "ABORT" and must_contain in out[1], (label, out)
    print(f"[attack] {label:58s} -> abort: {out[1]}")

c_empty = next(c for c in prm.classes)
expect_abort("S: one U value replaced (instance 2, node 5)",
             run(prm, W, Q, seed=1, s_tamper={"bad_U": (2, 5)})[0], "edge check")
expect_abort("S: wrong edge hash",
             run(prm, W, Q, seed=1, s_tamper={"bad_h": True})[0], "edge check")
expect_abort("S: one E-tree point wrong",
             run(prm, W, Q, seed=1, s_tamper={"bad_E": (0, 0, 2, 1)})[0], "link / DLEQ")
expect_abort("S: Fischlin proof bit flipped",
             run(prm, W, Q, seed=1, s_tamper={"bad_fischlin": True})[0], "Fischlin")
expect_abort("S: broken link (c != theta^Delta) at position 4",
             run(prm, W, Q, seed=1, s_tamper={"broken_link_pos": 4})[0], "link / DLEQ")
expect_abort("R: non-bit VOLE input (instance 1, position 3)",
             run(prm, W, Q, seed=1, r_tamper={"nonbit": (1, 3)})[0], "bit check")
expect_abort("R: lies about one sacrificed bit",
             run(prm, W, Q, seed=1, r_tamper={"lie_open": (0, 2)})[0], "sacrificed opening")

# malicious table content: a valid cell around w0 carrying (a) a far point, (b) a fresh point within delta
w0 = W[0]
cell_levels = (0, 0); cell_prefs = w0
far = tuple((x + 200) % (1 << prm.u) for x in w0)
near = tuple(min((1 << prm.u) - 1, x + 2) for x in w0)
out, _ = run(prm, W, Q[:-1], seed=1, s_tamper={"extra_entries": [(cell_levels, cell_prefs, far),
                                                                  (cell_levels, cell_prefs, near)]})
truth = brute_force(prm, W, Q[:-1])
assert (0, far) not in out and (0, near) in out and out - {(0, near)} == truth
print(f"[attack] S: extra table entries on w0's cell: far point filtered by delta-check, "
      f"in-ball point output (allowed by F: z={near}, A_z = that cell)")

# shared cells: two sender points with overlapping cubes must not produce repeated tags (the v1 leak)
prmS = Params(d=2, u=10, delta=3, N=2, M=2, beta=3, lam_link=4)
Qs = [(500, 37), (502, 38)]
covs = [set(itertools.product(*[min_cover(max(0, q_[j] - 3), min(1023, q_[j] + 3), prmS.Lam) for j in range(2)]))
        for q_ in Qs]
shared = len(covs[0] & covs[1])
Snd = Sender(prmS, Qs, random.Random(5)); Snd.sid = bytes(32)
Snd.keygen([mpz(7)] * prmS.n_pos, [[mpz(1)] * prmS.n_pos for _ in range(prmS.n_inst)])
L = Snd.table(); E_len = prmS.TAU + prmS.pay
tags = [L[n * E_len:n * E_len + prmS.TAU] for n in range(prmS.M_prime)]
assert shared > 0 and len(set(tags)) == len(tags)
print(f"[leak fix] {shared} cells shared by two sender points; all {len(tags)} table tags distinct")

# a cheating sender's entry after a gap in j (j = 3 with no j = 2) is never reached
lv = (0, 0); pf = W[0]
out, _ = run(prm, W, Q[:-1], seed=1, s_tamper={"extra_entries": [(lv, pf, tuple(min(1023, x + 1) for x in W[0]))],
                                              "orphan_entries": [(lv, pf, tuple(min(1023, x + 2) for x in W[0]), 3)]})
assert (0, tuple(min(1023, x + 1) for x in W[0])) in out and (0, tuple(min(1023, x + 2) for x in W[0])) not in out
print("[attack] S: entry placed after a gap in j is unreachable; chained entry j = 1 is output")

# broken link + cheater guessing the sacrificed bits: pass rate of the link check ~ 2^-lambda
prm2 = Params(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=2)
passes = edge_fail = 0; trials = 120
for r in range(trials):
    gb = random.Random(900 + r)
    guesses = {(s, 4): gb.getrandbits(1) for s in range(prm2.lam_link)}
    out, _ = run(prm2, W, Q, seed=500 + r,
                 s_tamper={"broken_link_pos": 4, "guess_bits": lambda s, t, g=guesses: g.get((s, t), 0)})
    if not (isinstance(out, tuple) and "link" in out[1]):
        passes += 1
        if isinstance(out, tuple) and "edge" in out[1]:
            edge_fail += 1
print(f"[attack] broken link + guessed sacrificed bits, lam_link=2: link check passed {passes}/{trials} "
      f"(expect ~{trials/4:.0f}); of those, edge check then aborted {edge_fail} "
      f"(depends on receivers' bits at position 4 = the selective failure the link check prevents)")

print(f"all tests passed in {time.time()-t_start:.0f}s")
