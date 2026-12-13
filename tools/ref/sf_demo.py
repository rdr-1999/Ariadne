"""Selective failure the link check prevents: broken link at position 4 (dim 0, bit t0=4 -> bit 5 of w[0]).
If the link check is passed by luck, the edge check aborts iff SOME receiver point has that bit = 1."""
import random
from mfpsi_ref import *
prm = Params(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=2)
Q = [(0, 0), (1023, 1023), (500, 37), (510, 40), (77, 900), (300, 300)]
W1 = [(2, 1), (1021, 1020), (503, 39), (513, 37), (80, 905), (900, 10)]
W0 = [(w[0] & ~(1 << 5), w[1]) for w in W1]                       # force bit 5 of w[0] to 0
print("bit5 of w[0] in W1:", [(w[0] >> 5) & 1 for w in W1], " in W0:", [(w[0] >> 5) & 1 for w in W0])
for name, W in (("W1 (some bit=1)", W1), ("W0 (all bits=0)", W0)):
    res = {"link": 0, "edge": 0, "ok": 0}
    for r in range(80):
        gb = random.Random(3000 + r)
        g = {(s, 4): gb.getrandbits(1) for s in range(prm.lam_link)}
        out, _ = run(prm, W, Q, seed=4000 + r,
                     s_tamper={"broken_link_pos": 4, "guess_bits": lambda s, t, g=g: g.get((s, t), 0)})
        if isinstance(out, tuple):
            res["link" if "link" in out[1] else "edge"] += 1
        else:
            res["ok"] += 1
            assert out == brute_force(prm, W, Q)
    print(f"{name}: aborted at link check {res['link']}/80, passed link check then "
          f"edge-check abort {res['edge']}, completed {res['ok']}")
