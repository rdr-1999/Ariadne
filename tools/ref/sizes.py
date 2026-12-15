"""Message sizes and operation counts for mFPSI v1, computed from the reference model's structures."""
from mfpsi_ref import Params

def report(**kw):
    prm = Params(**kw)
    P, S, F = 33, 32, 32
    n, lam, N, Mp = prm.n_pos, prm.lam_link, prm.N, prm.M_prime
    n_cls = len(prm.classes)
    n_E = sum(prm.d * ((1 << (w + 1)) - 4) for _, w in prm.segs if w >= 2)
    n_dleq = len(prm.dleq)
    n_resp = 2 * n + n_dleq                                    # link: (f, rho) per position; DLEQ: 1 each
    m1 = 16 + 2 * P * n * lam                                   # ElGamal commitments
    m2 = 2 * F * n + (1 + F) * lam * n
    fis = prm.RHO * (n + 1) * P + prm.RHO * (2 + S * (n + 1))
    m3_proofs = P * (1 + 2 * n + n_E) + fis + S * (lam * n // 2) + S * (1 + n_resp)   # openings of x = 0
    m3_U = P * N * prm.n_nodes
    m4 = P * n_cls
    m5_h = prm.HC                                               # one edge hash
    m5_L = Mp * (prm.TAU + prm.pl)
    tot = m1 + m2 + m3_proofs + m3_U + m4 + m5_h + m5_L
    mb = lambda x: f"{x/2**20:7.2f}"
    print(f"d={prm.d} u={prm.u} delta={prm.delta} Lam={prm.Lam} N={N} M={prm.M}{' R=%d..%d (%d radii)' % (prm.radii[0], prm.radii[-1], len(prm.radii)) if prm.var else ''}: beta={prm.beta} "
          f"segs(widths)={[w for _, w in prm.segs]} lam_link={lam}")
    print(f"   nodes/instance={prm.n_nodes}  classes={n_cls}  E-points={n_E}  DLEQ batches={n_dleq}  "
          f"f_max={prm.f_max}  M'={Mp}")
    print(f"   MB: setup+proofs {mb(m1+m2+m3_proofs)} | U's {mb(m3_U)} | edge check {mb(m4+m5_h)} | "
          f"table {mb(m5_L)} | total {mb(tot)}  (+ F_bVOLE)")
    print(f"   receiver var-base exps ~ {N*prm.n_nodes + n_cls:,}  (+ multi-exp terms {2*N*prm.n_nodes:,} @128-bit)")
    print(f"   sender fixed-base exps ~ {N*prm.n_nodes + Mp + n_E + 2*n*(1+lam):,}   var-base ~ {n_cls + n + lam*n//2 + n_dleq:,}")

for lg in (8, 12, 16):
    report(d=2, u=32, delta=32, N=2**lg, M=2**lg)
report(d=2, u=32, delta=32, N=2**12, M=2**12, Lam=[0, 1, 3, 5])
report(d=3, u=32, delta=32, N=2**12, M=2**12, Lam=[0, 2, 4])
report(d=2, u=32, delta=512, N=2**12, M=2**12, Lam=[0, 2, 5, 8])
report(d=2, u=32, delta=32, N=2**12, M=2**12, Lam=[0, 1, 2, 3, 4, 5], radii=list(range(1, 33)))   # a radius per point
