"""Deterministic test vectors for the encoding / hashing / PRF layer of mFPSI v1."""
import json
from mfpsi_ref import *

prm = Params(d=2, u=10, delta=3, N=6, M=6, beta=3, lam_link=8)
V = {}
V["params"] = dict(d=2, u=10, delta=3, N=6, M=6, Lam=prm.Lam, beta=prm.beta, lam_link=prm.lam_link,
                   params_enc=prm.enc().hex(), segments=prm.segs, n_nodes=prm.n_nodes,
                   n_classes=len(prm.classes), n_dleq_batches=len(prm.dleq), f_max=prm.f_max, M_prime=prm.M_prime)
nR, nS = bytes(range(16)), bytes(range(16, 32))
sid = H("sid", prm.enc() + nR + nS, 32)
V["sid"] = dict(nonce_R=nR.hex(), nonce_S=nS.hex(), sid=sid.hex())
V["generators"] = dict(g=enc(G_AFF).hex(), h=enc(H_AFF).hex())
V["hash_to_scalar"] = dict(H_Zp_fs_link_abc=hex(H_Zp("fs-link", b"abc")),
                           chi_bit_pos3=hex(H_Fpp("bitchk", sid + bytes(16) + i2b(3, 2))))
V["covers"] = [dict(a=a, b=b, Lam=L, cover=min_cover(a, b, L))
               for a, b, L in ((497, 503, [0, 1, 2]), (0, 5, [0, 1, 2]), (1018, 1023, [0, 1, 2]),
                               (29, 41, [0, 2]), (64, 127, [0, 1, 3, 5, 6]))]
# fixed toy key
z = mpz(5); d0 = [mpz(t + 2) for t in range(prm.n_pos)]; Dl = [mpz(t + 1) for t in range(prm.n_pos)]
c = [theta_pow(x) for x in Dl]; d1 = [a * b % p for a, b in zip(d0, c)]; dd = (d0, d1)
def F(levels, prefs):
    e = z
    for j in range(prm.d):
        pl = prm.u - levels[j]
        for t0 in range(pl):
            e = e * dd[(prefs[j] >> (pl - 1 - t0)) & 1][prm.pos(t0, j)] % p
    return GT.mul(e)
levels, prefs = (1, 0), (503 >> 1, 39)
V["prf"] = dict(key="z=5, d0[t]=t+2, Delta[t]=t+1, d1[t]=d0[t]*theta^Delta[t] mod p, t=pos(t0,j)=j*u+t0",
                cell_levels=levels, cell_prefixes=prefs, enc_P=prm.enc_P(levels, prefs).hex(),
                F=enc(F(levels, prefs)).hex())
qpt = (500, 37)
cov = [min_cover(max(0, x - 3), min(1023, x + 3), prm.Lam) for x in qpt]
cell = (cov[0][0], cov[1][0])
lv, pf = tuple(l for l, v in cell), tuple(v for l, v in cell)
o = H("tab", sid + prm.enc_P(lv, pf) + enc(F(lv, pf)) + i2b(1, 4), prm.TAU + prm.pl)
V["table_entry"] = dict(q=qpt, cell_levels=lv, cell_prefixes=pf, j=1,
                        entry=(o[:prm.TAU] + xor(prm.enc_q(qpt), o[prm.TAU:])).hex())
# U / Y for one instance and the first fine node below the top (node id d*n_c)
w = (503, 39)
K = [mpz((3 * t + 7) % pp) for t in range(prm.n_pos)]
X = [(w[j] >> (prm.u - 1 - t0)) & 1 for j in range(prm.d) for t0 in range(prm.u)]
Mv = [(K[t] + Dl[t] * X[t]) % pp for t in range(prm.n_pos)]
nid = prm.d * prm.n_c
plen = prm.nodes[nid][0]
e = z; a = mpz(1)
for j in range(prm.d):
    for t0 in range(plen[j]):
        t = prm.pos(t0, j)
        e = e * d0[t] * theta_pow(-K[t]) % p
        a = a * theta_pow(Mv[t]) % p
Uv = GT.mul(e); Yv = mul(Uv, a)
lev = tuple(prm.u - x for x in plen)
assert Yv == F(lev, tuple(w[j] >> lev[j] for j in range(prm.d)))
V["U_Y"] = dict(K="K[t] = 3t+7", w=w, node_id=nid, node_levels=lev, U=enc(Uv).hex(), Y=enc(Yv).hex(),
                note="Y equals F on the node's prefix tuple")
def class_exp(c):
    j, k, pi = c
    st, wd = prm.segs[k]
    e = mpz(1)
    for l in range(wd):
        e = e * dd[(pi >> (wd - 1 - l)) & 1][prm.pos(st + l, j)] % p
    return e
parts = []
for n_, c in enumerate(prm.classes):
    B = GT.mul(11 + n_)
    parts.append(prm.enc_c(c) + enc(B) + enc(mul(B, class_exp(c))))
V["edge_hash"] = dict(B_c="g^(11 + class index), classes in canonical order",
                      h=H("edge", sid + b"".join(parts), 16).hex())
json.dump(V, open("test_vectors.json", "w"), indent=1, default=lambda o: int(o) if isinstance(o, type(mpz(1))) else str(o))
print(json.dumps(V["params"])); print("sid", V["sid"]["sid"]); print("covers", [x["cover"] for x in V["covers"]])
print("written test_vectors.json")
