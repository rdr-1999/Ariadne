"""
Executable reference model of the mFPSI v1 spec (maliciously secure fuzzy PSI, L-infinity,
Option A anchor with blocked coarse chain). Section numbers (S1..S12) match the chat spec.

Slow, not constant-time, uses a trusted dealer for F_bVOLE.  For checking the spec and
producing test vectors only -- NOT for deployment.
"""
import hashlib, itertools, random
from math import ceil, log2
from collections import defaultdict
from gmpy2 import mpz, invert

# ---------------------------------------------------------------- S1 group and fields
q  = mpz(31462927528836698196602663373325829314831369962812697228759930094853055228883)
p  = mpz(31462927528836698196602663373325829315186125529268104844806236199966687350747)
pp = mpz(5243821254806116366100443895554304885864354254878017474134372699994447891791)
CURVE_B = 20
THETA = mpz(64)                      # order p' in Z_p^*
G_AFF = (mpz(1168848451285309367836809655892338089368727707957295185103330558127723527334),
         mpz(23875285697366113771247413628364450779748570968273306384644727369148767924600))
H_AFF = (mpz(26346924024809959522283120763920548610934633215671620793202954836076584821147),
         mpz(26327347261693635762917313458474936494236110649408289485546479774312614831398))


class Abort(Exception):
    pass


# ---------------------------------------------------------------- S2 hashing and encodings
def H(label, data, n):
    return hashlib.shake_256(b"MFPSI/v1" + bytes([len(label)]) + label.encode() + data).digest(n)

def i2b(x, n):
    return int(x).to_bytes(n, "big")

def b2i(b):
    return int.from_bytes(b, "big")

def H_Zp(label, data):
    return mpz(b2i(H(label, data, 48))) % p

def H_Fpp(label, data):
    return mpz(b2i(H(label, data, 48))) % pp

def xor(a, b):
    return bytes(x ^ y for x, y in zip(a, b))


# ---------------------------------------------------------------- elliptic curve (Jacobian, a = 0)
INF = (mpz(1), mpz(1), mpz(0))

def jdbl(P):
    X1, Y1, Z1 = P
    if Z1 == 0 or Y1 == 0:
        return INF
    A = X1 * X1 % q; B = Y1 * Y1 % q; C = B * B % q
    D = 2 * ((X1 + B) * (X1 + B) - A - C) % q
    E = 3 * A % q; F = E * E % q
    X3 = (F - 2 * D) % q
    return (X3, (E * (D - X3) - 8 * C) % q, 2 * Y1 * Z1 % q)

def jadd(P1, P2):
    X1, Y1, Z1 = P1; X2, Y2, Z2 = P2
    if Z1 == 0: return P2
    if Z2 == 0: return P1
    Z1Z1 = Z1 * Z1 % q; Z2Z2 = Z2 * Z2 % q
    U1 = X1 * Z2Z2 % q; U2 = X2 * Z1Z1 % q
    S1 = Y1 * Z2 * Z2Z2 % q; S2 = Y2 * Z1 * Z1Z1 % q
    Hh = (U2 - U1) % q; r = 2 * (S2 - S1) % q
    if Hh == 0:
        return jdbl(P1) if r == 0 else INF
    I = 4 * Hh * Hh % q; J = Hh * I % q; V = U1 * I % q
    X3 = (r * r - J - 2 * V) % q
    return (X3, (r * (V - X3) - 2 * S1 * J) % q, ((Z1 + Z2) ** 2 - Z1Z1 - Z2Z2) * Hh % q)

def to_aff(P):
    if P[2] == 0:
        return None
    zi = invert(P[2], q); zi2 = zi * zi % q
    return (P[0] * zi2 % q, P[1] * zi2 * zi % q)

def from_aff(A):
    return INF if A is None else (A[0], A[1], mpz(1))

def jmul(A, k):
    k = mpz(k) % p
    if A is None or k == 0:
        return INF
    tab = [INF, from_aff(A)]
    for _ in range(14):
        tab.append(jadd(tab[-1], tab[1]))
    R = INF
    for sh in range((int(k).bit_length() + 3) // 4 * 4 - 4, -4, -4):
        for _ in range(4):
            R = jdbl(R)
        nib = int(k >> sh) & 15
        if nib:
            R = jadd(R, tab[nib])
    return R

def mul(A, k):
    return to_aff(jmul(A, k))

class FixedBase:
    def __init__(self, A):
        self.T = []
        base = from_aff(A)
        for _ in range(64):
            row = [INF, base]
            for _ in range(14):
                row.append(jadd(row[-1], base))
            self.T.append(row)
            for _ in range(4):
                base = jdbl(base)
    def jmul(self, k):
        k = int(mpz(k) % p); R = INF; i = 0
        while k:
            if k & 15:
                R = jadd(R, self.T[i][k & 15])
            k >>= 4; i += 1
        return R
    def mul(self, k):
        return to_aff(self.jmul(k))

GT = FixedBase(G_AFF)
HT = FixedBase(H_AFF)

def padd(A, B):
    return to_aff(jadd(from_aff(A), from_aff(B)))

def msm(pairs):
    R = INF
    for A, k in pairs:
        R = jadd(R, GT.jmul(k) if A == G_AFF else HT.jmul(k) if A == H_AFF else jmul(A, k))
    return to_aff(R)

def enc(A):                          # SEC1 compressed; identity is never sent
    if A is None:
        raise ValueError("identity")
    return bytes([2 + int(A[1] & 1)]) + i2b(A[0], 32)

def enc_hash(A):                     # for hashing recomputed values only
    return b"\x00" * 33 if A is None else enc(A)

def dec(bs):
    if len(bs) != 33 or bs[0] not in (2, 3):
        raise Abort("bad point encoding")
    x = mpz(b2i(bs[1:]))
    if x >= q:
        raise Abort("bad point encoding")
    rhs = (x * x * x + CURVE_B) % q
    y = pow(rhs, (q + 1) // 4, q)
    if y * y % q != rhs:
        raise Abort("point not on curve")
    if (y & 1) != bs[0] - 2:
        y = q - y
    return (x, y)

def theta_pow(e):                    # theta-map F_p' -> Z_p^*
    return pow(THETA, mpz(e) % pp, p)


class Reader:
    def __init__(self, bs):
        self.bs, self.o = bs, 0
    def take(self, n):
        if self.o + n > len(self.bs):
            raise Abort("short message")
        r = self.bs[self.o:self.o + n]; self.o += n; return r
    def point(self):
        return dec(self.take(33))
    def scalar(self):
        v = mpz(b2i(self.take(32)))
        if v >= p: raise Abort("non-canonical scalar")
        return v
    def fpp(self):
        v = mpz(b2i(self.take(32)))
        if v >= pp: raise Abort("non-canonical F_p' element")
        return v
    def done(self):
        if self.o != len(self.bs): raise Abort("trailing bytes")


# ---------------------------------------------------------------- S4 covers
def min_cover(a, b, Lam):
    """Minimum partition of [a, b] into aligned dyadic blocks with levels in Lam (0 in Lam).
    Returns [(level, prefix)] with block = [prefix*2^level, (prefix+1)*2^level - 1]."""
    if a == b:
        return [(0, a)]
    h = (a ^ b).bit_length() - 1
    c = (b >> h) << h
    if a == c - (1 << h) and b == c + (1 << h) - 1 and (h + 1) in Lam:
        return [(h + 1, a >> (h + 1))]
    out, x = [], c
    while x > a:                                   # left part, leftwards from c
        l = max(l for l in Lam if (1 << l) <= x - a)
        x -= 1 << l
        out.append((l, x >> l))
    y = c
    while y <= b:                                  # right part, rightwards from c
        l = max(l for l in Lam if (1 << l) <= b - y + 1)
        out.append((l, y >> l))
        y += 1 << l
    return out

def f_max_of(delta, Lam, L_top):
    best = max(len(min_cover(a, a + 2 * delta, Lam)) for a in range(1 << (L_top + 2)))
    best = max(best, max((len(min_cover(0, x, Lam)) for x in range(delta, 2 * delta)), default=0))
    return best


# ---------------------------------------------------------------- S3 parameters and derived structure
class Params:
    RHO, FIS_B, FIS_T = 16, 8, 13                  # Fischlin: repetitions, zero bits, challenge bits
    TAU, HC = 32, 16                               # tag bytes (256-bit tags keep the cap), edge-hash bytes

    def __init__(self, d, u, delta, N, M, Lam=None, beta=None, lam_link=None, full=True, w=1, radii=None):
        assert 1 <= w <= u
        self.w = w                                 # key groups of w bits: Delta_t = 2^(t0 mod w) Delta_g
        assert d >= 1 and 1 <= u <= 64 and delta >= 1 and 2 * delta + 1 < (1 << u) and N >= 1 and M >= 1
        self.d, self.u, self.delta, self.N, self.M, self.full = d, u, delta, N, M, full
        # allowed radii R (delta = max R). With one radius a sender point is q; with several (var) it is
        # q + (r,), its table entries carry r after q, and the receiver outputs q + (r,)
        self.radii = sorted(set(radii)) if radii else [delta]
        assert self.radii[-1] == delta and self.radii[0] >= 0 and len(self.radii) <= 65535
        self.var = len(self.radii) > 1
        self.rb = (delta.bit_length() + 7) // 8 if self.var else 0
        self.L_top = (2 * delta + 1).bit_length() - 1
        Lam = sorted(set(range(self.L_top + 1) if Lam is None else Lam))
        assert Lam[0] == 0 and Lam[-1] <= self.L_top
        self.Lam, self.m, self.L_max = Lam, len(Lam), Lam[-1]
        self.n_pos = d * u
        self.cw = u - self.L_max                   # coarse width, >= 1
        self.lam_link = (40 + ceil(log2(self.n_pos))) if lam_link is None else lam_link
        if not full:
            self.lam_link = 0
        if beta is None:
            beta = min(range(1, self.cw + 1), key=lambda b: (ceil(self.cw / b) * (1.6 * N + 5.2 * 2 ** b), b))
        self.beta = beta
        self.n_c = ceil(self.cw / beta)
        # segments (identical in every dimension): (first bit index t0, width); t0 = 0 is the MSB
        self.segs = [(b * beta, min(beta, self.cw - b * beta)) for b in range(self.n_c)]
        for k in range(self.m - 2, -1, -1):
            self.segs.append((u - Lam[k + 1], Lam[k + 1] - Lam[k]))
        assert sum(w for _, w in self.segs) == u
        # per-instance nodes: (plen per dim, parent id or -1 for the public root, edge (j, seg))
        nodes, m = [], self.m
        top = None
        if full:
            plen, prev = [0] * d, -1
            for j in range(d):
                for b in range(self.n_c):
                    st, w = self.segs[b]
                    plen = list(plen); plen[j] = st + w
                    nodes.append((tuple(plen), prev, (j, b)))
                    prev = len(nodes) - 1
            top = prev
        idx = lambda r: sum((m - 1 - r[j]) * m ** (d - 1 - j) for j in range(d))
        self.ranks = sorted(itertools.product(range(m), repeat=d), key=idx)
        self.fine_id = {}
        for r in self.ranks:
            if full and idx(r) == 0:
                self.fine_id[r] = top
                continue
            plen = tuple(u - Lam[r[j]] for j in range(d))
            if full:
                js = max(j for j in range(d) if r[j] < m - 1)
                pr = list(r); pr[js] += 1
                nodes.append((plen, self.fine_id[tuple(pr)], (js, self.n_c + (m - 2 - r[js]))))
            else:
                nodes.append((plen, None, None))
            self.fine_id[r] = len(nodes) - 1
        self.nodes = nodes
        self.n_nodes = len(nodes)
        self.classes = [(j, k, pi) for j in range(d) for k in range(len(self.segs))
                        for pi in range(1 << self.segs[k][1])] if full else []
        self.class_index = {c: i for i, c in enumerate(self.classes)}
        self.dleq = [(j, k, l, bb) for j in range(d) for k, (st, w) in enumerate(self.segs)
                     for l in range(1, w) for bb in (0, 1)] if full else []
        self.f_max = max(f_max_of(r, Lam, self.L_top) for r in self.radii)   # the largest cover over R
        self.M_prime = M * self.f_max ** d
        self.pay = ceil(d * u / 8)
        self.pl = self.pay + self.rb               # payload of a table entry: q, then r when var
        self.ub = ceil(u / 8)
        self.n_inst = N + self.lam_link + 1        # real | sacrificed | bit-check mask

    def pos(self, t0, j):
        return j * self.u + t0

    def seg_pattern(self, x, k):
        st, w = self.segs[k]
        return (x >> (self.u - st - w)) & ((1 << w) - 1)

    def enc(self):                                 # spec v1.2: w is appended when it is not 1; v1.3: then R when var
        return (b"MFPSI-v1" + bytes([self.d, self.u]) + i2b(self.delta, 8) + i2b(self.N, 4) + i2b(self.M, 4)
                + bytes([self.m]) + bytes(self.Lam) + bytes([self.beta, self.lam_link, int(self.full)])
                + (bytes([self.w]) if self.w != 1 else b"")
                + (b"R" + i2b(len(self.radii), 2) + b"".join(i2b(r, 8) for r in self.radii) if self.var else b""))

    def split(self, qr):                           # a sender point -> (q, r)
        return (tuple(qr[:self.d]), qr[self.d]) if self.var else (tuple(qr), self.delta)

    def enc_payload(self, pt, r):
        return self.enc_q(pt) + (i2b(r, self.rb) if self.var else b"")

    def group_of(self, t):
        gpc = (self.u + self.w - 1) // self.w
        return (t // self.u) * gpc + (t % self.u) // self.w

    def n_groups(self):
        return self.d * ((self.u + self.w - 1) // self.w)

    def enc_P(self, levels, prefs):
        return bytes(levels) + b"".join(i2b(v, self.ub) for v in prefs)

    def enc_q(self, pt):
        v = 0
        for x in pt:
            v = (v << self.u) | x
        return i2b(v, self.pay)

    def dec_q(self, v):
        if v >> (self.d * self.u):
            return None
        return tuple((v >> (self.u * (self.d - 1 - j))) & ((1 << self.u) - 1) for j in range(self.d))

    def enc_c(self, c):
        j, k, pi = c
        return bytes([j]) + i2b(k, 2) + i2b(pi, 4)


# ---------------------------------------------------------------- S5 F_bVOLE (trusted dealer stand-in)
def vole_dealer(prm, X, rng, Delta=None):
    if Delta is None:                              # one key per group; Delta_t = 2^(t0 mod w) Delta_g
        Dg = [mpz(rng.randrange(1, int(pp))) for _ in range(prm.n_groups())]
        Delta = [(Dg[prm.group_of(t)] << ((t % prm.u) % prm.w)) % pp for t in range(prm.n_pos)]
    K = [[mpz(rng.randrange(int(pp))) for _ in range(prm.n_pos)] for _ in range(prm.n_inst)]
    Mv = [[(K[i][t] + Delta[t] * X[i][t]) % pp for t in range(prm.n_pos)] for i in range(prm.n_inst)]
    return (Delta, K), Mv


# ---------------------------------------------------------------- S8 generic Sigma (Fiat-Shamir, short form)
def sigma_T(eq, s, ch):
    bases, pub = eq                                # prod base^(sign*s[widx]) * pub^(-ch)
    return msm([(B, sg * s[wi]) for (B, wi, sg) in bases] + [(pub, -ch)])

def sigma_prove(statements, witnesses, prefix, rng):
    ks, Ts = [], []
    for st, wit in zip(statements, witnesses):
        k = [mpz(rng.randrange(int(p))) for _ in wit]
        ks.append(k)
        for bases, pub in st:
            Ts.append(msm([(B, sg * k[wi]) for (B, wi, sg) in bases]))
    ch = H_Zp("fs-link", prefix + b"".join(enc_hash(T) for T in Ts))
    resp = [[(kk + ch * ww) % p for kk, ww in zip(k, wit)] for k, wit in zip(ks, witnesses)]
    return ch, resp

def sigma_verify(statements, ch, resp, prefix):
    Ts = []
    for st, s in zip(statements, resp):
        for eq in st:
            Ts.append(sigma_T(eq, s, ch))
    return ch == H_Zp("fs-link", prefix + b"".join(enc_hash(T) for T in Ts))


# ---------------------------------------------------------------- the two parties
class Sender:
    def __init__(self, prm, Qset, rng, tamper=None):
        self.prm, self.Q, self.rng, self.tamper = prm, list(Qset), rng, tamper or {}

    def keygen(self, Delta, K):                    # S6
        prm, rng = self.prm, self.rng
        self.Delta, self.K = Delta, K
        self.z = mpz(rng.randrange(1, int(p)))
        self.d0 = [mpz(rng.randrange(1, int(p))) for _ in range(prm.n_pos)]
        self.c = [theta_pow(Dl) for Dl in Delta]
        if "broken_link_pos" in self.tamper:       # commit c != theta^Delta at one position
            t = self.tamper["broken_link_pos"]
            self.c[t] = self.c[t] * 7 % p
        self.d1 = [d0 * c % p for d0, c in zip(self.d0, self.c)]
        self.dd = (self.d0, self.d1)

    def msg1(self, sid):                           # S7
        prm, rng = self.prm, self.rng
        self.sid = sid
        self.seed = bytes(rng.getrandbits(8) for _ in range(16))
        out = [self.seed]
        if prm.full:
            # ElGamal (perfectly binding) commitments to a = theta^K of the sacrificed instances
            self.a, self.ra, self.A = {}, {}, {}
            for s in range(prm.lam_link):
                for t in range(prm.n_pos):
                    a = theta_pow(self.K[prm.N + s][t])
                    if self.tamper.get("guess_bits") is not None:   # cheater: commit for a guessed bit
                        if self.tamper["guess_bits"](s, t) == 1:
                            a = theta_pow(self.K[prm.N + s][t] + self.Delta[t]) * invert(self.c[t], p) % p
                    ra = mpz(rng.randrange(int(p)))
                    self.a[s, t], self.ra[s, t] = a, ra
                    self.A[s, t] = (GT.mul(ra), padd(GT.mul(a), HT.mul(ra)))
            out += [enc(self.A[s, t][0]) + enc(self.A[s, t][1])
                    for s in range(prm.lam_link) for t in range(prm.n_pos)]
        self.m1 = b"".join(out)
        return self.m1

    def msg3(self, m2):                            # S7 checks on message 2, then S8 message 3
        prm, rng = self.prm, self.rng
        rd = Reader(m2)
        N, lam = prm.N, prm.lam_link
        mask = N + lam
        for t in range(prm.n_pos):                 # bit check (QuickSilver), real instances only
            U, V = rd.fpp(), rd.fpp()
            chi = H_Fpp("bitchk", self.sid + self.seed + i2b(t, 2))
            acc, cp = mpz(0), mpz(1)
            for i in range(N):
                cp = cp * chi % pp
                Ki = self.K[i][t]
                acc = (acc + cp * Ki * (Ki + self.Delta[t])) % pp
            if (acc + self.K[mask][t]) % pp != (U - self.Delta[t] * V) % pp:
                raise Abort("sender: bit check failed")
        self.xs, self.Ms = {}, {}
        for s in range(lam):                       # sacrificed openings
            for t in range(prm.n_pos):
                x = rd.take(1)[0]; Mv = rd.fpp()
                if x > 1 or Mv != (self.K[N + s][t] + self.Delta[t] * x) % pp:
                    raise Abort("sender: bad sacrificed opening")
                self.xs[s, t], self.Ms[s, t] = x, Mv
        rd.done()
        self.T2 = H("T2", self.sid + self.m1 + m2, 32)
        out = []
        if prm.full:
            Z = GT.mul(self.z)
            D = [[GT.mul(self.dd[b][t]) for b in (0, 1)] for t in range(prm.n_pos)]
            self.ex = {}                           # E-tree exponents per (j, seg)
            Ebytes = []
            for j in range(prm.d):
                for k, (st, w) in enumerate(prm.segs):
                    ex = [[mpz(1)]]
                    for l in range(w):
                        t = prm.pos(st + l, j)
                        ex.append([ex[l][x >> 1] * self.dd[x & 1][t] % p for x in range(1 << (l + 1))])
                    self.ex[j, k] = ex
                    for l in range(2, w + 1):
                        for x in range(1 << l):
                            E = GT.mul(ex[l][x])
                            if self.tamper.get("bad_E") == (j, k, l, x):
                                E = padd(E, G_AFF)
                            Ebytes.append(enc(E))
            zd = enc(Z) + b"".join(enc(D[t][b]) for t in range(prm.n_pos) for b in (0, 1))
            m3hash = H("m3", zd + b"".join(Ebytes), 32)
            out += [zd, b"".join(Ebytes)]
            out.append(self.fischlin(Z, D))
            out.append(b"".join(i2b(self.ra[s, t], 32) for s in range(lam) for t in range(prm.n_pos)
                                if self.xs[s, t] == 0))
            out.append(self.link_proof(Z, D, m3hash))
        # U values (S8): U[i][node] = g^(z * prod_{S_node} d0 * theta^-K)
        for i in range(N):
            mk = [self.d0[t] * theta_pow(-self.K[i][t]) % p for t in range(prm.n_pos)]
            e_of = []
            for nid, (plen, parent, edge) in enumerate(prm.nodes):
                if prm.full:
                    e = mpz(1) if parent == -1 else e_of[parent]
                    j, k = edge; st, w = prm.segs[k]
                    for l in range(w):
                        e = e * mk[prm.pos(st + l, j)] % p
                else:
                    e = mpz(1)
                    for j in range(prm.d):
                        for t0 in range(plen[j]):
                            e = e * mk[prm.pos(t0, j)] % p
                e_of.append(e)
                Uv = GT.mul(self.z * e)
                if self.tamper.get("bad_U") == (i, nid):
                    Uv = padd(Uv, G_AFF)
                out.append(enc(Uv))
        if not prm.full:
            out.append(self.table())
        return b"".join(out)

    def fischlin(self, Z, D):                      # S8(d): straight-line PoK of z, d0[.]
        prm, rng = self.prm, self.rng
        Ys = [Z] + [D[t][0] for t in range(prm.n_pos)]
        ws = [self.z] + list(self.d0)
        while True:
            ks = [[mpz(rng.randrange(int(p))) for _ in ws] for _ in range(prm.RHO)]
            Rs = [[GT.mul(k) for k in kr] for kr in ks]
            Rbytes = b"".join(enc(R) for Rr in Rs for R in Rr)
            comdig = H("fis-com", self.sid + self.T2 + b"".join(enc(Y) for Y in Ys) + Rbytes, 32)
            reps = []
            for rep in range(prm.RHO):
                for chv in range(1 << prm.FIS_T):
                    s = [(k + chv * w) % p for k, w in zip(ks[rep], ws)]
                    sb = b"".join(i2b(x, 32) for x in s)
                    if H("fis", comdig + bytes([rep]) + i2b(chv, 2) + sb, 1) == b"\x00":
                        reps.append(i2b(chv, 2) + sb)
                        break
                else:
                    break
            if len(reps) == prm.RHO:
                proof = Rbytes + b"".join(reps)
                if self.tamper.get("bad_fischlin"):
                    proof = proof[:-1] + bytes([proof[-1] ^ 1])
                return proof

    def link_proof(self, Z, D, m3hash):            # S8(e)-(g)
        prm = self.prm
        stmts, wits, gam = link_statements(prm, self.A, self.xs, self.Ms, D, self.E_points(D),
                                           self.sid, self.T2, m3hash)
        W = []
        for kind, key in wits:
            if kind == "K":                        # link of position t: f = d0/d1, rho = sum gamma*r
                t = key
                f = self.d0[t] * invert(self.d1[t], p) % p
                rho = sum(gam[s, t] * self.ra[s, t] for s in range(prm.lam_link) if self.xs[s, t] == 1) % p
                W.append([f, rho])
            else:
                t, bb = key; W.append([self.dd[bb][t]])
        prefix = self.sid + self.T2 + m3hash
        ch, resp = sigma_prove(stmts, W, prefix, self.rng)
        return i2b(ch, 32) + b"".join(i2b(x, 32) for r in resp for x in r)

    def E_points(self, D):
        prm = self.prm
        E = {}
        for j in range(prm.d):
            for k, (st, w) in enumerate(prm.segs):
                ex = self.ex[j, k]
                tree = [[G_AFF], [D[prm.pos(st, j)][0], D[prm.pos(st, j)][1]]]
                for l in range(2, w + 1):
                    tree.append([GT.mul(ex[l][x]) for x in range(1 << l)])
                E[j, k] = tree
        return E

    def class_exp(self, c):
        j, k, pi = c
        return self.ex[j, k][self.prm.segs[k][1]][pi]

    def msg5(self, m4):                            # S10
        prm = self.prm
        rd = Reader(m4)
        parts = []
        for c in prm.classes:
            B = rd.point()
            Wc = mul(B, self.class_exp(c))
            parts.append(prm.enc_c(c) + enc(B) + enc_hash(Wc))
        rd.done()
        h = H("edge", self.sid + b"".join(parts), prm.HC)      # one hash over all classes
        if self.tamper.get("bad_h"):
            h = xor(h, b"\x01" + b"\x00" * (prm.HC - 1))
        return h + self.table()

    def F(self, levels, prefs):                    # S4 PRF exponent, F = g^(z * prod d)
        prm = self.prm
        e = self.z
        for j in range(prm.d):
            plen = prm.u - levels[j]
            for t0 in range(plen):
                e = e * self.dd[(prefs[j] >> (plen - 1 - t0)) & 1][prm.pos(t0, j)] % p
        return GT.mul(e)

    def table(self):                               # S10 table L
        prm = self.prm
        cells = defaultdict(list)                  # cell -> payloads (q, then r when var) whose cover contains it
        for qr in self.Q:
            qpt, r = prm.split(qr)
            covers = [min_cover(max(0, qpt[j] - r), min((1 << prm.u) - 1, qpt[j] + r), prm.Lam)
                      for j in range(prm.d)]
            for cell in itertools.product(*covers):
                cells[(tuple(l for l, v in cell), tuple(v for l, v in cell))].append(prm.enc_payload(qpt, r))
        for key in cells:
            cells[key].sort()
        for (levels, prefs, fake_q) in self.tamper.get("extra_entries", []):
            cells[(levels, prefs)].append(prm.enc_payload(*prm.split(fake_q)))  # cheating sender: extra payloads
        ents = []
        for (levels, prefs, fake_q, jdx) in self.tamper.get("orphan_entries", []):   # entry after a gap in j
            o = H("tab", self.sid + prm.enc_P(levels, prefs) + enc(self.F(levels, prefs)) + i2b(jdx, 4),
                  prm.TAU + prm.pl)
            ents.append(o[:prm.TAU] + xor(prm.enc_payload(*prm.split(fake_q)), o[prm.TAU:]))
        for (levels, prefs), pls in cells.items():
            Fb = enc(self.F(levels, prefs))
            for jdx, pld in enumerate(pls, start=1):
                o = H("tab", self.sid + prm.enc_P(levels, prefs) + Fb + i2b(jdx, 4), prm.TAU + prm.pl)
                ents.append(o[:prm.TAU] + xor(pld, o[prm.TAU:]))
        assert len(ents) <= prm.M_prime
        while len(ents) < prm.M_prime:
            ents.append(bytes(self.rng.getrandbits(8) for _ in range(prm.TAU + prm.pl)))
        ents.sort()
        return b"".join(ents)


def link_statements(prm, A, xs, Ms, D, E, sid, T2, m3hash):
    """Canonical list of Sigma statements. Each statement = list of equations
    (bases [(point, witness index, sign)], public point). Also returns the link coefficients."""
    stmts, keys = [], []
    CB = 18                                        # 144-bit coefficients
    gl = H("link-coef", sid + T2 + m3hash, CB * prm.lam_link * prm.n_pos)
    glink = {}
    for t in range(prm.n_pos):                     # link of position t, batched over the x = 1 instances
        S1 = [s for s in range(prm.lam_link) if xs[s, t] == 1]
        for s in range(prm.lam_link):
            o = CB * (t * prm.lam_link + s)
            glink[s, t] = mpz(b2i(gl[o:o + CB]))
        C1 = msm([(A[s, t][0], glink[s, t]) for s in S1])
        C2 = msm([(A[s, t][1], glink[s, t]) for s in S1])
        Gs = GT.mul(sum(glink[s, t] * theta_pow(Ms[s, t]) for s in S1) % p)
        stmts.append([([(G_AFF, 1, 1)], C1),
                      ([(Gs, 0, 1), (H_AFF, 1, 1)], C2),
                      ([(D[t][1], 0, 1)], D[t][0])])
        keys.append(("K", t))
    n_gam = sum(1 << l for (j, k, l, bb) in prm.dleq)
    gs = H("dleq-coef", sid + T2 + m3hash, CB * n_gam)
    gi = 0
    for (j, k, l, bb) in prm.dleq:                 # DLEQ tree batches
        st, w = prm.segs[k]
        tree = E[j, k]
        gam = [b2i(gs[CB * (gi + x):CB * (gi + x + 1)]) for x in range(1 << l)]
        gi += 1 << l
        P = msm([(tree[l][x], gam[x]) for x in range(1 << l)])
        Qp = msm([(tree[l + 1][2 * x + bb], gam[x]) for x in range(1 << l)])
        t = prm.pos(st + l, j)
        stmts.append([([(G_AFF, 0, 1)], D[t][bb]), ([(P, 0, 1)], Qp)])
        keys.append(("L", (t, bb)))
    return stmts, keys, glink


class Receiver:
    def __init__(self, prm, Wset, rng, tamper=None):
        self.prm, self.W, self.rng, self.tamper = prm, list(Wset), rng, tamper or {}
        assert len(self.W) == prm.N

    def vole_inputs(self):                         # S5
        prm, rng = self.prm, self.rng
        X = []
        for w in self.W:
            X.append([mpz((w[j] >> (prm.u - 1 - t0)) & 1) for j in range(prm.d) for t0 in range(prm.u)])
        for _ in range(prm.lam_link):
            X.append([mpz(rng.getrandbits(1)) for _ in range(prm.n_pos)])
        X.append([mpz(rng.randrange(int(pp))) for _ in range(prm.n_pos)])
        if "nonbit" in self.tamper:
            i, t = self.tamper["nonbit"]; X[i][t] = mpz(2)
        self.X = X
        return X

    def msg2(self, sid, m1, Mv):                   # S7
        prm = self.prm
        self.sid, self.Mv = sid, Mv
        rd = Reader(m1)
        self.seed = rd.take(16)
        if prm.full:
            self.A = {}
            for s in range(prm.lam_link):
                for t in range(prm.n_pos):
                    self.A[s, t] = (rd.point(), rd.point())
        rd.done()
        N, mask = prm.N, prm.N + prm.lam_link
        out = []
        for t in range(prm.n_pos):
            chi = H_Fpp("bitchk", sid + self.seed + i2b(t, 2))
            A0, A1, cp = mpz(0), mpz(0), mpz(1)
            for i in range(N):
                cp = cp * chi % pp
                Mi, xi = Mv[i][t], self.X[i][t]
                A0 = (A0 + cp * Mi * Mi) % pp
                A1 = (A1 + cp * (2 * xi - 1) * Mi) % pp
            out.append(i2b((A0 + Mv[mask][t]) % pp, 32) + i2b((A1 + self.X[mask][t]) % pp, 32))
        self.xs, self.Ms = {}, {}
        for s in range(prm.lam_link):
            for t in range(prm.n_pos):
                x, Mval = int(self.X[N + s][t]), Mv[N + s][t]
                if self.tamper.get("lie_open") == (s, t):
                    x = 1 - x
                self.xs[s, t], self.Ms[s, t] = x, Mval
                out.append(bytes([x]) + i2b(Mval, 32))
        self.m1, self.m2 = m1, b"".join(out)
        return self.m2

    def msg4(self, m3):                            # S9
        prm, rng = self.prm, self.rng
        self.T2 = H("T2", self.sid + self.m1 + self.m2, 32)
        rd = Reader(m3)
        if prm.full:
            st0 = rd.o
            self.Z = rd.point()
            D = [[rd.point(), rd.point()] for _ in range(prm.n_pos)]
            E = {}
            for j in range(prm.d):
                for k, (st, w) in enumerate(prm.segs):
                    tree = [[G_AFF], [D[prm.pos(st, j)][0], D[prm.pos(st, j)][1]]]
                    for l in range(2, w + 1):
                        tree.append([rd.point() for _ in range(1 << l)])
                    E[j, k] = tree
            m3hash = H("m3", m3[st0:rd.o], 32)
            self.D, self.E = D, E
            self.verify_fischlin(rd)
            for s in range(prm.lam_link):          # openings of the x = 0 commitments
                for t in range(prm.n_pos):
                    if self.xs[s, t] == 0:
                        r = rd.scalar()
                        if self.A[s, t] != (GT.mul(r), padd(GT.mul(theta_pow(self.Ms[s, t])), HT.mul(r))):
                            raise Abort("receiver: link opening failed")
            stmts, _, _ = link_statements(prm, self.A, self.xs, self.Ms, D, E, self.sid, self.T2, m3hash)
            ch = rd.scalar()
            resp = [[rd.scalar() for _ in range(nw)] for nw in
                    [max(wi for eq in stt for (_, wi, _) in eq[0]) + 1 for stt in stmts]]
            if not sigma_verify(stmts, ch, resp, self.sid + self.T2 + m3hash):
                raise Abort("receiver: link / DLEQ proof failed")
        U = [[rd.point() for _ in range(prm.n_nodes)] for _ in range(prm.N)]
        # Y values (S9): Y = U^(prod_{S_node} alpha), alpha = theta^M
        self.Y = []
        for i in range(prm.N):
            al = [theta_pow(self.Mv[i][t]) for t in range(prm.n_pos)]
            a_of, Yi = [], []
            for nid, (plen, parent, edge) in enumerate(prm.nodes):
                if prm.full:
                    a = mpz(1) if parent == -1 else a_of[parent]
                    j, k = edge; st, w = prm.segs[k]
                    for l in range(w):
                        a = a * al[prm.pos(st + l, j)] % p
                else:
                    a = mpz(1)
                    for j in range(prm.d):
                        for t0 in range(plen[j]):
                            a = a * al[prm.pos(t0, j)] % p
                a_of.append(a)
                Yi.append(mul(U[i][nid], a))
            self.Y.append(Yi)
        if not prm.full:
            self.L = rd.take(prm.M_prime * (prm.TAU + prm.pl))
            rd.done()
            return None
        rd.done()
        # edge check (S9)
        groups = defaultdict(list)
        for i in range(prm.N):
            for nid, (plen, parent, (j, k)) in enumerate(prm.nodes):
                c = (j, k, prm.seg_pattern(self.W[i][j], k))
                Yp = self.Z if parent == -1 else self.Y[i][parent]
                groups[c].append((Yp, self.Y[i][nid]))
        self.Bs, self.Xs, out = [], [], []
        for c in prm.classes:
            j, k, pi = c
            Dc = self.E[j, k][prm.segs[k][1]][pi]
            chis = [rng.getrandbits(128) for _ in groups[c]]   # xi_e, 128 bits
            while True:                            # mu_c uniform in Z_p, redrawn until B_c != identity
                bc = mpz(rng.randrange(int(p)))
                B = msm([(G_AFF, bc)] + [(Yp, x) for (Yp, _), x in zip(groups[c], chis)])
                if B is not None:
                    break
            X = msm([(Dc, bc)] + [(Yc, x) for (_, Yc), x in zip(groups[c], chis)])
            self.Bs.append(B); self.Xs.append(X)
            out.append(enc(B))
        return b"".join(out)

    def verify_fischlin(self, rd):
        prm = self.prm
        Ys = [self.Z] + [self.D[t][0] for t in range(prm.n_pos)]
        Rs = [[rd.point() for _ in Ys] for _ in range(prm.RHO)]
        Rbytes = b"".join(enc(R) for Rr in Rs for R in Rr)
        comdig = H("fis-com", self.sid + self.T2 + b"".join(enc(Y) for Y in Ys) + Rbytes, 32)
        for rep in range(prm.RHO):
            chv = b2i(rd.take(2))
            s = [rd.scalar() for _ in Ys]
            sb = b"".join(i2b(x, 32) for x in s)
            if chv >= (1 << prm.FIS_T) or H("fis", comdig + bytes([rep]) + i2b(chv, 2) + sb, 1) != b"\x00":
                raise Abort("receiver: Fischlin hash check failed")
            for Y, R, sk in zip(Ys, Rs[rep], s):
                if GT.mul(sk) != padd(R, mul(Y, chv)):
                    raise Abort("receiver: Fischlin equation failed")

    def finish(self, m5):                          # S10, S11
        prm = self.prm
        rd = Reader(m5)
        if prm.full:
            h = rd.take(prm.HC)
            parts = [prm.enc_c(c) + enc(B) + enc_hash(X) for c, B, X in zip(prm.classes, self.Bs, self.Xs)]
            if h != H("edge", self.sid + b"".join(parts), prm.HC):
                raise Abort("receiver: edge check failed")
            L = rd.take(prm.M_prime * (prm.TAU + prm.pl))
            rd.done()
        else:
            L = self.L
        tab = defaultdict(list)
        E_len = prm.TAU + prm.pl
        for n in range(prm.M_prime):
            e = L[n * E_len:(n + 1) * E_len]
            tab[e[:prm.TAU]].append(e[prm.TAU:])
        out = set()
        for i, w in enumerate(self.W):
            for r in prm.ranks:
                levels = tuple(prm.Lam[r[j]] for j in range(prm.d))
                prefs = tuple(w[j] >> levels[j] for j in range(prm.d))
                Yb = enc(self.Y[i][prm.fine_id[r]])
                jdx = 1
                while True:                        # entries j = 1, 2, ... until the first miss
                    o = H("tab", self.sid + prm.enc_P(levels, prefs) + Yb + i2b(jdx, 4), E_len)
                    cts = tab.get(o[:prm.TAU], [])
                    if not cts:
                        break
                    for ct in cts:
                        pld = xor(ct, o[prm.TAU:])
                        qpt = prm.dec_q(b2i(pld[:prm.pay]))
                        r = b2i(pld[prm.pay:]) if prm.var else prm.delta
                        if qpt is None or r not in prm.radii:      # a radius outside R is no match
                            continue
                        if max(abs(a - b) for a, b in zip(w, qpt)) <= r:
                            out.add((i, qpt + (r,) if prm.var else qpt))
                    jdx += 1
        return out


# ---------------------------------------------------------------- driver
def run(prm, Wset, Qset, seed=1, s_tamper=None, r_tamper=None, Delta=None):
    rng = random.Random(seed)
    S = Sender(prm, Qset, random.Random(seed * 7 + 1), s_tamper)
    R = Receiver(prm, Wset, random.Random(seed * 7 + 2), r_tamper)
    nonce_R = bytes(rng.getrandbits(8) for _ in range(16))
    nonce_S = bytes(rng.getrandbits(8) for _ in range(16))
    sid = H("sid", prm.enc() + nonce_R + nonce_S, 32)
    (Dl, K), Mv = vole_dealer(prm, R.vole_inputs(), rng, Delta)
    S.keygen(Dl, K)
    sizes = {}
    try:
        m1 = S.msg1(sid); sizes["m1"] = len(m1)
        m2 = R.msg2(sid, m1, Mv); sizes["m2"] = len(m2)
        m3 = S.msg3(m2); sizes["m3"] = len(m3)
        if prm.full:
            m4 = R.msg4(m3); sizes["m4"] = len(m4)
            m5 = S.msg5(m4); sizes["m5"] = len(m5)
            return R.finish(m5), sizes
        R.msg4(m3)
        return R.finish(b""), sizes
    except Abort as e:
        return ("ABORT", str(e)), sizes


def brute_force(prm, Wset, Qset):
    return {(i, tuple(q_)) for i, w in enumerate(Wset) for q_ in Qset
            if max(abs(a - b) for a, b in zip(w, prm.split(q_)[0])) <= prm.split(q_)[1]}
