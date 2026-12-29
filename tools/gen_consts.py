#!/usr/bin/env python3
"""Derive and verify every constant of the Ariadne curve and fields; write src/consts.h.
Run: python3 tools/gen_consts.py > src/consts.h   (pure Python, no dependencies)

The curve is y^2 = x^3 + 20 over F_q (255 bits, j-invariant 0). Its order p is prime, and
p - 1 = 6 p' with p' prime, so theta = 64 = 2^6 has order p' in Z_p^* (Section 4.3 and Appendix B of the paper).
"""
import hashlib, math, random, sys

q  = 31462927528836698196602663373325829314831369962812697228759930094853055228883
p  = 31462927528836698196602663373325829315186125529268104844806236199966687350747
pp = 5243821254806116366100443895554304885864354254878017474134372699994447891791
B  = 20
THETA = 64


def is_prime(n, rounds=48):
    if n < 2: return False
    for s in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % s == 0: return n == s
    d, r = n - 1, 0
    while d % 2 == 0: d //= 2; r += 1
    rng = random.Random(n)
    for _ in range(rounds):
        a = rng.randrange(2, n - 1); x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True


def H(label, data, n):                                # the spec's hash (S2 of the reference model)
    return hashlib.shake_256(b"MFPSI/v1" + bytes([len(label)]) + label.encode() + data).digest(n)


def add(P1, P2):
    if P1 is None: return P2
    if P2 is None: return P1
    (x1, y1), (x2, y2) = P1, P2
    if x1 == x2:
        if (y1 + y2) % q == 0: return None
        l = 3 * x1 * x1 * pow(2 * y1, -1, q) % q
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, q) % q
    x3 = (l * l - x1 - x2) % q
    return (x3, (l * (x1 - x3) - y1) % q)


def mul(n, P1):
    R = None
    while n:
        if n & 1: R = add(R, P1)
        P1 = add(P1, P1); n >>= 1
    return R


def gen(name):                                        # nothing-up-my-sleeve generators
    ctr = 0
    while True:
        x = int.from_bytes(H("gen", name.encode() + ctr.to_bytes(4, "big"), 48), "big") % q
        rhs = (x * x * x + B) % q
        if pow(rhs, (q - 1) // 2, q) == 1:
            y = pow(rhs, (q + 1) // 4, q)
            if y & 1: y = q - y
            return (x, y)
        ctr += 1


# ---------------------------------------------------------------- checks
assert is_prime(q) and is_prime(p) and is_prime(pp)
assert p - 1 == 6 * pp and q % 4 == 3 and q % 3 == 1          # sqrt by (q+1)/4; cube roots of 1 exist
t = q + 1 - p
assert t * t <= 4 * q                                          # Hasse
f2, r3 = divmod(4 * q - t * t, 3)
assert r3 == 0 and math.isqrt(f2) ** 2 == f2                   # CM by Z[omega]: j = 0
G = gen("generator-g"); Hh = gen("generator-h")
assert G == (1168848451285309367836809655892338089368727707957295185103330558127723527334,
             23875285697366113771247413628364450779748570968273306384644727369148767924600)
assert Hh == (26346924024809959522283120763920548610934633215671620793202954836076584821147,
              26327347261693635762917313458474936494236110649408289485546479774312614831398)
assert mul(p, G) is None and mul(p, Hh) is None                # prime order, cofactor 1
assert pow(THETA, pp, p) == 1 and THETA != 1
assert all(pow(q, k, p) != 1 for k in range(1, 7))             # no small embedding degree
# GLV: phi(x, y) = (beta x, y) acts as multiplication by lambda
beta = next(pow(a, (q - 1) // 3, q) for a in range(2, 100) if pow(a, (q - 1) // 3, q) != 1)
lam = next(pow(a, (p - 1) // 3, p) for a in range(2, 100) if pow(a, (p - 1) // 3, p) != 1)
P0 = mul(987654321, G)
if mul(lam, P0) != (beta * P0[0] % q, P0[1]):
    lam = lam * lam % p
assert mul(lam, P0) == (beta * P0[0] % q, P0[1]) and (lam * lam + lam + 1) % p == 0


def glv_basis(n, l):                                  # Guide to ECC, Algorithm 3.74
    r = [n, l]; tt = [0, 1]
    while r[-1] * r[-1] >= n:
        qq = r[-2] // r[-1]
        r.append(r[-2] - qq * r[-1]); tt.append(tt[-2] - qq * tt[-1])
    m = len(r) - 2                                     # r[m] >= sqrt(n) > r[m+1]
    a1, b1 = r[m + 1], -tt[m + 1]
    qq = r[m] // r[m + 1]
    r2, t2 = r[m] - qq * r[m + 1], tt[m] - qq * tt[m + 1]
    if r[m] ** 2 + tt[m] ** 2 <= r2 ** 2 + t2 ** 2:
        a2, b2 = r[m], -tt[m]
    else:
        a2, b2 = r2, -t2
    return a1, b1, a2, b2


a1, b1, a2, b2 = glv_basis(p, lam)
assert (a1 + b1 * lam) % p == 0 and (a2 + b2 * lam) % p == 0 and a1 * b2 - a2 * b1 in (p, -p)
SH = 383
g1 = (b2 << SH) // p if b2 >= 0 else -((-b2 << SH) // p)
g2 = (-b1 << SH) // p if -b1 >= 0 else -((b1 << SH) // p)


def glv_split(k):                                     # the exact integer computation the C++ code does
    c1 = (k * abs(g1) + (1 << (SH - 1))) >> SH
    c2 = (k * abs(g2) + (1 << (SH - 1))) >> SH
    c1 = c1 if g1 >= 0 else -c1
    c2 = c2 if g2 >= 0 else -c2
    k1 = k - c1 * a1 - c2 * a2
    k2 = -c1 * b1 - c2 * b2
    return k1, k2


rng = random.Random(1)
worst = 0
for k in [0, 1, p - 1, p // 2] + [rng.randrange(p) for _ in range(20000)]:
    k1, k2 = glv_split(k)
    assert (k1 + k2 * lam - k) % p == 0
    worst = max(worst, abs(k1).bit_length(), abs(k2).bit_length())
assert worst <= 129
assert abs(g1) < 1 << 256 and abs(g2) < 1 << 256 and max(abs(a1), abs(a2), abs(b1), abs(b2)) < 1 << 128


# ---------------------------------------------------------------- output
def limbs(x, n=4):
    assert 0 <= x < 1 << (64 * n)
    return "{" + ", ".join("0x%016xULL" % ((x >> (64 * i)) & (2 ** 64 - 1)) for i in range(n)) + "}"


def mont(x, m):
    return x * (1 << 256) % m


out = []
w = out.append
w("// Generated by tools/gen_consts.py; do not edit. Every value is verified there.")
w("#pragma once")
w("#include <cstdint>")
w("namespace ari { namespace k {")
for name, m in (("Q", q), ("P", p), ("PP", pp)):
    w("// %s = %d" % (name, m))
    w("static const uint64_t %s[4] = %s;" % (name, limbs(m)))
    w("static const uint64_t %s_INV = 0x%016xULL;  // -m^-1 mod 2^64" % (name, (-pow(m, -1, 1 << 64)) % (1 << 64)))
    w("static const uint64_t %s_R[4] = %s;   // 2^256 mod m (Montgomery one)" % (name, limbs((1 << 256) % m)))
    w("static const uint64_t %s_R2[4] = %s;" % (name, limbs((1 << 512) % m)))
    w("static const uint64_t %s_R3[4] = %s;" % (name, limbs((1 << 768) % m)))
    w("static const uint64_t %s_M2[4] = %s;  // m - 2 (inversion exponent)" % (name, limbs(m - 2)))
w("static const uint64_t Q_SQRT[4] = %s;  // (q+1)/4" % limbs((q + 1) // 4))
w("static const uint64_t Q_B[4] = %s;  // 20, Montgomery" % limbs(mont(B, q)))
w("static const uint64_t Q_B3[4] = %s;  // 60, Montgomery" % limbs(mont(3 * B, q)))
w("static const uint64_t GX[4] = %s, GY[4] = %s;  // g, canonical" % (limbs(G[0]), limbs(G[1])))
w("static const uint64_t HX[4] = %s, HY[4] = %s;  // h, canonical" % (limbs(Hh[0]), limbs(Hh[1])))
w("static const uint64_t BETA[4] = %s;  // cube root of 1 in F_q, Montgomery" % limbs(mont(beta, q)))
w("static const uint64_t LAMBDA[4] = %s;  // phi = [lambda], canonical" % limbs(lam))
w("static const uint64_t THETA[4] = %s;  // 64 in Z_p, Montgomery" % limbs(mont(THETA, p)))
w("// GLV lattice basis (a1 + b1 lambda = a2 + b2 lambda = 0 mod p) and Babai constants g = floor(2^383 b / p)")
for nm, v in (("A1", a1), ("B1", b1), ("A2", a2), ("B2", b2)):
    w("static const uint64_t GLV_%s[2] = {0x%016xULL, 0x%016xULL}; static const bool GLV_%s_NEG = %s;"
      % (nm, abs(v) & (2 ** 64 - 1), abs(v) >> 64, nm, "true" if v < 0 else "false"))
w("static const uint64_t GLV_G1[4] = %s; static const bool GLV_G1_NEG = %s;" % (limbs(abs(g1)), "true" if g1 < 0 else "false"))
w("static const uint64_t GLV_G2[4] = %s; static const bool GLV_G2_NEG = %s;" % (limbs(abs(g2)), "true" if g2 < 0 else "false"))
w("}}  // namespace ari::k")
print("\n".join(out))
print("// verified: q, p, p' prime; p - 1 = 6p'; #E = p; j = 0; theta^p' = 1; GLV split <= %d bits" % worst,
      file=sys.stderr)


# ---------------------------------------------------------------- radix-2^52 constants (src/consts52.h)
def limbs52(x, n=5):
    assert 0 <= x < 1 << (52 * n)
    return "{" + ", ".join("0x%013xULL" % ((x >> (52 * i)) & (2 ** 52 - 1)) for i in range(n)) + "}"


def write52(path):
    R = 1 << 260
    o = ["// Generated by tools/gen_consts.py; do not edit. Radix 2^52, 5 limbs, Montgomery R = 2^260.",
         "#pragma once", "#include <cstdint>", "namespace ari { namespace k52 {"]
    o.append("static const uint64_t Q[5] = %s;" % limbs52(q))
    o.append("static const uint64_t Q2[5] = %s;" % limbs52(2 * q))
    o.append("static const uint64_t Q4[5] = %s;" % limbs52(4 * q))
    o.append("static const uint64_t QINV = 0x%013xULL;  // -q^-1 mod 2^52" % ((-pow(q, -1, 1 << 52)) % (1 << 52)))
    o.append("static const uint64_t ONE[5] = %s;  // 2^260 mod q" % limbs52(R % q))
    o.append("static const uint64_t R2[5] = %s;  // 2^520 mod q" % limbs52(R * R % q))
    o.append("static const uint64_t B[5] = %s;  // 20 R" % limbs52(20 * R % q))
    o.append("static const uint64_t BETA[5] = %s;  // beta R" % limbs52(beta * R % q))
    o.append("static const uint64_t B3[5] = %s;  // 3b = 60, times R" % limbs52(60 * R % q))
    o.append("static const uint64_t KIN[5] = %s;  // 2^264 mod q: Montgomery-256 -> Montgomery-260" % limbs52((1 << 264) % q))
    o.append("static const uint64_t KOUT[5] = %s;  // 2^256 mod q: Montgomery-260 -> Montgomery-256" % limbs52((1 << 256) % q))
    o.append("static const uint64_t QM2[4] = %s;  // q - 2" % limbs(q - 2))
    o.append("static const uint64_t QSQRT[4] = %s;  // (q+1)/4" % limbs((q + 1) // 4))
    o.append("}}  // namespace ari::k52")
    open(path, "w").write("\n".join(o) + "\n")


if len(sys.argv) > 1:
    write52(sys.argv[1])
