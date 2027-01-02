#!/usr/bin/env python3
"""Reproduce the search that produced Ariadne's curve (paper, Appendix B, "Curve Parameters").

The search is deterministic. It draws 255-bit candidates q from Python's Mersenne Twister seeded
with 7 (random.Random(7)), sets the top bit and moves q to the class 7 mod 12 (q = 1 mod 3 for
j-invariant 0 and the GLV endomorphism, q = 3 mod 4 for square roots by one exponentiation). For
the first prime q such that a curve y^2 = x^3 + b over F_q has prime order p = 7 mod 12 with
(p - 1)/6 prime, it takes the smallest b in 1..199 that gives this order. The orders come from
q = x^2 + 3 y^2 (Cornacchia): the search tries the traces +-(x + 3y) and +-(x - 3y), in this order.
It finds q after 1,536 primes, in about a second with gmpy2, and checks the result against
tools/gen_consts.py. Run: python3 tools/find_curve.py
"""
import random, sys

try:
    import gmpy2
    def is_prime(n): return gmpy2.is_prime(n, 50)
    isqrt = gmpy2.isqrt
except ImportError:                                   # pure Python fallback (slower)
    from math import isqrt
    def is_prime(n, rounds=40):
        if n < 2: return False
        for s in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % s == 0: return n == s
        d, r = n - 1, 0
        while d % 2 == 0: d //= 2; r += 1
        rng = random.Random(n)                        # separate generator: the search's stream is untouched
        for _ in range(rounds):
            x = pow(rng.randrange(2, n - 1), d, n)
            if x in (1, n - 1): continue
            for _ in range(r - 1):
                x = x * x % n
                if x == n - 1: break
            else:
                return False
        return True


def cornacchia3(q):                                   # x^2 + 3 y^2 = q for q = 7 mod 12
    r = pow(q - 3, (q + 1) // 4, q)
    if r * r % q != q - 3:
        return None
    if 2 * r < q:
        r = q - r
    a, b, lim = q, r, isqrt(q)
    while b > lim:
        a, b = b, a % b
    rest = q - b * b
    if rest % 3:
        return None
    y = isqrt(rest // 3)
    return (int(b), int(y)) if y * y == rest // 3 else None


def ec_add(P, Q, q):
    if P is None: return Q
    if Q is None: return P
    (x1, y1), (x2, y2) = P, Q
    if x1 == x2:
        if (y1 + y2) % q == 0: return None
        lam = 3 * x1 * x1 * pow(2 * y1, -1, q) % q
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, q) % q
    x3 = (lam * lam - x1 - x2) % q
    return (x3, (lam * (x1 - x3) - y1) % q)


def ec_mul(n, P, q):
    R = None
    while n:
        if n & 1: R = ec_add(R, P, q)
        P = ec_add(P, P, q); n >>= 1
    return R


def search(seed=7):
    rnd = random.Random(seed)

    def random_point(b, q):
        while True:
            x = rnd.getrandbits(q.bit_length()) % q
            rhs = (x * x * x + b) % q
            if pow(rhs, (q - 1) // 2, q) == 1:
                return (x, pow(rhs, (q + 1) // 4, q))

    primes = 0
    while True:
        q = rnd.getrandbits(255) | (1 << 254)
        q = q - (q % 12) + 7
        if not is_prime(q):
            continue
        primes += 1
        sol = cornacchia3(q)
        if sol is None:
            continue
        x, y = sol
        for T in (x + 3 * y, -(x + 3 * y), x - 3 * y, -(x - 3 * y)):
            N = q + 1 - T
            if N % 12 != 7 or not is_prime(N) or not is_prime((N - 1) // 6):
                continue
            for b in range(1, 200):
                Pt = random_point(b, q)
                if ec_mul(N, Pt, q) is None and ec_mul(2, Pt, q) is not None:
                    return q, N, (N - 1) // 6, b, primes


if __name__ == "__main__":
    q, p, pp, b, primes = search()
    print("found after %d primes q" % primes)
    print("E: y^2 = x^3 + %d over F_q" % b)
    print("q  = %d\n     0x%064x" % (q, q))
    print("p  = %d\n     0x%064x" % (p, p))
    print("p' = (p - 1)/6, %d bits" % pp.bit_length())
    ref_q = 31462927528836698196602663373325829314831369962812697228759930094853055228883
    ref_p = 31462927528836698196602663373325829315186125529268104844806236199966687350747
    assert (q, p, b) == (ref_q, ref_p, 20), "does not match tools/gen_consts.py"
    print("matches tools/gen_consts.py (q, p and b = 20)")
