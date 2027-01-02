#!/usr/bin/env python3
"""Linear tests against the dual-LPN VOLE of src/vole.h (Appendix A of the paper, "Choosing the LPN Parameters").

One key group: n outputs, a code of length n' >= 4n, t = t_lpn noise blocks of n'/t positions.
Output k is sum_l gamma_{k,l} A[pi_{k,l}], l < omega, where A holds the prefix sums of the input,
pi uniform in [0, n') and gamma uniform among 2^128 values. A linear test v gives c = H^T v, and
over F_p' its advantage is A(c) = prod_j (1 - |supp(c) cap block_j| t / n').

Lemma: if v has a nonzero entries, c is constant between consecutive positions of those a rows,
zero after the last, and (for coefficients outside a set of probability <= a 2^-128 per choice of
rows and intervals) zero on at most a - 1 of these intervals. So
  wt(c) >= sum of all but the a-1 largest gaps of the omega*a positions (counted from 0), and
  supp(c) is at most a intervals, one starting at 0: a test that covers no block meets at most
  b = min(t, 2a - 1) blocks, and A(c) <= (1 - t wt(c) / (b n'))^b by Jensen.
First moment over the positions:
  Pr[some v with a nonzero entries has wt(H^T v) <= delta n'] <= C(n,a) C(omega a, a-1) Pr[Bin(omega a, 1-delta) <= a-1].

usage: lpn_bound.py                 the table of the paper (bits = -log2 of the largest advantage)
       lpn_bound.py omega t n       one setting, with the binding a
       lpn_bound.py --check         the two checks of the appendix (needs numpy)
"""
import math, random, sys, itertools

def lg2C(x, y):
    if y < 0 or y > x: return -math.inf
    return (math.lgamma(x + 1) - math.lgamma(y + 1) - math.lgamma(x - y + 1)) / math.log(2)

def lg2_binom_cdf(m, p, k):  # log2 Pr[Bin(m, p) <= k]
    lp, lq = math.log2(p), math.log2(1 - p)
    terms = [lg2C(m, i) + i * lp + (m - i) * lq for i in range(k + 1)]
    top = max(terms)
    return top + math.log2(sum(2 ** (x - top) for x in terms))

def lg2_first_moment(n, omega, a, delta):
    m = omega * a
    return lg2C(n, a) + lg2C(m, a - 1) + lg2_binom_cdf(m, 1 - delta, a - 1)

def delta_a(n, omega, a, target):  # largest delta whose first moment is at most 2^target
    lo, hi = 1e-9, 1 - 1e-9
    if lg2_first_moment(n, omega, a, hi) <= target: return hi
    for _ in range(60):
        mid = (lo + hi) / 2
        if lg2_first_moment(n, omega, a, mid) <= target: lo = mid
        else: hi = mid
    return lo

def bits(n, omega, t, fail_bits=40):
    """-log2 of the largest advantage of a linear test, for all but 2^-fail_bits of the code seeds."""
    best, arg, a = math.inf, None, 1
    while a <= max(8 * t, 400):
        d = delta_a(n, omega, a, -fail_bits - 1 - 2 * math.log2(a))  # sum over a of 2^-41 / a^2 < 2^-40
        b = min(t, 2 * a - 1)
        x = d * t / b
        s = math.inf if x >= 1 else -b * math.log2(1 - x)
        if s < best: best, arg = s, (a, d, b)
        a = a + 1 if a < t + 8 else int(a * 1.15) + 1  # every a near the binding a ~ t/2; the bound grows beyond
    return best, arg

def table():
    ns = [2**12, 2**16, 2**20, 2**22, 2**24]
    print("omega  t_lpn  " + "  ".join(f"n=2^{int(math.log2(n)):<4d}" for n in ns))
    for omega, t in [(40, 128), (40, 64), (10, 128)]:
        print(f"{omega:5d}  {t:5d}  " + "  ".join(f"{bits(n, omega, t)[0]:9.1f}" for n in ns), flush=True)
    s, (a, d, b) = bits(66288, 40, 128)
    print(f"headline group (n = 66,288, omega = 40, t_lpn = 128): {s:.1f} bits, binding a = {a}, delta_a = {d:.3f}, {b} blocks")

# ---------------------------------------------------------------- checks
def check_lemma(trials=400, seed=1):
    """Random rows over F_p, p = 2^61-1: no a intervals vanish for a v with a nonzero entries."""
    p = (1 << 61) - 1
    def kernel(rows, a):
        A = [list(x) for x in rows]; piv = []; R = 0
        for c in range(a):
            k = next((i for i in range(R, len(A)) if A[i][c] % p), None)
            if k is None: continue
            A[R], A[k] = A[k], A[R]; iv = pow(A[R][c], p - 2, p); A[R] = [x * iv % p for x in A[R]]
            for i in range(len(A)):
                if i != R and A[i][c]:
                    f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[R])]
            piv.append(c); R += 1
        basis = []
        for f in [c for c in range(a) if c not in piv]:
            v = [0] * a; v[f] = 1
            for i, c in enumerate(piv): v[c] = (-A[i][f]) % p
            basis.append(v)
        return basis
    rnd = random.Random(seed); n_, w = 40, 3; tested = bad = 0
    for _ in range(trials):
        a = rnd.choice([2, 3, 4])
        rows = [[(rnd.randrange(n_), rnd.randrange(1, p)) for _ in range(w)] for _ in range(a)]
        pts = sorted({q for row in rows for q, _ in row})
        sig = [[sum(g for q, g in row if q >= x) % p for row in rows] for x in pts]  # c on the interval ending at x
        for size in (a, a + 1):
            for Q in itertools.combinations(range(len(pts)), size):
                ker = kernel([sig[s] for s in Q], a)
                if not ker: continue
                tested += 1; m = [0] * a
                for vec in ker:
                    c = rnd.randrange(1, p); m = [(x + c * y) % p for x, y in zip(m, vec)]
                bad += all(m)
    print(f"lemma: {tested} sets of >= a intervals with a common nonzero kernel, {bad} with a kernel vector of full support (expect 0)")

def check_first_moment(n=1024, omega=10, codes=20):
    """Exact minimum over all pairs of rows (a = 2) against the first-moment bound."""
    import numpy as np
    mins = []
    for sd in range(codes):
        P = np.sort(np.random.default_rng(sd).random((n, omega)), axis=1); best = 1.0
        for i in range(n - 1):
            Q = np.concatenate([np.broadcast_to(P[i], (n - i - 1, omega)), P[i + 1:]], axis=1); Q.sort(axis=1)
            gaps = np.diff(np.concatenate([np.zeros((Q.shape[0], 1)), Q], axis=1), axis=1)
            best = min(best, (Q[:, -1] - gaps.max(axis=1)).min())
        mins.append(best)
    med = float(np.median(mins))
    pred = delta_a(n, omega, 2, -1)  # Pr[min <= pred] <= 1/2
    print(f"first moment, a = 2, n = {n}, omega = {omega}: median over {codes} codes of the lightest pair {med:.3f}; bound: below {pred:.3f} with probability <= 1/2")

if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        check_lemma(); check_first_moment()
    elif len(sys.argv) == 4:
        s, (a, d, b) = bits(int(sys.argv[3]), int(sys.argv[1]), int(sys.argv[2]))
        print(f"{s:.1f} bits (binding a = {a}, delta_a = {d:.3f}, {b} blocks)")
    else:
        table()
