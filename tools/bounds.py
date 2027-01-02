#!/usr/bin/env python3
"""The concrete bounds of the paper's Section 9 (Theorems 9.1 and 9.2) and Section 8 (Theorem 8.1) at the
headline setting (d = 2, u = 32, delta = 32, N = M = 2^12), as functions of the running time T, with q_H = T
oracle queries and q_E = T queries to AES (an ideal cipher), and generic-group bounds for the assumptions:
T^2/p' for DDH and coset hiding, (2^w - 1) T^2/p' for (2^w - 1)-power DDH, (T + q + 1)^2 q / (2p) for q-DL.
Prints, for every bound, log2 of its value at T = 2^64, 2^96 and 2^128, and the T at which it reaches 2^-40
and 1. The statistical term n 2^-lam_link = 2^-40 of a corrupted sender is listed apart. For a corrupted
sender, the cap of 2M' points and boxes of the paper's functionality (Figure 3) adds q_H^3 2^-2tau; the
cap M' would add q_H^2 2^-tau instead (second sender row).
Usage: python3 tools/bounds.py   (standard library only)"""
import math

p = 31462927528836698196602663373325829315186125529268104844806236199966687350747  # group order
pp = (p - 1) // 6                                                                   # p', the VOLE field
p, pp = float(p), float(pp)
n, N, M, d, u, m, lam = 64, 2**12, 2**12, 2, 32, 6, 46
fmax = 7; Mp = M * fmax**d            # M' = 200704 table entries
tau, coef = 256, 144                  # tag bits, bits of the link and tree coefficients
t_lpn, h = 128, 12                    # noise weight, GGM depth per key group at this setting
L = N * 41 + Mp + 2 * 2584 + 2**13    # group elements that the AGM reduction computes (U-values, table, classes, tree points)

def nkey(w): return d * ((u + w - 1) // w)
def groups(w): return [w] * (u // w) + ([u % w] if u % w else [])
def Ddeg(w): return 1 + n + 6 * d * sum(2**g - 1 for g in groups(w))   # D of Theorem 9.2
def eps_chk(T): return n * (N / pp + 2 / (pp - 1)) + lam * n / (pp - 1) + T * 2.0**-128
def eps_sim(T): return (T + 1) * 2.0**-253

def epsR_std(T, w):                   # Theorem 9.1, corrupted receiver
    ddh = T**2 / pp; nk = nkey(w)
    ph = ddh if w == 1 else (2**w - 1) * T**2 / pp + (w - 1) * (ddh + 1 / p)
    return eps_chk(T) + eps_sim(T) + (T + 1) / p + 2 * (ddh + 1 / p) + (T + 1) * (nk * ph + 2 * n * ddh + nk / pp + (2 * n + T) / p)

def epsR_agm(T, w):                   # Theorem 9.2, corrupted receiver, algebraic environment
    D = Ddeg(w); q = 2 * D; nk = nkey(w); Tq = T + L * q
    qdl = (Tq + q + 1)**2 * q / (2 * p) + 1 / p
    return eps_chk(T) + eps_sim(T) + (T + 1) / p + 2 * (T**2 / pp + 1 / p) + qdl + (D + n + nk + 1) / p + nk / pp

def epsS(T, cap2=True):               # Theorem 9.1, corrupted sender, without n 2^-lam_link; cap 2M' or M'
    edge = (T + 1) * 2.0**-128
    tags = N * m**d * (Mp + 1) * Mp * 2.0**-tau
    cf = 3 * n * (T + 1) * 2.0**-coef
    ext = (T + 1) * 2.0**-128 + T**2 * 2.0**-256
    cap = T**3 * 2.0**(-2 * tau) if cap2 else T**2 * 2.0**-tau
    return edge + tags + cf + (T + 1) / p + ext + cap

def prg(T, u, l):                     # u instances with their own keys or salts, l blocks per key (ideal cipher)
    return 2 * T * 2.0**-128 + u * l * l * 2.0**-128

def epsVS(T, w=16):                   # Theorem 8.1, corrupted sender (eps_lpn modelled as T 2^-150)
    nk = nkey(w)
    return (nk * T * 2.0**-150 + prg(T, 252 * nk, 390) + 252 * nk * (t_lpn + 2) * 2.0**-132
            + 2 * math.sqrt(nk * (T + nk) / pp) + nk * 2.0**-255 + T**2 * 2.0**-255)

def epsVR(T, w=16):                   # Theorem 8.1, corrupted receiver
    nk = nkey(w)
    return prg(T, nk * t_lpn * (h + 1), 2**(h + 1)) + nk * 2.0**-83 + T * (nk + 1) / (pp - 1)

def lg(x): return math.log2(x)
def reach(f, target):                 # log2 T at which log2 f(T) first reaches target
    lo, hi = 0.0, 200.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if lg(f(2.0**mid)) < target: lo = mid
        else: hi = mid
    return lo

def row(name, f):
    v = ["%7.1f" % lg(f(2.0**e)) for e in (64, 96, 128)]
    print("%-34s %s %s %s | 2^%5.1f | 2^%5.1f" % (name, *v, reach(f, -40), reach(f, 0)))

print("log2 p = %.2f, log2 p' = %.2f; Pollard rho: 2^%.1f group operations" % (lg(p), lg(pp), lg(math.sqrt(math.pi * p / 12))))
print("%-34s %7s %7s %7s | %7s | %7s" % ("bound (log2 at T = 2^64, 2^96, 2^128)", "", "", "", "2^-40", "1"))
for w in (16, 8, 1):
    print("w = %d: D = %d (2^%.1f), q = 2D" % (w, Ddeg(w), lg(Ddeg(w))))
    row("  receiver, Theorem 9.1", lambda T, w=w: epsR_std(T, w))
    row("  receiver, Theorem 9.2 (AGM)", lambda T, w=w: epsR_agm(T, w))
row("sender, cap 2M' (computational)", epsS)
row("sender, cap M' (computational)", lambda T: epsS(T, False))
print("sender, statistical part: n 2^-lam_link = 2^%.1f" % lg(n * 2.0**-lam))
row("VOLE, corrupted sender (w = 16)", epsVS)
row("VOLE, corrupted receiver (w = 16)", epsVR)
