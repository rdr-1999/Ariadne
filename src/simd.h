// Eight independent group operations per AVX-512 IFMA vector: F8 holds 8 elements of F_q in
// radix 2^52 (5 limbs), Montgomery form with R = 2^260. Every value lies in [0, 2q) with 52-bit
// limbs, except the lazy sums (below 4q), which only feed multiplications; the Montgomery product
// of inputs below 4q is below 1.5q since 16q < 2^260.
// Point formulas are Jacobian (dbl-2009-l, madd-2007-bl) without the exceptional cases: callers
// only use them where an exceptional case has negligible probability (see the comments below).
#pragma once
#include <immintrin.h>
#include "curve.h"
#include "consts52.h"

namespace ari {
#if defined(__AVX512IFMA__) && defined(__AVX512F__)
#define ARI_SIMD 1
#define ARI_M52 0xFFFFFFFFFFFFFULL
struct alignas(64) F8 { __m512i v[5]; };
ARI_INLINE __m512i bc(uint64_t x) { return _mm512_set1_epi64((long long)x); }

ARI_INLINE void add(F8& r, const F8& a, const F8& b) {  // [0, 2q)
  const __m512i m = bc(ARI_M52);
  __m512i t[5], u[5], c = _mm512_setzero_si512(), d = _mm512_setzero_si512();
  for (int i = 0; i < 5; i++) {
    __m512i x = _mm512_add_epi64(_mm512_add_epi64(a.v[i], b.v[i]), c);
    c = _mm512_srli_epi64(x, 52); t[i] = _mm512_and_si512(x, m);
    __m512i y = _mm512_add_epi64(_mm512_sub_epi64(t[i], bc(k52::Q2[i])), d);
    d = _mm512_srai_epi64(y, 52); u[i] = _mm512_and_si512(y, m);
  }
  __mmask8 neg = _mm512_cmplt_epi64_mask(d, _mm512_setzero_si512());
  for (int i = 0; i < 5; i++) r.v[i] = _mm512_mask_blend_epi64(neg, u[i], t[i]);
}
ARI_INLINE void dbl(F8& r, const F8& a) { add(r, a, a); }
ARI_INLINE void sub(F8& r, const F8& a, const F8& b) {  // [0, 2q)
  const __m512i m = bc(ARI_M52);
  __m512i t[5], c = _mm512_setzero_si512();
  for (int i = 0; i < 5; i++) {
    __m512i x = _mm512_add_epi64(_mm512_sub_epi64(a.v[i], b.v[i]), c);
    c = _mm512_srai_epi64(x, 52); t[i] = _mm512_and_si512(x, m);
  }
  __mmask8 neg = _mm512_cmplt_epi64_mask(c, _mm512_setzero_si512());
  __m512i e = _mm512_setzero_si512();
  for (int i = 0; i < 5; i++) {
    __m512i x = _mm512_add_epi64(_mm512_mask_add_epi64(t[i], neg, t[i], bc(k52::Q2[i])), e);
    e = _mm512_srli_epi64(x, 52); r.v[i] = _mm512_and_si512(x, m);
  }
}
ARI_INLINE void set_zero(F8& r) { for (int i = 0; i < 5; i++) r.v[i] = _mm512_setzero_si512(); }
ARI_INLINE void neg(F8& r, const F8& a) { F8 z; set_zero(z); sub(r, z, a); }
ARI_INLINE void addl(F8& r, const F8& a, const F8& b) {  // lazy: below 4q, feeds mul only
  const __m512i m = bc(ARI_M52);
  __m512i c = _mm512_setzero_si512();
  for (int i = 0; i < 5; i++) {
    __m512i x = _mm512_add_epi64(_mm512_add_epi64(a.v[i], b.v[i]), c);
    c = _mm512_srli_epi64(x, 52); r.v[i] = _mm512_and_si512(x, m);
  }
}
ARI_INLINE void set_const(F8& r, const uint64_t* c) { for (int i = 0; i < 5; i++) r.v[i] = bc(c[i]); }
ARI_INLINE void set_one(F8& r) { set_const(r, k52::ONE); }
ARI_INLINE F8 blend(__mmask8 m, const F8& a, const F8& b) { F8 r; for (int i = 0; i < 5; i++) r.v[i] = _mm512_mask_blend_epi64(m, a.v[i], b.v[i]); return r; }

inline void mul(F8& r, const F8& a, const F8& b) {
  __m512i t[10];
  const __m512i z = _mm512_setzero_si512();
  for (int i = 0; i < 10; i++) t[i] = z;
#pragma GCC unroll 5
  for (int i = 0; i < 5; i++)
#pragma GCC unroll 5
    for (int j = 0; j < 5; j++) {
      t[i + j] = _mm512_madd52lo_epu64(t[i + j], a.v[i], b.v[j]);
      t[i + j + 1] = _mm512_madd52hi_epu64(t[i + j + 1], a.v[i], b.v[j]);
    }
  const __m512i qinv = bc(k52::QINV);
#pragma GCC unroll 5
  for (int i = 0; i < 5; i++) {
    __m512i m = _mm512_madd52lo_epu64(z, t[i], qinv);
#pragma GCC unroll 5
    for (int j = 0; j < 5; j++) {
      t[i + j] = _mm512_madd52lo_epu64(t[i + j], m, bc(k52::Q[j]));
      t[i + j + 1] = _mm512_madd52hi_epu64(t[i + j + 1], m, bc(k52::Q[j]));
    }
    t[i + 1] = _mm512_add_epi64(t[i + 1], _mm512_srli_epi64(t[i], 52));
  }
  const __m512i msk = bc(ARI_M52);
  __m512i c = z;
  for (int j = 0; j < 5; j++) {
    __m512i x = _mm512_add_epi64(t[5 + j], c);
    r.v[j] = _mm512_and_si512(x, msk); c = _mm512_srli_epi64(x, 52);
  }
}
inline void sqr(F8& r, const F8& a) {
  __m512i t[10];
  const __m512i z = _mm512_setzero_si512();
  for (int i = 0; i < 10; i++) t[i] = z;
#pragma GCC unroll 5
  for (int i = 0; i < 5; i++) {
#pragma GCC unroll 5
    for (int j = i + 1; j < 5; j++) {
      t[i + j] = _mm512_madd52lo_epu64(t[i + j], a.v[i], a.v[j]);
      t[i + j + 1] = _mm512_madd52hi_epu64(t[i + j + 1], a.v[i], a.v[j]);
    }
  }
  for (int i = 1; i < 10; i++) t[i] = _mm512_add_epi64(t[i], t[i]);
#pragma GCC unroll 5
  for (int i = 0; i < 5; i++) {
    t[2 * i] = _mm512_madd52lo_epu64(t[2 * i], a.v[i], a.v[i]);
    t[2 * i + 1] = _mm512_madd52hi_epu64(t[2 * i + 1], a.v[i], a.v[i]);
  }
  const __m512i qinv = bc(k52::QINV);
#pragma GCC unroll 5
  for (int i = 0; i < 5; i++) {
    __m512i m = _mm512_madd52lo_epu64(z, t[i], qinv);
#pragma GCC unroll 5
    for (int j = 0; j < 5; j++) {
      t[i + j] = _mm512_madd52lo_epu64(t[i + j], m, bc(k52::Q[j]));
      t[i + j + 1] = _mm512_madd52hi_epu64(t[i + j + 1], m, bc(k52::Q[j]));
    }
    t[i + 1] = _mm512_add_epi64(t[i + 1], _mm512_srli_epi64(t[i], 52));
  }
  const __m512i msk = bc(ARI_M52);
  __m512i c = z;
  for (int j = 0; j < 5; j++) {
    __m512i x = _mm512_add_epi64(t[5 + j], c);
    r.v[j] = _mm512_and_si512(x, msk); c = _mm512_srli_epi64(x, 52);
  }
}
// canonical representative in [0, q)
ARI_INLINE void reduce(F8& r, const F8& a) {
  const __m512i m = bc(ARI_M52);
  __m512i u[5], d = _mm512_setzero_si512();
  for (int i = 0; i < 5; i++) {
    __m512i y = _mm512_add_epi64(_mm512_sub_epi64(a.v[i], bc(k52::Q[i])), d);
    d = _mm512_srai_epi64(y, 52); u[i] = _mm512_and_si512(y, m);
  }
  __mmask8 neg = _mm512_cmplt_epi64_mask(d, _mm512_setzero_si512());
  for (int i = 0; i < 5; i++) r.v[i] = _mm512_mask_blend_epi64(neg, u[i], a.v[i]);
}
ARI_INLINE __mmask8 eq_mask(const F8& a, const F8& b) {
  F8 x, y; reduce(x, a); reduce(y, b);
  __mmask8 m = 0xff;
  for (int i = 0; i < 5; i++) m &= _mm512_cmpeq_epi64_mask(x.v[i], y.v[i]);
  return m;
}
// x^e for a fixed public exponent (4 limbs), 4-bit window
inline void pow_fixed(F8& r, const F8& a, const uint64_t* e) {
  F8 t[16]; set_one(t[0]); t[1] = a;
  for (int i = 2; i < 16; i++) mul(t[i], t[i - 1], a);
  F8 acc; bool started = false;
  for (int i = 63; i >= 0; i--) {
    unsigned nib = (unsigned)((e[i / 16] >> (4 * (i % 16))) & 15);
    if (started) { sqr(acc, acc); sqr(acc, acc); sqr(acc, acc); sqr(acc, acc); }
    if (nib) { if (started) mul(acc, acc, t[nib]); else { acc = t[nib]; started = true; } }
  }
  r = acc;
}
ARI_INLINE void inv(F8& r, const F8& a) { pow_fixed(r, a, k52::QM2); }

// ---------------------------------------------------------------- conversions with the scalar code
// Montgomery-256 (scalar Fq) <-> Montgomery-260 (F8) by one product with a constant
inline void load_fq(F8& r, const Fq* const* src) {  // src[lane] -> lane
  alignas(64) uint64_t L[4][8];
  for (int l = 0; l < 8; l++) for (int i = 0; i < 4; i++) L[i][l] = src[l]->l[i];
  __m512i l0 = _mm512_load_si512(L[0]), l1 = _mm512_load_si512(L[1]), l2 = _mm512_load_si512(L[2]), l3 = _mm512_load_si512(L[3]);
  const __m512i m = bc(ARI_M52);
  F8 x;
  x.v[0] = _mm512_and_si512(l0, m);
  x.v[1] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l0, 52), _mm512_slli_epi64(l1, 12)), m);
  x.v[2] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l1, 40), _mm512_slli_epi64(l2, 24)), m);
  x.v[3] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l2, 28), _mm512_slli_epi64(l3, 36)), m);
  x.v[4] = _mm512_srli_epi64(l3, 16);
  F8 kin; set_const(kin, k52::KIN);
  mul(r, x, kin);
}
inline void store_fq(Fq* const* dst, const F8& a) {
  F8 kout, x; set_const(kout, k52::KOUT);
  mul(x, a, kout); reduce(x, x);
  alignas(64) uint64_t V[5][8];
  for (int i = 0; i < 5; i++) _mm512_store_si512(V[i], x.v[i]);
  for (int l = 0; l < 8; l++) {
    dst[l]->l[0] = V[0][l] | (V[1][l] << 52);
    dst[l]->l[1] = (V[1][l] >> 12) | (V[2][l] << 40);
    dst[l]->l[2] = (V[2][l] >> 24) | (V[3][l] << 28);
    dst[l]->l[3] = (V[3][l] >> 36) | (V[4][l] << 16);
  }
}
// canonical 32-byte big-endian x-coordinates -> F8 (canonical radix-52, NOT Montgomery)
inline void load_canon_be(F8& r, const uint8_t* const* src) {
  alignas(64) uint64_t L[4][8];
  for (int l = 0; l < 8; l++) { uint64_t v[4]; be32_to_limbs(v, src[l]); for (int i = 0; i < 4; i++) L[i][l] = v[i]; }
  __m512i l0 = _mm512_load_si512(L[0]), l1 = _mm512_load_si512(L[1]), l2 = _mm512_load_si512(L[2]), l3 = _mm512_load_si512(L[3]);
  const __m512i m = bc(ARI_M52);
  r.v[0] = _mm512_and_si512(l0, m);
  r.v[1] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l0, 52), _mm512_slli_epi64(l1, 12)), m);
  r.v[2] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l1, 40), _mm512_slli_epi64(l2, 24)), m);
  r.v[3] = _mm512_and_si512(_mm512_or_si512(_mm512_srli_epi64(l2, 28), _mm512_slli_epi64(l3, 36)), m);
  r.v[4] = _mm512_srli_epi64(l3, 16);
}

// ---------------------------------------------------------------- points
struct J8 { F8 x, y, z; };
struct A8 { F8 x, y; };
// dbl-2009-l (a = 0); no exceptional case (the identity is never doubled here)
inline void dbl(J8& r, const J8& p) {
  F8 A, B, C, D, E, F, t, z3, x3, y3;
  sqr(A, p.x); sqr(B, p.y); sqr(C, B);
  addl(t, p.x, B); sqr(t, t); sub(t, t, A); sub(t, t, C); dbl(D, t);
  dbl(E, A); add(E, E, A);
  sqr(F, E);
  mul(z3, p.y, p.z); dbl(z3, z3);
  dbl(t, D); sub(x3, F, t);
  sub(t, D, x3); mul(y3, E, t);
  dbl(C, C); dbl(C, C); dbl(C, C); sub(y3, y3, C);
  r.x = x3; r.y = y3; r.z = z3;
}
// madd-2007-bl without the exceptional cases (p != +-q and p != O)
inline void madd(J8& r, const J8& p, const A8& q) {
  F8 Z1Z1, U2, S2, H, HH, I, J, rr, V, t, X3, Y3, Z3;
  sqr(Z1Z1, p.z);
  mul(U2, q.x, Z1Z1);
  mul(S2, q.y, p.z); mul(S2, S2, Z1Z1);
  sub(H, U2, p.x);
  sub(rr, S2, p.y); dbl(rr, rr);
  sqr(HH, H);
  dbl(I, HH); dbl(I, I);
  mul(J, H, I);
  mul(V, p.x, I);
  sqr(X3, rr); sub(X3, X3, J); sub(X3, X3, V); sub(X3, X3, V);
  sub(t, V, X3); mul(Y3, rr, t); mul(t, p.y, J); dbl(t, t); sub(Y3, Y3, t);
  addl(Z3, p.z, H); sqr(Z3, Z3); sub(Z3, Z3, Z1Z1); sub(Z3, Z3, HH);
  r.x = X3; r.y = Y3; r.z = Z3;
}
// add-2007-bl without the exceptional cases
inline void add(J8& r, const J8& p, const J8& q) {
  F8 Z1Z1, Z2Z2, U1, U2, S1, S2, H, I, J, rr, V, t, X3, Y3, Z3;
  sqr(Z1Z1, p.z); sqr(Z2Z2, q.z);
  mul(U1, p.x, Z2Z2); mul(U2, q.x, Z1Z1);
  mul(S1, p.y, q.z); mul(S1, S1, Z2Z2);
  mul(S2, q.y, p.z); mul(S2, S2, Z1Z1);
  sub(H, U2, U1); sub(rr, S2, S1); dbl(rr, rr);
  dbl(I, H); sqr(I, I);
  mul(J, H, I);
  mul(V, U1, I);
  sqr(X3, rr); sub(X3, X3, J); sub(X3, X3, V); sub(X3, X3, V);
  sub(t, V, X3); mul(Y3, rr, t); mul(t, S1, J); dbl(t, t); sub(Y3, Y3, t);
  addl(Z3, p.z, q.z); sqr(Z3, Z3); sub(Z3, Z3, Z1Z1); sub(Z3, Z3, Z2Z2); mul(Z3, Z3, H);
  r.x = X3; r.y = Y3; r.z = Z3;
}
ARI_INLINE void from_aff(J8& r, const A8& a) { r.x = a.x; r.y = a.y; set_one(r.z); }
ARI_INLINE J8 blend(__mmask8 m, const J8& a, const J8& b) { J8 r; r.x = blend(m, a.x, b.x); r.y = blend(m, a.y, b.y); r.z = blend(m, a.z, b.z); return r; }
// r = tab[idx[lane]] for an 8-entry per-lane table
ARI_INLINE void select8(A8& r, const A8* tab, __m512i idx) {
  r = tab[0];
  for (int e = 1; e < 8; e++) {
    __mmask8 m = _mm512_cmpeq_epi64_mask(idx, bc((uint64_t)e));
    r.x = blend(m, r.x, tab[e].x); r.y = blend(m, r.y, tab[e].y);
  }
}
// lane-wise batch normalization of n Jacobian vectors (one inversion per lane)
inline void to_aff8(A8* out, const J8* in, size_t n) {
  std::vector<F8> pre(n);
  F8 acc; set_one(acc);
  for (size_t i = 0; i < n; i++) { pre[i] = acc; mul(acc, acc, in[i].z); }
  F8 ia; inv(ia, acc);
  for (size_t i = n; i-- > 0;) {
    F8 zi, zi2, zi3; mul(zi, ia, pre[i]); mul(ia, ia, in[i].z);
    sqr(zi2, zi); mul(zi3, zi2, zi);
    mul(out[i].x, in[i].x, zi2); mul(out[i].y, in[i].y, zi3);
  }
}
inline void store_jac(Jac* const* dst, const J8& a) {
  Fq* xs[8]; Fq* ys[8]; Fq* zs[8];
  for (int l = 0; l < 8; l++) { xs[l] = &dst[l]->x; ys[l] = &dst[l]->y; zs[l] = &dst[l]->z; }
  store_fq(xs, a.x); store_fq(ys, a.y); store_fq(zs, a.z);
}
inline void load_aff(A8& r, const Aff* const* src) {
  const Fq* xs[8]; const Fq* ys[8];
  for (int l = 0; l < 8; l++) { xs[l] = &src[l]->x; ys[l] = &src[l]->y; }
  load_fq(r.x, xs); load_fq(r.y, ys);
}
#endif
}  // namespace ari

namespace ari {
#ifdef ARI_SIMD
// ---------------------------------------------------------------- complete formulas (Renes, Costello and
// Batina, EUROCRYPT 2016, Algorithms 8 and 9 for a = 0) in homogeneous projective coordinates, for sums of
// points that the sender influences: no exceptional case, and the identity is (0 : 1 : 0).
inline void rcb_madd(J8& r, const J8& p, const A8& q) {  // q affine, not the identity
  F8 b3; set_const(b3, k52::B3);
  F8 t0, t1, t2, t3, t4, X3, Y3, Z3;
  mul(t0, p.x, q.x); mul(t1, p.y, q.y); addl(t3, q.x, q.y);
  addl(t4, p.x, p.y); mul(t3, t3, t4); add(t4, t0, t1);
  sub(t3, t3, t4); mul(t4, q.y, p.z); add(t4, t4, p.y);
  mul(Y3, q.x, p.z); add(Y3, Y3, p.x); add(X3, t0, t0);
  add(t0, X3, t0); mul(t2, b3, p.z); add(Z3, t1, t2);
  sub(t1, t1, t2); mul(Y3, b3, Y3); mul(X3, t4, Y3);
  mul(t2, t3, t1); sub(X3, t2, X3); mul(Y3, Y3, t0);
  mul(t1, t1, Z3); add(Y3, t1, Y3); mul(t0, t0, t3);
  mul(Z3, Z3, t4); add(Z3, Z3, t0);
  r.x = X3; r.y = Y3; r.z = Z3;
}
inline void rcb_dbl(J8& r, const J8& p) {
  F8 b3; set_const(b3, k52::B3);
  F8 t0, t1, t2, X3, Y3, Z3;
  sqr(t0, p.y); add(Z3, t0, t0); add(Z3, Z3, Z3);
  add(Z3, Z3, Z3); mul(t1, p.y, p.z); sqr(t2, p.z);
  mul(t2, b3, t2); mul(X3, t2, Z3); add(Y3, t0, t2);
  mul(Z3, t1, Z3); add(t1, t2, t2); add(t2, t1, t2);
  sub(t0, t0, t2); mul(Y3, t0, Y3); add(Y3, X3, Y3);
  mul(t1, p.x, p.y); mul(X3, t0, t1); add(X3, X3, X3);
  r.x = X3; r.y = Y3; r.z = Z3;
}
#endif
}  // namespace ari
