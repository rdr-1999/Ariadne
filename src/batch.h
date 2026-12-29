// Batched group operations for the protocol's heavy loops: 8 independent operations per AVX-512
// IFMA vector when available (src/simd.h), scalar code otherwise. tests/test_simd.cpp checks that
// both paths agree exactly.
#pragma once
#include "simd.h"

namespace ari {
// scalar versions (also the reference for the tests)
inline void batch_fixed_g_scalar(Jac* out, const Sc* k, size_t n) { for (size_t i = 0; i < n; i++) fb_g().mul(out[i], k[i]); }
inline void batch_mul_var_scalar(Jac* out, const Aff* P, const Sc* k, size_t n) { for (size_t i = 0; i < n; i++) mul(out[i], P[i], k[i]); }
inline bool batch_decode_scalar(Aff* out, const uint8_t* in, size_t n) {
  for (size_t i = 0; i < n; i++) if (!decode(out[i], in + i * PT)) return false;
  return true;
}

#ifdef ARI_SIMD
// regular signed recoding of an odd 128-bit value into 33 odd digits of width 4 (top digit 1)
inline void recode_regular4(int8_t* d, u128 a) {
  for (int i = 0; i < 32; i++) {
    int v = (int)(a & 31) - 16; d[i] = (int8_t)v;
    a = v >= 0 ? (a - (u128)v) >> 4 : (a + (u128)(-v)) >> 4;
  }
  d[32] = (int8_t)a;
}
// variable base: GLV halves, regular width-4 windows, 64 mixed additions and 128 doublings per
// lane. Exceptional cases need a relation a + b lambda = small (mod p) between the secret partial
// scalars, which has negligible probability; the identity never occurs as an input (callers pass
// decoded points) and lanes with k = 0 are handled separately.
inline void batch_mul_var(Jac* out, const Aff* P, const Sc* k, size_t n) {
  if (!n) return;
  const size_t G = (n + 7) / 8;
  std::vector<int64_t> D1(G * 33 * 8), D2(G * 33 * 8);
  std::vector<__mmask8> fix1(G), fix2(G), flip(G), zero(G);
  std::vector<A8> B1(G), B2(G);
  std::vector<J8> J(G * 8);
  std::vector<A8> T1(G * 8);
  for (size_t g = 0; g < G; g++) {  // recoding and tables of every group
    const size_t m = std::min<size_t>(8, n - g * 8);
    Aff b1[8], b2[8]; const Aff* pb1[8]; const Aff* pb2[8];
    __mmask8 f1 = 0, f2 = 0, fl = 0, z = 0;
    for (int l = 0; l < 8; l++) {
      size_t src = g * 8 + std::min<size_t>((size_t)l, m - 1);
      if (sc_is_zero(k[src]) || P[src].inf) z |= (__mmask8)(1 << l);
      GlvSplit s; glv_split(s, k[src]);
      u128 a = ((u128)s.k1[1] << 64) | s.k1[0], b = ((u128)s.k2[1] << 64) | s.k2[0];
      if (!(a & 1)) { a += 1; f1 |= (__mmask8)(1 << l); }
      if (!(b & 1)) { b += 1; f2 |= (__mmask8)(1 << l); }
      int8_t d1[33], d2[33]; recode_regular4(d1, a); recode_regular4(d2, b);
      for (int i = 0; i < 33; i++) { D1[(g * 33 + i) * 8 + l] = d1[i]; D2[(g * 33 + i) * 8 + l] = d2[i]; }
      const Aff& p = P[src].inf ? fb_g().T[0] : P[src];
      b1[l] = s.n1 ? neg(p) : p;
      b2[l] = endo(p); if (s.n2) b2[l] = neg(b2[l]);
      if (s.n1 != s.n2) fl |= (__mmask8)(1 << l);
      pb1[l] = &b1[l]; pb2[l] = &b2[l];
    }
    fix1[g] = f1; fix2[g] = f2; flip[g] = fl; zero[g] = z;
    load_aff(B1[g], pb1); load_aff(B2[g], pb2);
    J8* t = &J[g * 8];
    from_aff(t[0], B1[g]);
    J8 P2; dbl(P2, t[0]);
    for (int i = 1; i < 8; i++) add(t[i], t[i - 1], P2);
  }
  to_aff8(T1.data(), J.data(), J.size());  // one inversion per lane for the whole batch
  F8 beta; set_const(beta, k52::BETA);
  for (size_t g = 0; g < G; g++) {
    const size_t m = std::min<size_t>(8, n - g * 8);
    const A8* t1 = &T1[g * 8];
    A8 t2[8];
    for (int i = 0; i < 8; i++) { mul(t2[i].x, t1[i].x, beta); F8 ny; neg(ny, t1[i].y); t2[i].y = blend(flip[g], t1[i].y, ny); }
    auto sel = [&](A8& e, const A8* T, const int64_t* dv) {
      __m512i d = _mm512_loadu_si512(dv);
      select8(e, T, _mm512_srli_epi64(_mm512_abs_epi64(d), 1));
      __mmask8 ng = _mm512_cmplt_epi64_mask(d, _mm512_setzero_si512());
      F8 ny; neg(ny, e.y); e.y = blend(ng, e.y, ny);
    };
    A8 e; J8 R;
    sel(e, t1, &D1[(g * 33 + 32) * 8]); from_aff(R, e);
    sel(e, t2, &D2[(g * 33 + 32) * 8]); madd(R, R, e);
    for (int w = 31; w >= 0; w--) {
      dbl(R, R); dbl(R, R); dbl(R, R); dbl(R, R);
      sel(e, t1, &D1[(g * 33 + w) * 8]); madd(R, R, e);
      sel(e, t2, &D2[(g * 33 + w) * 8]); madd(R, R, e);
    }
    if (fix1[g]) { A8 nb = B1[g]; neg(nb.y, B1[g].y); J8 S; madd(S, R, nb); R = blend(fix1[g], R, S); }
    if (fix2[g]) { A8 nb = B2[g]; neg(nb.y, B2[g].y); J8 S; madd(S, R, nb); R = blend(fix2[g], R, S); }
    Jac tmp[8]; Jac* dst[8];
    for (int l = 0; l < 8; l++) dst[l] = &tmp[l];
    store_jac(dst, R);
    for (size_t l = 0; l < m; l++) { if (zero[g] & (1 << l)) set_inf(out[g * 8 + l]); else out[g * 8 + l] = tmp[l]; }
  }
  // The 8-lane formulas skip the exceptional cases (an accumulator equal to plus or minus the point
  // added). One leaves Z = 0, and every later doubling and addition keeps Z = 0. A nonzero scalar
  // times a point of prime order is never the identity, so such a lane is recomputed with the
  // complete scalar code: the output is correct for every input, including scalars chosen by an
  // adversary to hit an exceptional case.
  for (size_t i = 0; i < n; i++)
    if (is_inf(out[i]) && !P[i].inf && !sc_is_zero(k[i])) mul(out[i], P[i], k[i]);
}

// fixed base g: the signed 8-bit comb of FixedBase, the table shared by all lanes (gathers)
struct FixedTable8 {
  std::vector<uint64_t> T;  // entry (w*128 + e): x limbs 0..4, y limbs 0..4 (radix 2^52, Montgomery-260)
  explicit FixedTable8(const FixedBase& fb) : T(fb.T.size() * 10) {
    for (size_t i = 0; i < fb.T.size(); i += 8) {
      const Aff* src[8]; for (int l = 0; l < 8; l++) src[l] = &fb.T[i + l];
      A8 a; load_aff(a, src);
      alignas(64) uint64_t V[10][8];
      for (int j = 0; j < 5; j++) { _mm512_store_si512(V[j], a.x.v[j]); _mm512_store_si512(V[5 + j], a.y.v[j]); }
      for (int l = 0; l < 8; l++) for (int j = 0; j < 10; j++) T[(i + l) * 10 + j] = V[j][l];
    }
  }
};
inline const FixedTable8& ft_g() { static FixedTable8 t(fb_g()); return t; }
inline const FixedTable8& ft_h() { static FixedTable8 t(fb_h()); return t; }
inline void batch_fixed(const FixedBase& fb, const FixedTable8& ft, Jac* out, const Sc* k, size_t n) {
  const long long* base = (const long long*)ft.T.data();
  for (size_t g = 0; g < n; g += 8) {
    const size_t m = std::min<size_t>(8, n - g);
    alignas(64) int64_t D[32][8];
    for (int l = 0; l < 8; l++) {
      int16_t d[32]; FixedBase::recode(d, k[g + std::min<size_t>((size_t)l, m - 1)]);
      for (int w = 0; w < 32; w++) D[w][l] = d[w];
    }
    J8 R; set_one(R.x); set_one(R.y); set_one(R.z);
    __mmask8 inf = 0xff;
    for (int w = 0; w < 32; w++) {
      __m512i d = _mm512_load_si512(D[w]);
      __m512i ad = _mm512_abs_epi64(d);
      __mmask8 nz = _mm512_cmpneq_epi64_mask(d, _mm512_setzero_si512());
      __m512i e1 = _mm512_mask_sub_epi64(_mm512_setzero_si512(), nz, ad, bc(1));  // |d| - 1, or 0
      __m512i idx = _mm512_mullo_epi64(_mm512_add_epi64(e1, bc((uint64_t)w * 128)), bc(10));
      A8 e;
      for (int j = 0; j < 5; j++) {
        e.x.v[j] = _mm512_i64gather_epi64(_mm512_add_epi64(idx, bc((uint64_t)j)), base, 8);
        e.y.v[j] = _mm512_i64gather_epi64(_mm512_add_epi64(idx, bc((uint64_t)(5 + j))), base, 8);
      }
      __mmask8 ng = _mm512_cmplt_epi64_mask(d, _mm512_setzero_si512());
      F8 ny; neg(ny, e.y); e.y = blend(ng, e.y, ny);
      J8 S; madd(S, R, e);
      J8 E; from_aff(E, e);
      J8 nr = blend(inf, S, E);
      R = blend(nz, R, nr);
      inf = (__mmask8)(inf & ~nz);
    }
    Jac tmp[8]; Jac* dst[8];
    for (int l = 0; l < 8; l++) dst[l] = &tmp[l];
    store_jac(dst, R);
    for (size_t l = 0; l < m; l++) { if (inf & (1 << l)) set_inf(out[g + l]); else out[g + l] = tmp[l]; }
  }
  for (size_t i = 0; i < n; i++)  // exceptional cases, as in batch_mul_var
    if (is_inf(out[i]) && !sc_is_zero(k[i])) fb.mul(out[i], k[i]);
}

// decoding with validation, 8 square roots per vector
inline bool batch_decode(Aff* out, const uint8_t* in, size_t n) {
  for (size_t g = 0; g < n; g += 8) {
    const size_t m = std::min<size_t>(8, n - g);
    const uint8_t* xs[8]; __mmask8 odd = 0;
    for (int l = 0; l < 8; l++) {
      const uint8_t* e = in + (g + std::min<size_t>((size_t)l, m - 1)) * PT;
      if (e[0] != 2 && e[0] != 3) return false;
      uint64_t v[4]; be32_to_limbs(v, e + 1); if (!canon_valid<ModQ>(v)) return false;
      xs[l] = e + 1; if (e[0] == 3) odd |= (__mmask8)(1 << l);
    }
    F8 xc, r2, x, rhs, t, y, y2, one;
    load_canon_be(xc, xs); set_const(r2, k52::R2); mul(x, xc, r2);
    sqr(t, x); mul(rhs, t, x); F8 b; set_const(b, k52::B); add(rhs, rhs, b);
    pow_fixed(y, rhs, k52::QSQRT);
    sqr(y2, y);
    if (eq_mask(y2, rhs) != 0xff) return false;
    set_zero(one); one.v[0] = bc(1);
    F8 yc; mul(yc, y, one); reduce(yc, yc);  // canonical y, for its parity
    __mmask8 par = _mm512_test_epi64_mask(yc.v[0], bc(1));
    F8 ny; neg(ny, y); y = blend((__mmask8)(par ^ odd), y, ny);
    Aff tmp[8]; Fq* dx[8]; Fq* dy[8];
    for (int l = 0; l < 8; l++) { dx[l] = &tmp[l].x; dy[l] = &tmp[l].y; tmp[l].inf = false; }
    store_fq(dx, x); store_fq(dy, y);
    for (size_t l = 0; l < m; l++) out[g + l] = tmp[l];
  }
  return true;
}
inline void batch_fixed_g(Jac* out, const Sc* k, size_t n) { batch_fixed(fb_g(), ft_g(), out, k, n); }
inline void batch_fixed_h(Jac* out, const Sc* k, size_t n) { batch_fixed(fb_h(), ft_h(), out, k, n); }
#else
inline void batch_fixed_g(Jac* out, const Sc* k, size_t n) { batch_fixed_g_scalar(out, k, n); }
inline void batch_fixed_h(Jac* out, const Sc* k, size_t n) { for (size_t i = 0; i < n; i++) fb_h().mul(out[i], k[i]); }
inline void batch_mul_var(Jac* out, const Aff* P, const Sc* k, size_t n) { batch_mul_var_scalar(out, P, k, n); }
inline bool batch_decode(Aff* out, const uint8_t* in, size_t n) { return batch_decode_scalar(out, in, n); }
#endif
}  // namespace ari

namespace ari {
// ---------------------------------------------------------------- the edge check's sums
// For 8 independent lists (lane l: points P[s*8+l], Pc[s*8+l] for valid s), compute
// sum_s xi_s P_s and sum_s xi_s Pc_s with 128-bit coefficients xi. The table points are multiples of
// one point (no exceptional case); the accumulators use complete formulas, since the sender can
// choose relations between the points of a class.
struct Proj { Fq x, y, z; };  // homogeneous projective, identity (0:1:0)
inline Aff proj_to_aff(const Proj& p) {
  if (is_zero(p.z)) return aff_inf();
  Fq zi; inv(zi, p.z); Aff a; mul(a.x, p.x, zi); mul(a.y, p.y, zi); a.inf = false; return a;
}
#ifdef ARI_SIMD
inline void msm8_pair(Proj* outP, Proj* outC, const Aff* P, const Aff* Pc, const Sc* xi, const uint8_t* valid, size_t S) {
  static const Aff dummy = g_aff();
  std::vector<J8> J(16 * S);
  std::vector<A8> T(16 * S);  // T[(2s+0)*8 + i] = (2i+1) P_s, T[(2s+1)*8 + i] = (2i+1) Pc_s
  std::vector<int64_t> D(S * 33 * 8);
  std::vector<__mmask8> fix(S), val(S);
  for (size_t s = 0; s < S; s++) {
    const Aff* pp[8]; const Aff* pc[8];
    __mmask8 f = 0, v = 0;
    for (int l = 0; l < 8; l++) {
      size_t i = s * 8 + l;
      bool ok = valid[i] && !P[i].inf && !Pc[i].inf;  // the identity contributes nothing
      pp[l] = ok ? &P[i] : &dummy; pc[l] = ok ? &Pc[i] : &dummy;
      u128 a = ok ? (((u128)xi[i].l[1] << 64) | xi[i].l[0]) : 1;
      if (!(a & 1)) { a += 1; f |= (__mmask8)(1 << l); }
      int8_t d[33]; recode_regular4(d, a);
      for (int w = 0; w < 33; w++) D[(s * 33 + w) * 8 + l] = d[w];
      if (ok) v |= (__mmask8)(1 << l);
    }
    fix[s] = f; val[s] = v;
    for (int side = 0; side < 2; side++) {
      A8 b; load_aff(b, side ? pc : pp);
      J8* t = &J[(2 * s + side) * 8];
      from_aff(t[0], b);
      J8 b2; dbl(b2, t[0]);
      for (int i = 1; i < 8; i++) add(t[i], t[i - 1], b2);
    }
  }
  to_aff8(T.data(), J.data(), J.size());
  J8 R[2];
  for (int side = 0; side < 2; side++) { set_zero(R[side].x); set_one(R[side].y); set_zero(R[side].z); }
  auto step = [&](size_t s, int w) {
    __m512i d = _mm512_loadu_si512(&D[(s * 33 + w) * 8]);
    __m512i idx = _mm512_srli_epi64(_mm512_abs_epi64(d), 1);
    __mmask8 ng = _mm512_cmplt_epi64_mask(d, _mm512_setzero_si512());
    for (int side = 0; side < 2; side++) {
      A8 e; select8(e, &T[(2 * s + side) * 8], idx);
      F8 ny; neg(ny, e.y); e.y = blend(ng, e.y, ny);
      J8 t; rcb_madd(t, R[side], e); R[side] = blend(val[s], R[side], t);
    }
  };
  for (size_t s = 0; s < S; s++) step(s, 32);
  for (int w = 31; w >= 0; w--) {
    for (int side = 0; side < 2; side++) for (int k = 0; k < 4; k++) rcb_dbl(R[side], R[side]);
    for (size_t s = 0; s < S; s++) step(s, w);
  }
  for (size_t s = 0; s < S; s++) {  // even xi was run as xi + 1: subtract the point once
    __mmask8 m = (__mmask8)(fix[s] & val[s]);
    if (!m) continue;
    for (int side = 0; side < 2; side++) {
      A8 e = T[(2 * s + side) * 8]; neg(e.y, e.y);
      J8 t; rcb_madd(t, R[side], e); R[side] = blend(m, R[side], t);
    }
  }
  Fq* dx[8]; Fq* dy[8]; Fq* dz[8];
  for (int side = 0; side < 2; side++) {
    Proj* o = side ? outC : outP;
    for (int l = 0; l < 8; l++) { dx[l] = &o[l].x; dy[l] = &o[l].y; dz[l] = &o[l].z; }
    store_fq(dx, R[side].x); store_fq(dy, R[side].y); store_fq(dz, R[side].z);
  }
}
#endif
}  // namespace ari
