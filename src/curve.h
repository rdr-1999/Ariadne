// The group G: y^2 = x^3 + 20 over F_q, prime order p, in Jacobian coordinates (scalar code).
// SEC1 compressed encodings with full validation; GLV + wNAF variable-base multiplication;
// signed 8-bit fixed-base combs; Straus and Pippenger multi-exponentiation.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>
#include "field.h"
#include "hash.h"

namespace ari {
struct Aff { Fq x, y; bool inf; };
struct Jac { Fq x, y, z; };
struct Sc { uint64_t l[4]; };  // canonical scalar in [0, p)

ARI_INLINE Fq curve_b() { return fe_const<ModQ>(k::Q_B); }
ARI_INLINE void set_inf(Jac& r) { set_one(r.x); set_one(r.y); set_zero(r.z); }
ARI_INLINE bool is_inf(const Jac& p) { return is_zero(p.z); }
ARI_INLINE Aff aff_inf() { Aff a; set_zero(a.x); set_zero(a.y); a.inf = true; return a; }
ARI_INLINE void from_aff(Jac& r, const Aff& a) {
  if (a.inf) { set_inf(r); return; }
  r.x = a.x; r.y = a.y; set_one(r.z);
}
ARI_INLINE void neg(Jac& r, const Jac& a) { r.x = a.x; neg(r.y, a.y); r.z = a.z; }
ARI_INLINE Aff neg(const Aff& a) { Aff r = a; neg(r.y, a.y); return r; }
inline Aff make_aff(const uint64_t* xc, const uint64_t* yc) { Aff a; from_canon(a.x, xc); from_canon(a.y, yc); a.inf = false; return a; }
inline Aff g_aff() { return make_aff(k::GX, k::GY); }
inline Aff h_aff() { return make_aff(k::HX, k::HY); }
inline bool on_curve(const Aff& a) {
  if (a.inf) return true;
  Fq l, r; sqr(l, a.y); sqr(r, a.x); mul(r, r, a.x); Fq b = curve_b(); add(r, r, b); return eq(l, r);
}

// dbl-2009-l (a = 0)
inline void dbl(Jac& r, const Jac& p) {
  if (is_inf(p)) { r = p; return; }
  Fq A, B, C, D, E, F, t;
  sqr(A, p.x); sqr(B, p.y); sqr(C, B);
  add(t, p.x, B); sqr(t, t); sub(t, t, A); sub(t, t, C); dbl(D, t);
  dbl(E, A); add(E, E, A);
  sqr(F, E);
  Fq z3; mul(z3, p.y, p.z); dbl(z3, z3);
  Fq x3; dbl(t, D); sub(x3, F, t);
  Fq y3; sub(t, D, x3); mul(y3, E, t);
  dbl(C, C); dbl(C, C); dbl(C, C); sub(y3, y3, C);
  r.x = x3; r.y = y3; r.z = z3;
}
// madd-2007-bl: r = p + q, q affine
inline void madd(Jac& r, const Jac& p, const Aff& q) {
  if (q.inf) { r = p; return; }
  if (is_inf(p)) { from_aff(r, q); return; }
  Fq Z1Z1, U2, S2, H, HH, I, J, rr, V, t;
  sqr(Z1Z1, p.z);
  mul(U2, q.x, Z1Z1);
  mul(S2, q.y, p.z); mul(S2, S2, Z1Z1);
  sub(H, U2, p.x);
  sub(rr, S2, p.y);
  if (is_zero(H)) {
    if (is_zero(rr)) { dbl(r, p); return; }
    set_inf(r); return;
  }
  dbl(rr, rr);
  sqr(HH, H);
  dbl(I, HH); dbl(I, I);
  mul(J, H, I);
  mul(V, p.x, I);
  Fq X3, Y3, Z3;
  sqr(X3, rr); sub(X3, X3, J); sub(X3, X3, V); sub(X3, X3, V);
  sub(t, V, X3); mul(Y3, rr, t); mul(t, p.y, J); dbl(t, t); sub(Y3, Y3, t);
  add(Z3, p.z, H); sqr(Z3, Z3); sub(Z3, Z3, Z1Z1); sub(Z3, Z3, HH);
  r.x = X3; r.y = Y3; r.z = Z3;
}
// add-2007-bl
inline void add(Jac& r, const Jac& p, const Jac& q) {
  if (is_inf(p)) { r = q; return; }
  if (is_inf(q)) { r = p; return; }
  Fq Z1Z1, Z2Z2, U1, U2, S1, S2, H, I, J, rr, V, t;
  sqr(Z1Z1, p.z); sqr(Z2Z2, q.z);
  mul(U1, p.x, Z2Z2); mul(U2, q.x, Z1Z1);
  mul(S1, p.y, q.z); mul(S1, S1, Z2Z2);
  mul(S2, q.y, p.z); mul(S2, S2, Z1Z1);
  sub(H, U2, U1); sub(rr, S2, S1);
  if (is_zero(H)) {
    if (is_zero(rr)) { dbl(r, p); return; }
    set_inf(r); return;
  }
  dbl(rr, rr);
  dbl(I, H); sqr(I, I);
  mul(J, H, I);
  mul(V, U1, I);
  Fq X3, Y3, Z3;
  sqr(X3, rr); sub(X3, X3, J); sub(X3, X3, V); sub(X3, X3, V);
  sub(t, V, X3); mul(Y3, rr, t); mul(t, S1, J); dbl(t, t); sub(Y3, Y3, t);
  add(Z3, p.z, q.z); sqr(Z3, Z3); sub(Z3, Z3, Z1Z1); sub(Z3, Z3, Z2Z2); mul(Z3, Z3, H);
  r.x = X3; r.y = Y3; r.z = Z3;
}
inline Aff to_aff(const Jac& p) {
  if (is_inf(p)) return aff_inf();
  Fq zi, zi2, zi3; inv(zi, p.z); sqr(zi2, zi); mul(zi3, zi2, zi);
  Aff a; mul(a.x, p.x, zi2); mul(a.y, p.y, zi3); a.inf = false; return a;
}
inline void batch_to_aff(Aff* out, const Jac* in, size_t n) {
  std::vector<Fq> z(n), zi(n), scratch(n);
  for (size_t i = 0; i < n; i++) z[i] = in[i].z;
  batch_inv(zi.data(), z.data(), n, scratch.data());
  for (size_t i = 0; i < n; i++) {
    if (is_zero(in[i].z)) { out[i] = aff_inf(); continue; }
    Fq zi2, zi3; sqr(zi2, zi[i]); mul(zi3, zi2, zi[i]);
    mul(out[i].x, in[i].x, zi2); mul(out[i].y, in[i].y, zi3); out[i].inf = false;
  }
}
inline bool jac_eq(const Jac& a, const Jac& b) {
  if (is_inf(a) || is_inf(b)) return is_inf(a) && is_inf(b);
  Fq za2, zb2, l, r; sqr(za2, a.z); sqr(zb2, b.z);
  mul(l, a.x, zb2); mul(r, b.x, za2); if (!eq(l, r)) return false;
  mul(za2, za2, a.z); mul(zb2, zb2, b.z);
  mul(l, a.y, zb2); mul(r, b.y, za2); return eq(l, r);
}
inline bool aff_eq(const Aff& a, const Aff& b) {
  if (a.inf || b.inf) return a.inf && b.inf;
  return eq(a.x, b.x) && eq(a.y, b.y);
}

// ---------------------------------------------------------------- encodings (SEC1 compressed)
static const size_t PT = 33;
inline void encode(uint8_t* out, const Aff& a) {  // a must not be the identity
  uint64_t xv[4], yv[4]; to_canon(xv, a.x); to_canon(yv, a.y);
  out[0] = (uint8_t)(2 + (yv[0] & 1)); limbs_to_be32(out + 1, xv);
}
inline void encode_hash(uint8_t* out, const Aff& a) {  // the spec's enc_hash: zeros for the identity
  if (a.inf) memset(out, 0, PT); else encode(out, a);
}
// full validation: prefix, x < q, x^3 + 20 a square (the twist is weak, so this check matters)
inline bool decode(Aff& r, const uint8_t* in) {
  if (in[0] != 2 && in[0] != 3) return false;
  uint64_t xv[4]; be32_to_limbs(xv, in + 1);
  if (!canon_valid<ModQ>(xv)) return false;
  Fq x; from_canon(x, xv);
  Fq rhs; sqr(rhs, x); mul(rhs, rhs, x); Fq b = curve_b(); add(rhs, rhs, b);
  Fq y; if (!sqrt(y, rhs)) return false;
  if ((unsigned)canon_is_odd(y) != (unsigned)(in[0] - 2)) neg(y, y);
  r.x = x; r.y = y; r.inf = false; return true;
}

// ---------------------------------------------------------------- scalars
inline void sc_from_fp(Sc& s, const Fp& a) { to_canon(s.l, a); }
inline Sc sc_of(const Fp& a) { Sc s; to_canon(s.l, a); return s; }
inline Sc sc_u64(uint64_t v) { Sc s = {{v, 0, 0, 0}}; return s; }
ARI_INLINE bool sc_is_zero(const Sc& s) { return u256_is_zero(s.l); }
inline int sc_bits(const Sc& s) {
  for (int i = 3; i >= 0; i--) if (s.l[i]) return 64 * i + 64 - __builtin_clzll(s.l[i]);
  return 0;
}

// GLV: k = k1 + k2 lambda (mod p), |k1|, |k2| < 2^127 (tools/gen_consts.py checks the bound)
struct GlvSplit { uint64_t k1[2], k2[2]; bool n1, n2; };
namespace glvd {
// (a * g + 2^382) >> 383 for a < 2^255, g < 2^256: at most 129 bits
inline void mulshift(uint64_t* c, const uint64_t* a, const uint64_t* g) {
  uint64_t t[8] = {0};
  for (int i = 0; i < 4; i++) {
    uint64_t carry = 0;
    for (int j = 0; j < 4; j++) { u128 x = (u128)a[i] * g[j] + t[i + j] + carry; t[i + j] = (uint64_t)x; carry = (uint64_t)(x >> 64); }
    t[i + 4] = carry;
  }
  unsigned char cy = _addcarry_u64(0, t[5], 1ULL << 62, (unsigned long long*)&t[5]);  // + 2^382
  cy = _addcarry_u64(cy, t[6], 0, (unsigned long long*)&t[6]); _addcarry_u64(cy, t[7], 0, (unsigned long long*)&t[7]);
  // >> 383 = limb 5 bit 63 onwards
  c[0] = (t[5] >> 63) | (t[6] << 1); c[1] = (t[6] >> 63) | (t[7] << 1); c[2] = t[7] >> 63;
}
// signed 6-limb accumulator += sign * (c (3 limbs) * a (2 limbs))
inline void mac(uint64_t* acc, const uint64_t* c, const uint64_t* a, bool negate) {
  uint64_t t[6] = {0};
  for (int i = 0; i < 3; i++) {
    uint64_t carry = 0;
    for (int j = 0; j < 2; j++) { u128 x = (u128)c[i] * a[j] + t[i + j] + carry; t[i + j] = (uint64_t)x; carry = (uint64_t)(x >> 64); }
    t[i + 2] += carry;
  }
  unsigned char cy = 0;
  if (!negate) { for (int i = 0; i < 6; i++) cy = _addcarry_u64(cy, acc[i], t[i], (unsigned long long*)&acc[i]); }
  else { for (int i = 0; i < 6; i++) cy = _subborrow_u64(cy, acc[i], t[i], (unsigned long long*)&acc[i]); }
}
inline void to_signmag(uint64_t* mag, bool& negative, const uint64_t* v) {
  negative = (int64_t)v[5] < 0;
  uint64_t w[6]; memcpy(w, v, 48);
  if (negative) { unsigned char c = 1; for (int i = 0; i < 6; i++) { w[i] = ~w[i]; c = _addcarry_u64(c, w[i], 0, (unsigned long long*)&w[i]); } }
  mag[0] = w[0]; mag[1] = w[1];
}
}  // namespace glvd
inline void glv_split(GlvSplit& s, const Sc& k) {
  uint64_t c1[3], c2[3];
  glvd::mulshift(c1, k.l, k::GLV_G1); glvd::mulshift(c2, k.l, k::GLV_G2);
  // c1, c2 >= 0 since G1, G2 >= 0 (asserted in gen_consts.py output; see static_assert below)
  uint64_t a[6] = {k.l[0], k.l[1], k.l[2], k.l[3], 0, 0}, b[6] = {0, 0, 0, 0, 0, 0};
  glvd::mac(a, c1, k::GLV_A1, !k::GLV_A1_NEG); glvd::mac(a, c2, k::GLV_A2, !k::GLV_A2_NEG);  // k - c1 a1 - c2 a2
  glvd::mac(b, c1, k::GLV_B1, !k::GLV_B1_NEG); glvd::mac(b, c2, k::GLV_B2, !k::GLV_B2_NEG);  // -c1 b1 - c2 b2
  glvd::to_signmag(s.k1, s.n1, a); glvd::to_signmag(s.k2, s.n2, b);
}
static_assert(!k::GLV_G1_NEG && !k::GLV_G2_NEG, "Babai constants are expected to be nonnegative");

// width-w NAF of a 128-bit magnitude; returns the length
inline int wnaf128(int8_t* out, const uint64_t* mag, int w) {
  uint64_t k[3] = {mag[0], mag[1], 0};
  int n = 0;
  const int64_t full = 1LL << w, half = 1LL << (w - 1);
  while (k[0] | k[1] | k[2]) {
    int8_t d = 0;
    if (k[0] & 1) {
      int64_t m = (int64_t)(k[0] & (uint64_t)(full - 1));
      if (m >= half) m -= full;
      d = (int8_t)m;
      unsigned char c;
      if (m > 0) { c = _subborrow_u64(0, k[0], (uint64_t)m, (unsigned long long*)&k[0]); c = _subborrow_u64(c, k[1], 0, (unsigned long long*)&k[1]); _subborrow_u64(c, k[2], 0, (unsigned long long*)&k[2]); }
      else { c = _addcarry_u64(0, k[0], (uint64_t)(-m), (unsigned long long*)&k[0]); c = _addcarry_u64(c, k[1], 0, (unsigned long long*)&k[1]); _addcarry_u64(c, k[2], 0, (unsigned long long*)&k[2]); }
    }
    out[n++] = d;
    k[0] = (k[0] >> 1) | (k[1] << 63); k[1] = (k[1] >> 1) | (k[2] << 63); k[2] >>= 1;
  }
  return n;
}
// width-w NAF of a 256-bit value
inline int wnaf256(int8_t* out, const uint64_t* v, int w) {
  uint64_t k[5] = {v[0], v[1], v[2], v[3], 0};
  int n = 0;
  const int64_t full = 1LL << w, half = 1LL << (w - 1);
  while (k[0] | k[1] | k[2] | k[3] | k[4]) {
    int8_t d = 0;
    if (k[0] & 1) {
      int64_t m = (int64_t)(k[0] & (uint64_t)(full - 1));
      if (m >= half) m -= full;
      d = (int8_t)m;
      unsigned char c = 0;
      if (m > 0) { c = _subborrow_u64(0, k[0], (uint64_t)m, (unsigned long long*)&k[0]); for (int i = 1; i < 5; i++) c = _subborrow_u64(c, k[i], 0, (unsigned long long*)&k[i]); }
      else { c = _addcarry_u64(0, k[0], (uint64_t)(-m), (unsigned long long*)&k[0]); for (int i = 1; i < 5; i++) c = _addcarry_u64(c, k[i], 0, (unsigned long long*)&k[i]); }
    }
    out[n++] = d;
    for (int i = 0; i < 4; i++) k[i] = (k[i] >> 1) | (k[i + 1] << 63);
    k[4] >>= 1;
  }
  return n;
}
ARI_INLINE Aff endo(const Aff& a) { Aff r = a; Fq b = fe_const<ModQ>(k::BETA); mul(r.x, a.x, b); return r; }

// odd multiples P, 3P, ..., (2n-1)P, affine
inline void odd_multiples(Aff* T, const Aff& P, int n) {
  std::vector<Jac> J(n); from_aff(J[0], P);
  Jac P2; dbl(P2, J[0]);
  for (int i = 1; i < n; i++) add(J[i], J[i - 1], P2);
  batch_to_aff(T, J.data(), n);
}
// variable-base multiplication r = k P (GLV + interleaved wNAF, width 5)
inline void mul(Jac& r, const Aff& P, const Sc& k) {
  set_inf(r);
  if (P.inf || sc_is_zero(k)) return;
  GlvSplit s; glv_split(s, k);
  Aff T1[8], T2[8];
  odd_multiples(T1, P, 8);
  for (int i = 0; i < 8; i++) { T2[i] = endo(T1[i]); if (s.n1) T1[i] = neg(T1[i]); if (s.n2) T2[i] = neg(T2[i]); }
  int8_t d1[132], d2[132];
  int l1 = wnaf128(d1, s.k1, 5), l2 = wnaf128(d2, s.k2, 5);
  for (int i = std::max(l1, l2) - 1; i >= 0; i--) {
    dbl(r, r);
    if (i < l1 && d1[i]) madd(r, r, d1[i] > 0 ? T1[d1[i] >> 1] : neg(T1[(-d1[i]) >> 1]));
    if (i < l2 && d2[i]) madd(r, r, d2[i] > 0 ? T2[d2[i] >> 1] : neg(T2[(-d2[i]) >> 1]));
  }
}
inline Aff mul_aff(const Aff& P, const Sc& k) { Jac r; mul(r, P, k); return to_aff(r); }
// plain double-and-add, for tests
inline void mul_naive(Jac& r, const Aff& P, const Sc& k) {
  set_inf(r);
  for (int i = 255; i >= 0; i--) { dbl(r, r); if (u256_bit(k.l, i)) madd(r, r, P); }
}

// ---------------------------------------------------------------- fixed-base comb (signed 8-bit windows)
struct FixedBase {
  std::vector<Aff> T;  // T[i*128 + j] = (j+1) 256^i B
  void init(const Aff& B) {
    const int W = 32;
    std::vector<Jac> J((size_t)W * 128);
    Jac base; from_aff(base, B);
    for (int i = 0; i < W; i++) {
      J[(size_t)i * 128] = base;
      for (int j = 1; j < 128; j++) add(J[(size_t)i * 128 + j], J[(size_t)i * 128 + j - 1], base);
      dbl(base, J[(size_t)i * 128 + 127]);  // 256 B_i = 2 * (128 B_i)
    }
    T.resize(J.size());
    batch_to_aff(T.data(), J.data(), J.size());
  }
  static void recode(int16_t* d, const Sc& k) {  // 32 signed digits in [-127, 128]
    int carry = 0;
    for (int i = 0; i < 32; i++) {
      int v = (int)((k.l[i >> 3] >> (8 * (i & 7))) & 0xff) + carry;
      if (v > 128) { d[i] = (int16_t)(v - 256); carry = 1; } else { d[i] = (int16_t)v; carry = 0; }
    }
    // k < 2^255, so the top byte is below 0x80 and no carry leaves the last window
  }
  void mul(Jac& r, const Sc& k) const {
    int16_t d[32]; recode(d, k);
    set_inf(r);
    for (int i = 0; i < 32; i++) {
      if (!d[i]) continue;
      const Aff& e = T[(size_t)i * 128 + (size_t)(std::abs(d[i]) - 1)];
      madd(r, r, d[i] > 0 ? e : neg(e));
    }
  }
  Aff mul_aff(const Sc& k) const { Jac r; mul(r, k); return to_aff(r); }
};
inline const FixedBase& fb_g() { static FixedBase f = [] { FixedBase t; t.init(g_aff()); return t; }(); return f; }
inline const FixedBase& fb_h() { static FixedBase f = [] { FixedBase t; t.init(h_aff()); return t; }(); return f; }

// ---------------------------------------------------------------- multi-exponentiation
// Straus with width-4 NAF for few points, Pippenger (signed buckets) for many. nbits bounds the
// scalars (255 for full scalars, 128 for the edge-check coefficients).
inline void msm_straus(Jac& r, const Aff* P, const Sc* k, size_t n, int nbits) {
  set_inf(r);
  if (!n) return;
  std::vector<Aff> T(4 * n);
  std::vector<Jac> J(4 * n);
  for (size_t i = 0; i < n; i++) {
    if (P[i].inf) { for (int j = 0; j < 4; j++) set_inf(J[4 * i + j]); continue; }
    from_aff(J[4 * i], P[i]); Jac P2; dbl(P2, J[4 * i]);
    for (int j = 1; j < 4; j++) add(J[4 * i + j], J[4 * i + j - 1], P2);
  }
  batch_to_aff(T.data(), J.data(), J.size());
  (void)nbits;
  const size_t ST = 264;
  std::vector<int8_t> D(n * ST, 0);
  int L = 0;
  for (size_t i = 0; i < n; i++) { int l = wnaf256(&D[i * ST], k[i].l, 4); L = std::max(L, l); }
  for (int b = L - 1; b >= 0; b--) {
    dbl(r, r);
    for (size_t i = 0; i < n; i++) {
      int8_t d = D[i * ST + b];
      if (d) madd(r, r, d > 0 ? T[4 * i + (d >> 1)] : neg(T[4 * i + ((-d) >> 1)]));
    }
  }
}
inline void msm_pippenger(Jac& r, const Aff* P, const Sc* k, size_t n, int nbits) {
  nbits = 1;
  for (size_t i = 0; i < n; i++) nbits = std::max(nbits, sc_bits(k[i]));
  int c = n < 32 ? 3 : (int)std::max(4.0, std::log2((double)n) - 2.0);
  if (c > 16) c = 16;
  const int nw = (nbits + 1 + c - 1) / c + 1;
  // signed digits in [-2^(c-1), 2^(c-1)]
  std::vector<int32_t> dig(n * (size_t)nw);
  for (size_t i = 0; i < n; i++) {
    int carry = 0;
    for (int w = 0; w < nw; w++) {
      int bit = w * c; uint64_t v = 0;
      for (int b = 0; b < c; b++) if (bit + b < 256 && u256_bit(k[i].l, bit + b)) v |= 1ULL << b;
      int64_t x = (int64_t)v + carry;
      if (x > (1LL << (c - 1))) { x -= 1LL << c; carry = 1; } else carry = 0;
      dig[i * nw + w] = (int32_t)x;
    }
  }
  std::vector<Jac> bucket((size_t)1 << (c - 1));
  set_inf(r);
  for (int w = nw - 1; w >= 0; w--) {
    for (int j = 0; j < c; j++) dbl(r, r);
    for (auto& b : bucket) set_inf(b);
    for (size_t i = 0; i < n; i++) {
      int32_t d = dig[i * nw + w];
      if (d > 0) madd(bucket[d - 1], bucket[d - 1], P[i]);
      else if (d < 0) madd(bucket[-d - 1], bucket[-d - 1], neg(P[i]));
    }
    Jac run, sum; set_inf(run); set_inf(sum);
    for (size_t b = bucket.size(); b-- > 0;) { add(run, run, bucket[b]); add(sum, sum, run); }
    add(r, r, sum);
  }
}
inline void msm(Jac& r, const Aff* P, const Sc* k, size_t n, int nbits = 255) {
  if (n <= 48) msm_straus(r, P, k, n, nbits); else msm_pippenger(r, P, k, n, nbits);
}
inline Aff msm_aff(const std::vector<Aff>& P, const std::vector<Sc>& k, int nbits = 255) {
  Jac r; msm(r, P.data(), k.data(), P.size(), nbits); return to_aff(r);
}

// ---------------------------------------------------------------- hashing to the group (base OTs)
// try-and-increment on public inputs; the output is a uniform group element in the ROM
inline Aff hash_to_group(const char* label, const uint8_t* data, size_t n) {
  for (uint32_t ctr = 0;; ctr++) {
    Hasher h(label); h.put(data, n); h.put_be(ctr, 4);
    uint8_t b[49]; h.get(b, 49);
    Fq x; from_bytes48(x, b);
    Fq rhs; sqr(rhs, x); mul(rhs, rhs, x); Fq bb = curve_b(); add(rhs, rhs, bb);
    Fq y; if (!sqrt(y, rhs)) continue;
    if ((unsigned)canon_is_odd(y) != (unsigned)(b[48] & 1)) neg(y, y);
    Aff a; a.x = x; a.y = y; a.inf = false; return a;
  }
}
}  // namespace ari
