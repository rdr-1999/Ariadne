// Montgomery arithmetic (4x64 limbs) for the three prime fields of Ariadne:
//   Fq  - base field of the curve y^2 = x^3 + 20 (255 bits),
//   Fp  - Z_p, p = group order (255 bits): scalars, PRF exponents and the theta-map,
//   Fpp - F_p', p' = (p-1)/6 (252 bits): the VOLE field.
#pragma once
#include <cstdint>
#include <cstring>
#include <x86intrin.h>
#include "consts.h"

namespace ari {
typedef unsigned __int128 u128;
#define ARI_INLINE inline __attribute__((always_inline))

// ---------------------------------------------------------------- generic 4-limb Montgomery
// "No-carry" CIOS: valid because the top limb of every modulus is below 2^63 - 1.
ARI_INLINE void mont_mul4(uint64_t* r, const uint64_t* a, const uint64_t* b, const uint64_t* m, uint64_t minv) {
  uint64_t t[4];
  {
    u128 x = (u128)a[0] * b[0];
    uint64_t A = (uint64_t)(x >> 64);
    t[0] = (uint64_t)x;
    uint64_t q = t[0] * minv;
    x = (u128)q * m[0] + t[0];
    uint64_t C = (uint64_t)(x >> 64);
#pragma GCC unroll 4
    for (int j = 1; j < 4; j++) {
      x = (u128)a[j] * b[0] + A; A = (uint64_t)(x >> 64); t[j] = (uint64_t)x;
      x = (u128)q * m[j] + t[j] + C; C = (uint64_t)(x >> 64); t[j - 1] = (uint64_t)x;
    }
    t[3] = C + A;
  }
#pragma GCC unroll 4
  for (int i = 1; i < 4; i++) {
    u128 x = (u128)a[0] * b[i] + t[0];
    uint64_t A = (uint64_t)(x >> 64);
    t[0] = (uint64_t)x;
    uint64_t q = t[0] * minv;
    x = (u128)q * m[0] + t[0];
    uint64_t C = (uint64_t)(x >> 64);
#pragma GCC unroll 4
    for (int j = 1; j < 4; j++) {
      x = (u128)a[j] * b[i] + t[j] + A; A = (uint64_t)(x >> 64); t[j] = (uint64_t)x;
      x = (u128)q * m[j] + t[j] + C; C = (uint64_t)(x >> 64); t[j - 1] = (uint64_t)x;
    }
    t[3] = C + A;
  }
  uint64_t s[4];
  unsigned char bw = 0;
  for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, t[j], m[j], (unsigned long long*)&s[j]);
  uint64_t mask = -(uint64_t)bw;
  for (int j = 0; j < 4; j++) r[j] = (t[j] & mask) | (s[j] & ~mask);
}
ARI_INLINE void mod_add4(uint64_t* r, const uint64_t* a, const uint64_t* b, const uint64_t* m) {
  uint64_t t[4], s[4];
  unsigned char c = 0, bw = 0;
  for (int j = 0; j < 4; j++) c = _addcarry_u64(c, a[j], b[j], (unsigned long long*)&t[j]);
  for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, t[j], m[j], (unsigned long long*)&s[j]);
  uint64_t mask = -(uint64_t)bw;  // sums are below 2^256 since m < 2^255
  for (int j = 0; j < 4; j++) r[j] = (t[j] & mask) | (s[j] & ~mask);
}
ARI_INLINE void mod_sub4(uint64_t* r, const uint64_t* a, const uint64_t* b, const uint64_t* m) {
  uint64_t t[4];
  unsigned char bw = 0, c = 0;
  for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, a[j], b[j], (unsigned long long*)&t[j]);
  uint64_t mask = -(uint64_t)bw;
  for (int j = 0; j < 4; j++) c = _addcarry_u64(c, t[j], m[j] & mask, (unsigned long long*)&r[j]);
}
ARI_INLINE bool lt4(const uint64_t* a, const uint64_t* b) {  // a < b
  unsigned char bw = 0; uint64_t t;
  for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, a[j], b[j], (unsigned long long*)&t);
  return bw;
}

// ---------------------------------------------------------------- field types
struct ModQ  { static constexpr const uint64_t* M = k::Q;  static constexpr uint64_t INV = k::Q_INV;  static constexpr const uint64_t* R = k::Q_R;  static constexpr const uint64_t* R2 = k::Q_R2;  static constexpr const uint64_t* R3 = k::Q_R3;  static constexpr const uint64_t* M2 = k::Q_M2; };
struct ModP  { static constexpr const uint64_t* M = k::P;  static constexpr uint64_t INV = k::P_INV;  static constexpr const uint64_t* R = k::P_R;  static constexpr const uint64_t* R2 = k::P_R2;  static constexpr const uint64_t* R3 = k::P_R3;  static constexpr const uint64_t* M2 = k::P_M2; };
struct ModPP { static constexpr const uint64_t* M = k::PP; static constexpr uint64_t INV = k::PP_INV; static constexpr const uint64_t* R = k::PP_R; static constexpr const uint64_t* R2 = k::PP_R2; static constexpr const uint64_t* R3 = k::PP_R3; static constexpr const uint64_t* M2 = k::PP_M2; };

template <class Mod> struct Fe {
  uint64_t l[4];  // Montgomery form, fully reduced
};
typedef Fe<ModQ> Fq;
typedef Fe<ModP> Fp;
typedef Fe<ModPP> Fpp;

template <class Mod> ARI_INLINE void add(Fe<Mod>& r, const Fe<Mod>& a, const Fe<Mod>& b) { mod_add4(r.l, a.l, b.l, Mod::M); }
template <class Mod> ARI_INLINE void sub(Fe<Mod>& r, const Fe<Mod>& a, const Fe<Mod>& b) { mod_sub4(r.l, a.l, b.l, Mod::M); }
template <class Mod> ARI_INLINE void dbl(Fe<Mod>& r, const Fe<Mod>& a) { mod_add4(r.l, a.l, a.l, Mod::M); }
template <class Mod> ARI_INLINE void mul(Fe<Mod>& r, const Fe<Mod>& a, const Fe<Mod>& b) { mont_mul4(r.l, a.l, b.l, Mod::M, Mod::INV); }
template <class Mod> ARI_INLINE void sqr(Fe<Mod>& r, const Fe<Mod>& a) { mont_mul4(r.l, a.l, a.l, Mod::M, Mod::INV); }
template <class Mod> ARI_INLINE void neg(Fe<Mod>& r, const Fe<Mod>& a) { Fe<Mod> z; memset(z.l, 0, 32); mod_sub4(r.l, z.l, a.l, Mod::M); }
template <class Mod> ARI_INLINE bool is_zero(const Fe<Mod>& a) { return (a.l[0] | a.l[1] | a.l[2] | a.l[3]) == 0; }
template <class Mod> ARI_INLINE bool eq(const Fe<Mod>& a, const Fe<Mod>& b) { return ((a.l[0] ^ b.l[0]) | (a.l[1] ^ b.l[1]) | (a.l[2] ^ b.l[2]) | (a.l[3] ^ b.l[3])) == 0; }
template <class Mod> ARI_INLINE void set_zero(Fe<Mod>& r) { memset(r.l, 0, 32); }
template <class Mod> ARI_INLINE void set_one(Fe<Mod>& r) { memcpy(r.l, Mod::R, 32); }
template <class Mod> ARI_INLINE bool is_one(const Fe<Mod>& a) { return memcmp(a.l, Mod::R, 32) == 0; }
template <class Mod> ARI_INLINE Fe<Mod> fe_zero() { Fe<Mod> r; set_zero(r); return r; }
template <class Mod> ARI_INLINE Fe<Mod> fe_one() { Fe<Mod> r; set_one(r); return r; }
// constants given in Montgomery form
template <class Mod> ARI_INLINE Fe<Mod> fe_const(const uint64_t* v) { Fe<Mod> r; memcpy(r.l, v, 32); return r; }

// canonical integer (4 limbs, < m) <-> Montgomery
template <class Mod> ARI_INLINE void from_canon(Fe<Mod>& r, const uint64_t* v) { mont_mul4(r.l, v, Mod::R2, Mod::M, Mod::INV); }
template <class Mod> ARI_INLINE void to_canon(uint64_t* v, const Fe<Mod>& a) { const uint64_t one[4] = {1, 0, 0, 0}; mont_mul4(v, a.l, one, Mod::M, Mod::INV); }
template <class Mod> ARI_INLINE Fe<Mod> fe_u64(uint64_t x) { uint64_t v[4] = {x, 0, 0, 0}; Fe<Mod> r; from_canon(r, v); return r; }
template <class Mod> ARI_INLINE bool canon_valid(const uint64_t* v) { return lt4(v, Mod::M); }

// 32-byte big-endian encodings (the spec's i2b(x, 32))
ARI_INLINE void be32_to_limbs(uint64_t* v, const uint8_t* b) {
  for (int i = 0; i < 4; i++) { uint64_t x = 0; for (int j = 0; j < 8; j++) x = (x << 8) | b[(3 - i) * 8 + j]; v[i] = x; }
}
ARI_INLINE void limbs_to_be32(uint8_t* b, const uint64_t* v) {
  for (int i = 0; i < 4; i++) for (int j = 0; j < 8; j++) b[(3 - i) * 8 + j] = (uint8_t)(v[i] >> (56 - 8 * j));
}
template <class Mod> ARI_INLINE bool from_bytes(Fe<Mod>& r, const uint8_t* b) {  // rejects non-canonical values
  uint64_t v[4]; be32_to_limbs(v, b);
  if (!canon_valid<Mod>(v)) { set_zero(r); return false; }
  from_canon(r, v); return true;
}
template <class Mod> ARI_INLINE void to_bytes(uint8_t* b, const Fe<Mod>& a) { uint64_t v[4]; to_canon(v, a); limbs_to_be32(b, v); }
// 48 big-endian bytes reduced mod m (the spec's H_Zp / H_Fpp)
template <class Mod> inline void from_bytes48(Fe<Mod>& r, const uint8_t* b) {
  uint64_t hi[4] = {0, 0, 0, 0}, lo[4];
  for (int i = 0; i < 2; i++) { uint64_t x = 0; for (int j = 0; j < 8; j++) x = (x << 8) | b[(1 - i) * 8 + j]; hi[i] = x; }
  be32_to_limbs(lo, b + 16);
  while (!lt4(lo, Mod::M)) { unsigned char bw = 0; for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, lo[j], Mod::M[j], (unsigned long long*)&lo[j]); }
  Fe<Mod> a, c;  // value = hi * 2^256 + lo; Montgomery form = hi R^2 + lo R
  mont_mul4(a.l, hi, Mod::R3, Mod::M, Mod::INV);
  mont_mul4(c.l, lo, Mod::R2, Mod::M, Mod::INV);
  add(r, a, c);
}

// exponentiation by a canonical 4-limb exponent (4-bit fixed window; not constant-time in the
// exponent, which is always public here: inverses, square roots, the bit-check challenges)
template <class Mod> inline void pow(Fe<Mod>& r, const Fe<Mod>& a, const uint64_t* e) {
  Fe<Mod> t[16]; set_one(t[0]); t[1] = a;
  for (int i = 2; i < 16; i++) mul(t[i], t[i - 1], a);
  Fe<Mod> acc; set_one(acc);
  bool started = false;
  for (int i = 63; i >= 0; i--) {
    unsigned nib = (unsigned)((e[i / 16] >> (4 * (i % 16))) & 15);
    if (started) { sqr(acc, acc); sqr(acc, acc); sqr(acc, acc); sqr(acc, acc); }
    if (nib) { if (started) mul(acc, acc, t[nib]); else { acc = t[nib]; started = true; } }
  }
  r = acc;
}
template <class Mod> ARI_INLINE void inv(Fe<Mod>& r, const Fe<Mod>& a) { pow(r, a, Mod::M2); }  // a != 0
// r[i] = 1/a[i] for nonzero a[i] (Montgomery's trick); zero inputs give zero
template <class Mod> inline void batch_inv(Fe<Mod>* r, const Fe<Mod>* a, size_t n, Fe<Mod>* scratch) {
  Fe<Mod> acc; set_one(acc);
  for (size_t i = 0; i < n; i++) { scratch[i] = acc; if (!is_zero(a[i])) mul(acc, acc, a[i]); }
  Fe<Mod> ia; inv(ia, acc);
  for (size_t i = n; i-- > 0;) {
    if (is_zero(a[i])) { set_zero(r[i]); continue; }
    Fe<Mod> t; mul(t, ia, scratch[i]); mul(ia, ia, a[i]); r[i] = t;
  }
}
// square root in F_q (q = 3 mod 4); returns false if a is not a square
inline bool sqrt(Fq& r, const Fq& a) {
  Fq s; pow(s, a, k::Q_SQRT);
  Fq c; sqr(c, s);
  if (!eq(c, a)) return false;
  r = s; return true;
}
inline bool canon_is_odd(const Fq& a) { uint64_t v[4]; to_canon(v, a); return v[0] & 1; }

// ---------------------------------------------------------------- 256-bit integer helpers (scalars)
struct U256 { uint64_t l[4]; };
ARI_INLINE bool u256_is_zero(const uint64_t* a) { return (a[0] | a[1] | a[2] | a[3]) == 0; }
ARI_INLINE unsigned u256_bit(const uint64_t* a, int i) { return (unsigned)((a[i >> 6] >> (i & 63)) & 1); }
}  // namespace ari
