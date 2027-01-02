// SHAKE256 (FIPS 202) with the spec's domain separation, a fixed-key AES PRG, and randomness.
//   H(label, data, n) = SHAKE256("MFPSI/v1" || len(label) || label || data)[0..n)
#pragma once
#include <openssl/rand.h>
#include <wmmintrin.h>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
#include "field.h"

namespace ari {
// ---------------------------------------------------------------- Keccak-f[1600]
static const uint64_t KECCAK_RC[24] = {
    0x0000000000000001ULL, 0x0000000000008082ULL, 0x800000000000808aULL, 0x8000000080008000ULL, 0x000000000000808bULL,
    0x0000000080000001ULL, 0x8000000080008081ULL, 0x8000000000008009ULL, 0x000000000000008aULL, 0x0000000000000088ULL,
    0x0000000080008009ULL, 0x000000008000000aULL, 0x000000008000808bULL, 0x800000000000008bULL, 0x8000000000008089ULL,
    0x8000000000008003ULL, 0x8000000000008002ULL, 0x8000000000000080ULL, 0x000000000000800aULL, 0x800000008000000aULL,
    0x8000000080008081ULL, 0x8000000000008080ULL, 0x0000000080000001ULL, 0x8000000080008008ULL};
ARI_INLINE uint64_t rol64(uint64_t x, int s) { return (x << s) | (x >> ((64 - s) & 63)); }
inline void keccakf(uint64_t A[25]) {
  for (int round = 0; round < 24; round++) {
    uint64_t C[5], D[5];
    for (int x = 0; x < 5; x++) C[x] = A[x] ^ A[x + 5] ^ A[x + 10] ^ A[x + 15] ^ A[x + 20];
    for (int x = 0; x < 5; x++) D[x] = C[(x + 4) % 5] ^ rol64(C[(x + 1) % 5], 1);
    for (int i = 0; i < 25; i++) A[i] ^= D[i % 5];
    // rho and pi
    uint64_t B[25];
    static const int R[25] = {0, 1, 62, 28, 27, 36, 44, 6, 55, 20, 3, 10, 43, 25, 39, 41, 45, 15, 21, 8, 18, 2, 61, 56, 14};
    for (int x = 0; x < 5; x++)
      for (int y = 0; y < 5; y++) B[y + 5 * ((2 * x + 3 * y) % 5)] = rol64(A[x + 5 * y], R[x + 5 * y]);
    // chi
    for (int y = 0; y < 5; y++)
      for (int x = 0; x < 5; x++) A[x + 5 * y] = B[x + 5 * y] ^ (~B[(x + 1) % 5 + 5 * y] & B[(x + 2) % 5 + 5 * y]);
    A[0] ^= KECCAK_RC[round];
  }
}

struct Shake256 {
  static const size_t RATE = 136;
  uint64_t st[25];
  size_t pos = 0;
  bool squeezing = false;
  Shake256() { memset(st, 0, sizeof st); }
  ARI_INLINE void xor_byte(size_t i, uint8_t b) { st[i >> 3] ^= (uint64_t)b << (8 * (i & 7)); }
  Shake256& put(const void* data, size_t n) {
    const uint8_t* p = (const uint8_t*)data;
    while (n) {
      if (pos == 0 && n >= RATE) {  // whole block
        for (size_t i = 0; i < RATE / 8; i++) { uint64_t w; memcpy(&w, p + 8 * i, 8); st[i] ^= w; }
        keccakf(st); p += RATE; n -= RATE; continue;
      }
      size_t take = RATE - pos < n ? RATE - pos : n;
      for (size_t i = 0; i < take; i++) xor_byte(pos + i, p[i]);
      pos += take; p += take; n -= take;
      if (pos == RATE) { keccakf(st); pos = 0; }
    }
    return *this;
  }
  Shake256& put_u8(uint8_t v) { return put(&v, 1); }
  Shake256& put_be(uint64_t v, int nbytes) { uint8_t b[8]; for (int i = 0; i < nbytes; i++) b[i] = (uint8_t)(v >> (8 * (nbytes - 1 - i))); return put(b, nbytes); }
  void finish() { xor_byte(pos, 0x1f); xor_byte(RATE - 1, 0x80); keccakf(st); pos = 0; squeezing = true; }
  void get(void* out, size_t n) {  // may be called repeatedly
    if (!squeezing) finish();
    uint8_t* o = (uint8_t*)out;
    while (n) {
      if (pos == RATE) { keccakf(st); pos = 0; }
      size_t take = RATE - pos < n ? RATE - pos : n;
      for (size_t i = 0; i < take; i++) o[i] = (uint8_t)(st[(pos + i) >> 3] >> (8 * ((pos + i) & 7)));
      pos += take; o += take; n -= take;
    }
  }
};
// The spec's hash: prefix "MFPSI/v1" || len(label) || label
struct Hasher : Shake256 {
  explicit Hasher(const char* label) {
    put("MFPSI/v1", 8); size_t n = strlen(label); put_u8((uint8_t)n); put(label, n);
  }
};
inline std::vector<uint8_t> H(const char* label, const std::vector<uint8_t>& data, size_t n) {
  std::vector<uint8_t> out(n); Hasher h(label); h.put(data.data(), data.size()); h.get(out.data(), n); return out;
}
template <class Mod> inline Fe<Mod> hash_to_field(Hasher& h) { uint8_t b[48]; h.get(b, 48); Fe<Mod> r; from_bytes48(r, b); return r; }

// ---------------------------------------------------------------- AES-128 (AES-NI)
struct Aes128 {
  __m128i rk[11];
  static __m128i expand_step(__m128i k, __m128i t) {
    t = _mm_shuffle_epi32(t, 0xff);
    k = _mm_xor_si128(k, _mm_slli_si128(k, 4)); k = _mm_xor_si128(k, _mm_slli_si128(k, 4)); k = _mm_xor_si128(k, _mm_slli_si128(k, 4));
    return _mm_xor_si128(k, t);
  }
  explicit Aes128(const uint8_t key[16]) { set_key(key); }
  Aes128() { uint8_t z[16] = {0}; set_key(z); }
  void set_key(const uint8_t key[16]) {
    rk[0] = _mm_loadu_si128((const __m128i*)key);
#define ARI_KX(i, c) rk[i] = expand_step(rk[i - 1], _mm_aeskeygenassist_si128(rk[i - 1], c))
    ARI_KX(1, 0x01); ARI_KX(2, 0x02); ARI_KX(3, 0x04); ARI_KX(4, 0x08); ARI_KX(5, 0x10);
    ARI_KX(6, 0x20); ARI_KX(7, 0x40); ARI_KX(8, 0x80); ARI_KX(9, 0x1b); ARI_KX(10, 0x36);
#undef ARI_KX
  }
  ARI_INLINE __m128i enc(__m128i b) const {
    b = _mm_xor_si128(b, rk[0]);
    for (int i = 1; i < 10; i++) b = _mm_aesenc_si128(b, rk[i]);
    return _mm_aesenclast_si128(b, rk[10]);
  }
  template <int K> ARI_INLINE void enc_k(__m128i* b) const {  // K blocks in parallel
    for (int j = 0; j < K; j++) b[j] = _mm_xor_si128(b[j], rk[0]);
    for (int i = 1; i < 10; i++) for (int j = 0; j < K; j++) b[j] = _mm_aesenc_si128(b[j], rk[i]);
    for (int j = 0; j < K; j++) b[j] = _mm_aesenclast_si128(b[j], rk[10]);
  }
};

// ---------------------------------------------------------------- randomness
inline void os_random(void* p, size_t n) {
  if (RAND_bytes((uint8_t*)p, (int)n) != 1) throw std::runtime_error("RAND_bytes failed");
}
// AES-128-CTR stream; seeded from the OS unless a seed is given (tests use fixed seeds)
struct Prg {
  Aes128 aes;
  uint64_t hi = 0x41524941444e45ULL;  // upper half of every counter block: a fixed label, or a per-instance salt
  uint64_t ctr = 0;
  uint8_t buf[128]; size_t avail = 0;
  Prg() { uint8_t k[16]; os_random(k, 16); aes.set_key(k); }
  explicit Prg(const uint8_t seed[16]) : aes(seed) {}
  // a salted stream: distinct salts keep a search over 128-bit seeds from testing several instances at once
  Prg(const uint8_t seed[16], uint64_t salt) : aes(seed), hi(salt) {}
  explicit Prg(uint64_t seed) { uint8_t k[16] = {0}; memcpy(k, &seed, 8); k[15] = 0xa5; aes.set_key(k); }
  void refill() {
    __m128i b[8];
    for (int j = 0; j < 8; j++) b[j] = _mm_set_epi64x((long long)hi, (long long)(ctr + j));
    ctr += 8; aes.enc_k<8>(b);
    for (int j = 0; j < 8; j++) _mm_storeu_si128((__m128i*)(buf + 16 * j), b[j]);
    avail = 128;
  }
  void bytes(void* out, size_t n) {
    uint8_t* o = (uint8_t*)out;
    while (n) {
      if (!avail && n >= 128) {  // whole refills straight into the output (the same stream)
        __m128i b[8];
        for (int j = 0; j < 8; j++) b[j] = _mm_set_epi64x((long long)hi, (long long)(ctr + j));
        ctr += 8; aes.enc_k<8>(b);
        for (int j = 0; j < 8; j++) _mm_storeu_si128((__m128i*)(o + 16 * j), b[j]);
        o += 128; n -= 128; continue;
      }
      if (!avail) refill();
      size_t take = avail < n ? avail : n;
      memcpy(o, buf + 128 - avail, take); avail -= take; o += take; n -= take;
    }
  }
  void seek(uint64_t block) { ctr = block & ~7ULL; avail = 0; refill(); avail = 128 - 16 * (block & 7); }  // next output: block `block`
  uint64_t u64() { uint64_t v; bytes(&v, 8); return v; }
  unsigned bit() { return (unsigned)(u64() & 1); }
  // uniform element of [0, m) for a 4-limb modulus m < 2^255, by rejection
  void below(uint64_t* v, const uint64_t* m) {
    uint64_t mask = ~0ULL >> __builtin_clzll(m[3]);  // keep the bit length of m
    for (;;) { bytes(v, 32); v[3] &= mask; if (lt4(v, m)) return; }
  }
  template <class Mod> Fe<Mod> field(bool nonzero = false) {
    for (;;) { uint64_t v[4]; below(v, Mod::M); Fe<Mod> r; from_canon(r, v); if (!nonzero || !is_zero(r)) return r; }
  }
};
}  // namespace ari

#include <immintrin.h>
namespace ari {
#if defined(__AVX512F__)
#define ARI_KECCAK8 1
// Keccak-f[1600] on 8 states at once: A[i] holds word i of the 8 states
inline void keccakf_x8(__m512i A[25]) {
  static const int R[25] = {0, 1, 62, 28, 27, 36, 44, 6, 55, 20, 3, 10, 43, 25, 39, 41, 45, 15, 21, 8, 18, 2, 61, 56, 14};
  for (int round = 0; round < 24; round++) {
    __m512i C[5], D[5], B[25];
    for (int x = 0; x < 5; x++) C[x] = _mm512_ternarylogic_epi64(_mm512_ternarylogic_epi64(A[x], A[x + 5], A[x + 10], 0x96), A[x + 15], A[x + 20], 0x96);
    for (int x = 0; x < 5; x++) D[x] = _mm512_xor_si512(C[(x + 4) % 5], _mm512_rol_epi64(C[(x + 1) % 5], 1));
    for (int x = 0; x < 5; x++)
      for (int y = 0; y < 5; y++)
        B[y + 5 * ((2 * x + 3 * y) % 5)] = _mm512_rolv_epi64(_mm512_xor_si512(A[x + 5 * y], D[x]), _mm512_set1_epi64(R[x + 5 * y]));
    for (int y = 0; y < 5; y++)
      for (int x = 0; x < 5; x++) A[x + 5 * y] = _mm512_ternarylogic_epi64(B[x + 5 * y], B[(x + 1) % 5 + 5 * y], B[(x + 2) % 5 + 5 * y], 0xD2);
    A[0] = _mm512_xor_si512(A[0], _mm512_set1_epi64((long long)KECCAK_RC[round]));
  }
}
// SHAKE256 of 8 messages, each at most 135 bytes; each output at most 136 bytes
inline void shake256_x8(uint8_t* const* out, size_t outlen, const uint8_t* const* in, const size_t* inlen) {
  alignas(64) uint64_t blk[8][17];
  memset(blk, 0, sizeof blk);
  for (int l = 0; l < 8; l++) {
    uint8_t* b = (uint8_t*)blk[l];
    memcpy(b, in[l], inlen[l]); b[inlen[l]] ^= 0x1f; b[135] ^= 0x80;
  }
  __m512i A[25];
  const __m512i idx = _mm512_set_epi64(7 * 17, 6 * 17, 5 * 17, 4 * 17, 3 * 17, 2 * 17, 17, 0);
  for (int w = 0; w < 17; w++) A[w] = _mm512_i64gather_epi64(_mm512_add_epi64(idx, _mm512_set1_epi64(w)), (const long long*)&blk[0][0], 8);
  for (int w = 17; w < 25; w++) A[w] = _mm512_setzero_si512();
  keccakf_x8(A);
  alignas(64) uint64_t o[17][8];
  for (int w = 0; w < 17; w++) _mm512_store_si512(o[w], A[w]);
  for (int l = 0; l < 8; l++) {
    uint64_t t[17]; for (int w = 0; w < 17; w++) t[w] = o[w][l];
    memcpy(out[l], t, outlen);
  }
}
#endif
}  // namespace ari
