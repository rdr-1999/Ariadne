// F_bVOLE (Figure 4 of the paper) secure against malicious parties, from dual LPN, with key groups.
//
// For each key group g (Params::w; one key Delta_g, and Delta_t = 2^{e_t} Delta_g for its
// positions), the parties make a random VOLE of length n_g = n_inst * |g| with field inputs r: the
// receiver holds (r, M), the sender (Delta_g, K), with M = K + r Delta_g. The receiver then
// derandomizes to its real inputs with one F_p' element per correlation, c = x - r, and the
// sender sets K <- K - c Delta_t; the mask instance keeps x = r. Both scale by 2^{e_t}.
//
// The random VOLE follows Wolverine (Weng et al., S&P 2021) with an expand-accumulate code
// (Boyle et al., CRYPTO 2022) for the expansion:
//   - t single-point VOLEs per group (regular noise: one point per block of 2^h), each a GGM tree
//     whose leaves the receiver learns except at its noise position, through OTs;
//   - base correlations for the noise values from COPEe (Keller et al., CCS 2016): the sender's
//     choice bits in 252 base OTs per group are the bits of Delta_g, so the key is fixed for every
//     correlation by construction; two more base correlations mask the two checks below;
//   - the sender checks a random combination of the COPEe correlations (a MAC check), and the
//     receiver checks the GGM trees with the consistency check of Wolverine over all leaves;
//   - compression of the length-(t 2^h) vectors to n_g outputs: outputs = B * (prefix sums), B
//     sparse with random coefficients, code length t 2^h >= 4 n_g.
//
// Messages: the realization runs before the protocol, so a session has eleven flights,
// V1 | V2 | V3 | V4 | V5 | V6 | M1 | M2 | M3 | M4 | M5:
//   V1, S -> R: Masny-Rindal OT-receiver messages for 128 + 252 n_groups base OTs: the IKNP key s,
//               then the bits of each Delta_g.
//   V2, R -> S: the base-OT sender message; COPEe corrections for t + 2 base correlations per
//               group (the noise values and the two check masks); the IKNP matrix and KOS check for
//               the GGM OTs, whose choice bits are the complements of the noise positions' bits; a
//               16-byte nonce that, with the session, fixes the seed of the code.
//   V3, S -> R: for every GGM level the two masked level sums; for every tree d = K_beta - (sum of
//               its B used leaves) - psi, where psi = leaf_field(XOR of its 2^h - B unused leaves), or 0
//               if 2^h = B. An honest receiver knows every unused leaf; psi stops a receiver that
//               punctures an unused leaf, and so learns every used leaf, from reading K_beta off d.
//   V4, R -> S: per group x' = x* - y* and the COPEe check (y, M) on a random combination of the
//               base correlations. The sender aborts unless M = K + y Delta_g.
//   V5, S -> R: per group the 256-bit H(V_S); the receiver aborts unless it equals H(V_R). A deviating sender
//               passes only if it can compute V_R, which needs the noise positions of every tree it
//               deviated on.
//   V6, R -> S: the derandomization c of every real and sacrificed instance, after the receiver's check.
//
// Why this order (README, "The VOLE"; Section 8 of the paper): before its check, the receiver sends
// nothing computed from its leaves, MACs, LPN outputs or inputs (x' is masked by y*, and the COPEe check
// uses base correlations only). A deviating sender therefore fixes its guess, its reply in V5, without
// information on the noise, and learns only whether the guess holds: the static leakage on the LPN noise
// of Wolverine and Ferret. Everything the receiver sends afterwards (V6, then M2 with the openings of the
// sacrificed instances) comes from checked correlations, and c is masked by the LPN outputs. Sending
// V5 with M1 and V6 with M2 would save two flights, but M1 needs the sacrificed instances' corrections,
// so the sender's reply could then depend on them. The sender checks the COPEe correlations before it
// sends V5, its first message that depends on Delta_g: a receiver that sends inconsistent COPEe
// corrections passes only if it guesses the bits of Delta_g involved (s bits with probability 2^-s;
// using a key needs all of it).
//
// 128-bit level (Section 8 of the paper): no AES key is shared between sessions or between GGM levels. The
// GGM PRG uses one key pair per (group, tree, level) and leaf_field one key per tree, so that every key meets
// at most one input the receiver does not know; with one fixed key, a search over 2^128 / (t h n_groups)
// seeds would find some path node, and then Delta_g. The base-OT expansions (IKNP columns, COPEe) use
// AES-CTR with a salt per transfer and key for the same reason; the tree check draws its coefficients
// from all of F_p', and V5 hashes to 256 bits.
#pragma once
#include <array>
#include "protocol.h"

namespace ari {
// ---------------------------------------------------------------- GF(2^128) and bit matrices
ARI_INLINE void clmul_acc(__m128i& lo, __m128i& hi, __m128i a, __m128i b) {  // (hi:lo) ^= a * b (carry-less)
  __m128i t0 = _mm_clmulepi64_si128(a, b, 0x00), t1 = _mm_clmulepi64_si128(a, b, 0x11);
  __m128i t2 = _mm_xor_si128(_mm_clmulepi64_si128(a, b, 0x10), _mm_clmulepi64_si128(a, b, 0x01));
  lo = _mm_xor_si128(lo, _mm_xor_si128(t0, _mm_slli_si128(t2, 8)));
  hi = _mm_xor_si128(hi, _mm_xor_si128(t1, _mm_srli_si128(t2, 8)));
}
inline __m128i gf128_reduce(__m128i lo, __m128i hi) {  // mod x^128 + x^7 + x^2 + x + 1
  const __m128i P = _mm_set_epi64x(0, 0x87);
  __m128i a = _mm_clmulepi64_si128(hi, P, 0x00);  // x^128..x^191 part
  __m128i b = _mm_clmulepi64_si128(hi, P, 0x01);  // x^192..x^255 part, times x^64
  lo = _mm_xor_si128(lo, a);
  lo = _mm_xor_si128(lo, _mm_slli_si128(b, 8));
  return _mm_xor_si128(lo, _mm_clmulepi64_si128(_mm_srli_si128(b, 8), P, 0x00));
}
inline __m128i gf128_mul(__m128i a, __m128i b) { __m128i lo = _mm_setzero_si128(), hi = lo; clmul_acc(lo, hi, a, b); return gf128_reduce(lo, hi); }
// transpose a 128 x n bit matrix (128 rows of n bits, n a multiple of 128) into n rows of 128 bits
inline void transpose128(__m128i* rows, const uint8_t* cols, size_t n, size_t from = 0, size_t to = (size_t)-1) {
  const size_t nb = n / 8;  // bytes per column
  if (to > n) to = n;
  for (size_t r0 = from; r0 < to; r0 += 8) {  // 8 output rows at a time
    // byte r0/8 of every column holds bit (r0..r0+7) of that column
    alignas(16) uint8_t blk[128];
    for (int c = 0; c < 128; c++) blk[c] = cols[(size_t)c * nb + r0 / 8];
    // blk[c] bit i = M[c][r0+i]; output row r0+i bit c
    for (int i = 0; i < 8; i++) {
      alignas(16) uint16_t out16[8];
      for (int g = 0; g < 8; g++) {
        __m128i v = _mm_load_si128((const __m128i*)(blk + 16 * g));
        out16[g] = (uint16_t)_mm_movemask_epi8(_mm_slli_epi64(v, 7 - i));
      }
      rows[r0 + i] = _mm_load_si128((const __m128i*)out16);
    }
  }
}
inline void prg_bits(uint8_t* out, size_t nbytes, const uint8_t key[16], uint64_t salt) { Prg g(key, salt); g.bytes(out, nbytes); }

// ---------------------------------------------------------------- AES keyed per session and per use
// Both parties derive the same public keys from the session: (g, k, l, 0/1) for the two halves of the GGM
// PRG at level l of tree k of group g, (g, k, 0, 2) for leaf_field in that tree, and one key for tccr, whose
// tweak separates the transfers of a session.
struct VoleAes {
  Aes128 kdf, tc;
  void init(const Bytes& sidv) {
    uint8_t k[16];
    { Hasher h("vole-aes-kdf"); h.put(sidv.data(), 16); h.get(k, 16); kdf.set_key(k); }
    { Hasher h("vole-aes-tccr"); h.put(sidv.data(), 16); h.get(k, 16); tc.set_key(k); }
  }
  void key(Aes128& a, uint32_t g, uint32_t k, uint32_t l, uint32_t use) const {
    __m128i b = kdf.enc(_mm_set_epi32((int)g, (int)k, (int)l, (int)use));
    uint8_t kb[16]; _mm_storeu_si128((__m128i*)kb, b); a.set_key(kb);
  }
};
ARI_INLINE void ggm_children(__m128i x, __m128i& l, __m128i& r, const Aes128& A0, const Aes128& A1) {  // length-doubling PRG
  l = _mm_xor_si128(A0.enc(x), x); r = _mm_xor_si128(A1.enc(x), x);
}
inline void leaf_field(Fpp& out, __m128i x, const Aes128& A) {  // a GGM leaf as a uniform element of F_p' (rejection sampling)
  for (long long c = 1;; c += 2) {
    __m128i b[2] = {_mm_xor_si128(x, _mm_set_epi64x(0, c)), _mm_xor_si128(x, _mm_set_epi64x(0, c + 1))};
    A.enc_k<2>(b);
    b[0] = _mm_xor_si128(b[0], x); b[1] = _mm_xor_si128(b[1], x);
    uint64_t l[4]; memcpy(l, b, 32); l[3] &= (1ULL << 60) - 1;  // 252 bits; p' has 252 bits
    if (lt4(l, k::PP)) { memcpy(out.l, l, 32); return; }  // a uniform value below p' is a uniform Montgomery representation
  }
}
ARI_INLINE __m128i tccr(uint64_t i, __m128i x, const Aes128& P) {  // pi(pi(x) + i) + pi(x): masks the OT messages
  __m128i px = P.enc(x);
  return _mm_xor_si128(P.enc(_mm_xor_si128(px, _mm_set_epi64x(0, (long long)i))), px);
}
// the salt of base OT k's key for choice bit b (the upper half of its AES-CTR counter blocks)
inline uint64_t ot_salt(const Bytes& sidv, uint32_t k, int b) {
  Hasher h("vole-prg-salt"); h.put(sidv.data(), 16); h.put_be(k, 4); h.put_u8((uint8_t)b);
  uint8_t o[8]; h.get(o, 8); uint64_t v; memcpy(&v, o, 8); return v;
}
// a uniformly random element of a 2^128-element subset of F_p' (Montgomery limbs below 2^128)
ARI_INLINE Fpp small_fe(const uint8_t* b) { Fpp r; memcpy(r.l, b, 16); r.l[2] = r.l[3] = 0; return r; }

// ---------------------------------------------------------------- shape and parameters
// noise weight t per key group, code length >= rate n, expander weight kb (terms per output, even).
// t = 128 with kb = 40: tools/lpn_bound.py bounds every linear test by 2^-150 for n <= 2^24 (Appendix A of the paper).
struct LpnCfg { int t = 128; int rate = 4; int kb = 40; };
struct LpnGroup { long n; int pg, h; long B, Nc; size_t ot0, u0, v3off, v3len; };  // block B <= 2^h leaves, code length t B
inline std::vector<LpnGroup> lpn_shape(const Params& prm, const LpnCfg& c) {
  std::vector<LpnGroup> G(prm.n_groups());
  size_t ot = 0, u = 0, off = 0;
  for (int g = 0; g < prm.n_groups(); g++) {
    int pg = (int)prm.group_positions(g).size();
    long n = (long)prm.n_inst * pg;
    long blk = std::max<long>(2, ((long)c.rate * n + c.t - 1) / c.t);
    int h = 1; while ((1L << h) < blk) h++;
    size_t len = (size_t)c.t * h * 32 + (size_t)c.t * 32;
    G[g] = {n, pg, h, blk, (long)c.t * blk, ot, u, off, len};
    ot += (size_t)c.t * h; u += (size_t)(c.t + 2) * 252; off += len;
  }
  return G;
}
inline size_t lpn_rows(size_t m) { size_t r = m + 128 + 64; return (r + 127) / 128 * 128; }
inline long vole_cots(const Params& prm, const LpnCfg& c = LpnCfg()) { auto G = lpn_shape(prm, c); return (long)G.back().ot0 + (long)c.t * G.back().h; }

// ---------------------------------------------------------------- base OTs (Masny-Rindal)
inline Aff ot_h(const Bytes& sidv, uint32_t k, const uint8_t* enc) {
  uint8_t buf[64]; memcpy(buf, sidv.data(), 16); memcpy(buf + 16, &k, 4); memcpy(buf + 20, enc, PT);
  return hash_to_group("vole-ot-h", buf, 20 + PT);
}
inline void ot_kdf(uint8_t key[16], const Bytes& sidv, uint32_t k, int j, const Aff& P) {
  Hasher h("vole-ot-kdf"); h.put(sidv.data(), 16); h.put_be(k, 4); h.put_u8((uint8_t)j);
  uint8_t e[PT]; encode(e, P); h.put(e, PT); h.get(key, 16);
}

// ---------------------------------------------------------------- the expand-accumulate code
// out[k] = sum_l gamma_{k,l} A[pi_{k,l}], with A the prefix sums of z (z is overwritten)
inline void ea_positions(Prg& g, long Nc, int kb, uint64_t* pos, Fpp* gam) {
  uint8_t b[24];
  for (int l = 0; l < kb; l++) { g.bytes(b, 24); uint64_t x; memcpy(&x, b, 8); pos[l] = (uint64_t)(((unsigned __int128)x * (uint64_t)Nc) >> 64); gam[l] = small_fe(b + 8); }
}
// sum_l gamma_l z_l for coefficients from small_fe (Montgomery limbs below 2^128) and reduced z_l: the integer
// products are summed and reduced once, which equals the sum of mul(gamma_l, z_l) (tests/test_vole.cpp checks this).
struct EaAcc {
  u128 a[6];
  ARI_INLINE EaAcc() { for (auto& x : a) x = 0; }
  ARI_INLINE void mac(const uint64_t* g, const Fpp& z) {  // g: the two low limbs; slot k gets at most 4 words per term
#pragma GCC unroll 2
    for (int i = 0; i < 2; i++)
#pragma GCC unroll 4
      for (int j = 0; j < 4; j++) { u128 p = (u128)g[i] * z.l[j]; a[i + j] += (uint64_t)p; a[i + j + 1] += (uint64_t)(p >> 64); }
  }
  ARI_INLINE void mac(const Fpp& g, const Fpp& z) { mac(g.l, z); }
  ARI_INLINE void reduce(Fpp& r) const {  // r = T R^-1 mod p' for T = sum < kb 2^380 < p' R
    uint64_t T[8]; u128 c = 0;
    for (int k = 0; k < 6; k++) { c += a[k]; T[k] = (uint64_t)c; c >>= 64; }
    T[6] = (uint64_t)c; T[7] = 0;
    for (int i = 0; i < 4; i++) {
      const uint64_t q = T[i] * k::PP_INV; u128 cc = 0;
      for (int j = 0; j < 4; j++) { cc += (u128)q * k::PP[j] + T[i + j]; T[i + j] = (uint64_t)cc; cc >>= 64; }
      for (int j = i + 4; j < 8; j++) { cc += T[j]; T[j] = (uint64_t)cc; cc >>= 64; }
    }
    uint64_t s[4]; unsigned char bw = 0;  // T[4..7] < 2 p'
    for (int j = 0; j < 4; j++) bw = _subborrow_u64(bw, T[4 + j], k::PP[j], (unsigned long long*)&s[j]);
    const uint64_t mask = -(uint64_t)bw;
    for (int j = 0; j < 4; j++) r.l[j] = (T[4 + j] & mask) | (s[j] & ~mask);
  }
};
inline void ea_expand_dense(std::vector<Fpp>& z, Fpp* out, long n, const uint8_t seed[16], int kb, int threads) {
  const size_t Nc = z.size(), nch = std::max<size_t>(1, std::min<size_t>(256, Nc / 4096));
  std::vector<Fpp> cs(nch + 1, fe_zero<ModPP>());
  parallel_for(nch, threads, [&](size_t lo, size_t hi) {
    for (size_t c = lo; c < hi; c++) { size_t a = Nc * c / nch, e = Nc * (c + 1) / nch; for (size_t i = a + 1; i < e; i++) add(z[i], z[i], z[i - 1]); cs[c + 1] = z[e - 1]; }
  });
  for (size_t c = 1; c <= nch; c++) add(cs[c], cs[c], cs[c - 1]);
  parallel_for(nch, threads, [&](size_t lo, size_t hi) {
    for (size_t c = lo; c < hi; c++) { if (!c) continue; size_t a = Nc * c / nch, e = Nc * (c + 1) / nch; for (size_t i = a; i < e; i++) add(z[i], z[i], cs[c]); }
  });
  const size_t bpo = (size_t)kb * 24 / 16;  // PRG blocks per output (kb even)
  parallel_for((size_t)n, threads, [&](size_t lo, size_t hi) {
    const size_t B = 64; Prg g(seed); g.seek(lo * bpo); std::vector<uint64_t> raw(B * kb * 3), pos(B * kb);
    for (size_t k0 = lo; k0 < hi; k0 += B) {  // the terms of 64 outputs as in ea_positions, prefetched, then the sums
      const size_t nb = std::min(B, hi - k0), m = nb * kb;
      g.bytes(raw.data(), m * 24);
      for (size_t i = 0; i < m; i++) { pos[i] = (uint64_t)(((u128)raw[3 * i] * Nc) >> 64); _mm_prefetch((const char*)&z[pos[i]], _MM_HINT_T0); }
      for (size_t i = 0; i < nb; i++) {
        EaAcc acc; const size_t o = i * kb;
        for (int l = 0; l < kb; l++) acc.mac(&raw[3 * (o + l) + 1], z[pos[o + l]]);
        acc.reduce(out[k0 + i]);
      }
    }
  }, 1024);
}
// the same map on the regular sparse vector with value beta_k at k B + alpha_k
inline void ea_expand_sparse(const std::vector<uint32_t>& alpha, const std::vector<Fpp>& beta, long Bk, Fpp* out, long n, long Nc, const uint8_t seed[16], int kb, int threads) {
  std::vector<Fpp> PB(beta.size() + 1, fe_zero<ModPP>());
  for (size_t k = 0; k < beta.size(); k++) add(PB[k + 1], PB[k], beta[k]);
  const size_t bpo = (size_t)kb * 24 / 16;
  parallel_for((size_t)n, threads, [&](size_t lo, size_t hi) {
    Prg g(seed); g.seek(lo * bpo); std::vector<uint64_t> raw((size_t)kb * 3);
    const uint64_t bk = (uint64_t)Bk, rcp = (uint64_t)((((u128)1) << 64) / bk);  // pos / bk by a multiplication, then one fix-up
    for (size_t k = lo; k < hi; k++) {
      g.bytes(raw.data(), (size_t)kb * 24);  // the terms of output k, as in ea_positions
      EaAcc acc;
      for (int l = 0; l < kb; l++) {
        const uint64_t p = (uint64_t)(((u128)raw[3 * l] * (uint64_t)Nc) >> 64);
        uint64_t b = (uint64_t)(((u128)p * rcp) >> 64); if ((b + 1) * bk <= p) b++;
        size_t cnt = (size_t)b + ((p - b * bk) >= alpha[b] ? 1 : 0); acc.mac(&raw[3 * l + 1], PB[cnt]);
      }
      acc.reduce(out[k]);
    }
  }, 1024);
}
// the code's seed: from the session and a nonce of the receiver (in V2), so that nobody can search for a
// code outside the 2^-40 of seeds for which the LPN bound of the paper is not proven
inline void code_seed(uint8_t s[16], const Bytes& sidv, const uint8_t cn[16], int g) { Hasher h("vole-code"); h.put(sidv.data(), 16); h.put(cn, 16); h.put_be((uint32_t)g, 4); h.get(s, 16); }
inline void chk_seed(uint8_t s[16], const Bytes& sidv, int g, const uint8_t* part, size_t len) { Hasher h("vole-chk"); h.put(sidv.data(), 16); h.put_be((uint32_t)g, 4); h.put(part, len); h.get(s, 16); }
// the tree check's coefficient chi_i: a uniform element of F_p', by rejection sampling from AES(seed) at
// counter blocks (i, c) (random access, so that chi_sum can split the sum)
ARI_INLINE void chi_elem(Fpp& out, const Aes128& A, uint64_t i) {
  for (long long c = 0;; c += 2) {
    __m128i b[2] = {_mm_set_epi64x(c, (long long)i), _mm_set_epi64x(c + 1, (long long)i)};
    A.enc_k<2>(b);
    uint64_t l[4]; memcpy(l, b, 32); l[3] &= (1ULL << 60) - 1;
    if (lt4(l, k::PP)) { memcpy(out.l, l, 32); return; }  // uniform Montgomery representation
  }
}
inline Fpp chi_sum(const std::vector<Fpp>& z, const uint8_t seed[16], int threads) {  // sum chi_i z_i
  const size_t n = z.size(), nch = std::max<size_t>(1, std::min<size_t>(256, n / 4096));
  std::vector<Fpp> part(nch, fe_zero<ModPP>());
  const Aes128 A(seed);
  parallel_for(nch, threads, [&](size_t lo, size_t hi) {
    for (size_t c = lo; c < hi; c++) {
      size_t a = n * c / nch, e = n * (c + 1) / nch; Fpp t, ch;
      for (size_t i = a; i < e; i++) { chi_elem(ch, A, i); mul(t, ch, z[i]); add(part[c], part[c], t); }
    }
  });
  Fpp s = fe_zero<ModPP>(); for (auto& p : part) add(s, s, p); return s;
}
inline Fpp chi_at(const uint8_t seed[16], size_t i) { const Aes128 A(seed); Fpp r; chi_elem(r, A, i); return r; }
inline void copee_seed(uint8_t s[16], const Bytes& sidv, int g, const uint8_t* part, size_t len) { Hasher h("vole-copee"); h.put(sidv.data(), 16); h.put_be((uint32_t)g, 4); h.put(part, len); h.get(s, 16); }
inline void chk_hash(uint8_t out[32], const Bytes& sidv, int g, const Fpp& V, const char* label = "vole-eq") { uint8_t b[32]; to_bytes(b, V); Hasher h(label); h.put(sidv.data(), 16); h.put_be((uint32_t)g, 4); h.put(b, 32); h.get(out, 32); }

// ---------------------------------------------------------------- states
// deviations for the tests (tests/test_vole.cpp); skip_check makes the sender skip its COPEe check
struct LvoleTamper { long ggm_ot = -1; long d_tree = -1; long copee_u = -1; int xprime_g = -1; int copee_chk_g = -1; long kos_byte = -1; bool skip_check = false; long unused_leaf = -1; };
struct LvoleS {
  Bytes sidv; LpnCfg cfg; std::vector<LpnGroup> G; LvoleTamper tam; VoleAes aes; uint8_t cn[16];  // cn: the receiver's code nonce
  uint8_t s[16]; std::vector<Sc> a; std::vector<Fpp> Dg;
  std::vector<std::vector<Fpp>> Kb;  // per group: the t + 2 base keys (noise values, GGM check mask, COPEe check mask)
  std::vector<std::array<uint8_t, 16>> rho;  // per group: the seed of the COPEe check's coefficients
  std::vector<Fpp> AS;  // per group: sum chi_i v_i - K*_g
  std::vector<Fpp> VS;  // per group: V_S, after V4
};
struct LvoleR {
  Bytes sidv; LpnCfg cfg; std::vector<LpnGroup> G; LvoleTamper tam; VoleAes aes; uint8_t cn[16];  // cn: the code nonce
  std::vector<std::array<uint8_t, 16>> k0, k1;  // base-OT sender keys
  std::vector<uint8_t> x; std::vector<__m128i> t;  // IKNP
  std::vector<std::vector<uint32_t>> alpha; std::vector<std::vector<Fpp>> beta, Mb;  // per group: noise, base inputs and MACs (t + 2: the noise values, the GGM check mask y*, the COPEe check mask)
  std::vector<std::vector<Fpp>> r;  // per group: random inputs
  std::vector<Fpp> X;  // final inputs (mask instance: r)
  std::vector<Fpp> VR;  // per group: V_R
  bool confirmed = false;  // set by lvole_confirm; the malicious schedule sends V6 (and M2) only afterwards
};
inline uint32_t base_ot_count(const Params& prm) { return 128u + 252u * (uint32_t)prm.n_groups(); }
inline int base_choice(const LvoleS& S, uint32_t k) {
  if (k < 128) return (S.s[k / 8] >> (k % 8)) & 1;
  uint32_t g = (k - 128) / 252, i = (k - 128) % 252; uint64_t c[4]; to_canon(c, S.Dg[g]); return (int)u256_bit(c, (int)i);
}

// ---------------------------------------------------------------- V1 (S)
inline Bytes lvole_v1(const Params& prm, const LpnCfg& cfg, Prg& rng, LvoleS& S, const Bytes& sidv, int threads) {
  S.sidv = sidv; S.cfg = cfg; S.G = lpn_shape(prm, cfg); S.aes.init(sidv); rng.bytes(S.s, 16);
  S.Dg.resize(prm.n_groups()); for (auto& d : S.Dg) d = rng.field<ModPP>(true);
  const uint32_t nb = base_ot_count(prm);
  S.a.resize(nb); std::vector<std::array<uint8_t, 32>> seeds(nb);
  for (uint32_t k = 0; k < nb; k++) { S.a[k] = sc_of(rng.field<ModP>(true)); rng.bytes(seeds[k].data(), 32); }
  std::vector<Aff> mine(nb), other(nb);
  parallel_for(nb, threads, [&](size_t lo, size_t hi) {
    std::vector<Jac> J(hi - lo); batch_fixed_g(J.data(), &S.a[lo], hi - lo);
    for (size_t k = lo; k < hi; k++) {
      other[k] = hash_to_group("vole-ot-rand", seeds[k].data(), 32);
      uint8_t eo[PT]; encode(eo, other[k]);
      Jac hn; from_aff(hn, neg(ot_h(sidv, (uint32_t)k, eo))); add(J[k - lo], J[k - lo], hn);
      mine[k] = to_aff(J[k - lo]);  // r_c = a G - H(r_{1-c})
    }
  }, 64);
  Writer w;
  for (uint32_t k = 0; k < nb; k++) { if (base_choice(S, k) == 0) { w.point(mine[k]); w.point(other[k]); } else { w.point(other[k]); w.point(mine[k]); } }
  return w.b;
}

// ---------------------------------------------------------------- V2 (R)
inline Bytes lvole_v2(const Params& prm, const LpnCfg& cfg, const std::vector<Fpp>& X, Prg& rng, const Bytes& v1, LvoleR& R, const Bytes& sidv, int threads) {
  R.sidv = sidv; R.cfg = cfg; R.G = lpn_shape(prm, cfg); R.aes.init(sidv);
  const uint32_t nb = base_ot_count(prm);
  Reader rd(v1);
  std::vector<Aff> r0(nb), r1(nb);
  for (uint32_t k = 0; k < nb; k++) { r0[k] = rd.point(); r1[k] = rd.point(); }
  rd.done();
  Sc b = sc_of(rng.field<ModP>(true));
  Aff A = fb_g().mul_aff(b);
  R.k0.resize(nb); R.k1.resize(nb);
  parallel_for(nb, threads, [&](size_t lo, size_t hi) {
    const size_t m = hi - lo; std::vector<Aff> P(2 * m); std::vector<Sc> bs(2 * m, b); std::vector<Jac> J(2 * m);
    for (size_t k = lo; k < hi; k++) {
      uint8_t e0[PT], e1[PT]; encode(e0, r0[k]); encode(e1, r1[k]);
      Jac t; from_aff(t, r0[k]); madd(t, t, ot_h(sidv, (uint32_t)k, e1)); P[2 * (k - lo)] = to_aff(t);
      from_aff(t, r1[k]); madd(t, t, ot_h(sidv, (uint32_t)k, e0)); P[2 * (k - lo) + 1] = to_aff(t);
    }
    batch_mul_var(J.data(), P.data(), bs.data(), 2 * m); batch_to_aff(P.data(), J.data(), 2 * m);
    for (size_t k = lo; k < hi; k++) { ot_kdf(R.k0[k].data(), sidv, (uint32_t)k, 0, P[2 * (k - lo)]); ot_kdf(R.k1[k].data(), sidv, (uint32_t)k, 1, P[2 * (k - lo) + 1]); }
  }, 64);
  Writer w; w.point(A);
  // noise and base inputs: per group t noise values and positions, the GGM check mask y* and the COPEe check mask
  const int t = cfg.t, ng = prm.n_groups(), tb = t + 2;
  R.alpha.assign(ng, {}); R.beta.assign(ng, {}); R.Mb.assign(ng, {}); R.r.assign(ng, {});
  for (int g = 0; g < ng; g++) {
    R.alpha[g].resize(t); R.beta[g].resize(tb);
    const uint64_t Bg = (uint64_t)R.G[g].B, lim = Bg * (~0ULL / Bg);  // uniform noise positions: reject the top partial block
    for (int k = 0; k < t; k++) { uint64_t a; do a = rng.u64(); while (a >= lim); R.alpha[g][k] = (uint32_t)(a % Bg); R.beta[g][k] = rng.field<ModPP>(true); }
    R.beta[g][t] = rng.field<ModPP>(); R.beta[g][t + 1] = rng.field<ModPP>();
    for (int k = 0; k < t; k++)  // tests only: a receiver that punctures leaf B, which no block uses
      if (R.tam.unused_leaf == (long)g * t + k && (1L << R.G[g].h) > R.G[g].B) R.alpha[g][k] = (uint32_t)R.G[g].B;
  }
  // COPEe: u_{g,i,l} = T0 - T1 + y_l, with T_b = PRF(k_b of OT 128 + 252 g + i, l); M_l = -sum_i 2^i T0
  std::vector<uint8_t> U((size_t)ng * tb * 252 * 32);
  std::vector<Fpp> T0buf((size_t)ng * tb * 252);
  parallel_for((size_t)ng * 252, threads, [&](size_t lo, size_t hi) {
    for (size_t gi = lo; gi < hi; gi++) {
      const int g = (int)(gi / 252), i = (int)(gi % 252); const uint32_t k = 128 + (uint32_t)gi;
      Prg p0(R.k0[k].data(), ot_salt(sidv, k, 0)), p1(R.k1[k].data(), ot_salt(sidv, k, 1)); uint8_t b0[48], b1[48];
      for (int l = 0; l < tb; l++) {
        p0.bytes(b0, 48); p1.bytes(b1, 48); Fpp T0, T1, uu; from_bytes48(T0, b0); from_bytes48(T1, b1);
        sub(uu, T0, T1); add(uu, uu, R.beta[g][l]);
        if (R.tam.copee_u == (long)(gi * tb + l)) add(uu, uu, fe_u64<ModPP>(1));
        const size_t idx = ((size_t)g * tb + l) * 252 + i;
        to_bytes(&U[idx * 32], uu); T0buf[idx] = T0;
      }
    }
  }, 4);
  for (int g = 0; g < ng; g++) R.Mb[g].assign(tb, fe_zero<ModPP>());
  parallel_for((size_t)ng * tb, threads, [&](size_t lo, size_t hi) {
    for (size_t gl = lo; gl < hi; gl++) {
      Fpp acc; set_zero(acc);
      for (int i = 251; i >= 0; i--) { dbl(acc, acc); add(acc, acc, T0buf[gl * 252 + i]); }
      neg(R.Mb[gl / tb][gl % tb], acc);
    }
  }, 16);
  w.put(U.data(), U.size());
  // IKNP and KOS for the GGM OTs: choice bit = complement of the noise position's bit at that level (MSB first)
  const size_t m = (size_t)R.G.back().ot0 + (size_t)t * R.G.back().h, mp = lpn_rows(m), nbb = mp / 8;
  R.x.assign(mp, 0);
  for (int g = 0; g < ng; g++)
    for (int k = 0; k < t; k++)
      for (int l = 0; l < R.G[g].h; l++) R.x[R.G[g].ot0 + (size_t)k * R.G[g].h + l] = (uint8_t)(1 - ((R.alpha[g][k] >> (R.G[g].h - 1 - l)) & 1));
  for (size_t j = m; j < mp; j++) R.x[j] = (uint8_t)rng.bit();
  std::vector<uint8_t> xb(nbb, 0);
  for (size_t j = 0; j < mp; j++) xb[j / 8] |= (uint8_t)(R.x[j] << (j % 8));
  std::vector<uint8_t> tcols(128 * nbb), u(128 * nbb);
  parallel_for(128, threads, [&](size_t lo, size_t hi) {
    std::vector<uint8_t> g1(nbb);
    for (size_t k = lo; k < hi; k++) {
      prg_bits(&tcols[k * nbb], nbb, R.k0[k].data(), ot_salt(sidv, (uint32_t)k, 0)); prg_bits(g1.data(), nbb, R.k1[k].data(), ot_salt(sidv, (uint32_t)k, 1));
      for (size_t i = 0; i < nbb; i++) u[k * nbb + i] = tcols[k * nbb + i] ^ g1[i] ^ xb[i];
    }
  });
  if (R.tam.kos_byte >= 0) u[(size_t)R.tam.kos_byte % u.size()] ^= 1;
  w.put(u.data(), u.size());
  R.t.resize(mp);
  parallel_for(mp / 128, threads, [&](size_t lo, size_t hi) { transpose128(R.t.data(), tcols.data(), mp, lo * 128, hi * 128); });
  uint8_t seed[16]; { Hasher h("vole-kos"); h.put(sidv.data(), 16); h.put(u.data(), u.size()); h.get(seed, 16); }
  __m128i xs = _mm_setzero_si128(), tlo = xs, thi = xs;
  { Prg chi(seed); for (size_t j = 0; j < mp; j++) { __m128i c; chi.bytes(&c, 16); if (R.x[j]) xs = _mm_xor_si128(xs, c); clmul_acc(tlo, thi, R.t[j], c); } }
  __m128i tt = gf128_reduce(tlo, thi);
  w.put(&xs, 16); w.put(&tt, 16);
  rng.bytes(R.cn, 16); w.put(R.cn, 16);  // the code nonce
  // the random inputs r; the derandomization c = x - r travels in V6, after the receiver's check, so that
  // the sender's guess (its reply in V5) cannot depend on it
  R.X = X;
  const long mask = prm.N + prm.lam_link;
  for (int g = 0; g < ng; g++) {
    uint8_t cs[16]; code_seed(cs, sidv, R.cn, g); R.r[g].resize(R.G[g].n);
    std::vector<Fpp> bt(R.beta[g].begin(), R.beta[g].begin() + t);
    ea_expand_sparse(R.alpha[g], bt, R.G[g].B, R.r[g].data(), R.G[g].n, R.G[g].Nc, cs, cfg.kb, threads);
  }
  for (int tp = 0; tp < prm.n_pos; tp++) {  // the mask instance keeps x = r
    const int g = prm.group_of(tp);
    R.X[(size_t)mask * prm.n_pos + tp] = R.r[g][(size_t)mask * R.G[g].pg + prm.expo_of(tp)];
  }
  return w.b;
}
// the derandomization c = x - r of instances [e0, e1) (the receiver's inputs X, its random inputs r)
inline Bytes lvole_corrections(const Params& prm, const LvoleR& R, long e0, long e1, int threads) {
  const int n = prm.n_pos;
  Bytes C((size_t)(e1 - e0) * n * 32);
  parallel_for((size_t)(e1 - e0), threads, [&](size_t lo, size_t hi) {
    for (size_t i = lo; i < hi; i++) {
      const size_t e = (size_t)e0 + i;
      for (int tp = 0; tp < n; tp++) {
        const int g = prm.group_of(tp);
        Fpp c; sub(c, R.X[e * n + tp], R.r[g][e * R.G[g].pg + prm.expo_of(tp)]); to_bytes(&C[(i * n + tp) * 32], c);
      }
    }
  }, 64);
  return C;
}
// the sender's side: K <- K - c Delta_t on instances [e0, e1)
inline void lvole_apply(const Params& prm, const uint8_t* C, VoleS& out, long e0, long e1, int threads) {
  const int n = prm.n_pos;
  std::vector<int> bad((size_t)(e1 - e0), 0);
  parallel_for((size_t)(e1 - e0), threads, [&](size_t lo, size_t hi) {
    for (size_t i = lo; i < hi; i++) {
      const size_t e = (size_t)e0 + i;
      for (int tp = 0; tp < n; tp++) {
        Fpp c, cd; if (!from_bytes(c, C + (i * n + tp) * 32)) { bad[i] = 1; break; }
        mul(cd, c, out.Delta[tp]); sub(out.K[e * n + tp], out.K[e * n + tp], cd);
      }
    }
  }, 64);
  if (std::count(bad.begin(), bad.end(), 1)) throw Abort("non-canonical F_p' element");
}

// ---------------------------------------------------------------- V3 (S)
inline Bytes lvole_v3(const Params& prm, const Bytes& v2, Prg& rng, LvoleS& S, VoleS& out, int threads) {
  const int t = S.cfg.t, ng = prm.n_groups(), tb = t + 2; const uint32_t nb = base_ot_count(prm);
  const size_t m = (size_t)S.G.back().ot0 + (size_t)t * S.G.back().h, mp = lpn_rows(m), nbb = mp / 8;
  Reader rd(v2);
  Aff A = rd.point();
  const uint8_t* U = rd.take((size_t)ng * tb * 252 * 32);
  const uint8_t* u = rd.take(128 * nbb);
  __m128i xs, tt; memcpy(&xs, rd.take(16), 16); memcpy(&tt, rd.take(16), 16);
  memcpy(S.cn, rd.take(16), 16);  // the receiver's code nonce
  rd.done();
  std::vector<std::array<uint8_t, 16>> key(nb);  // base-OT keys for S's choices
  parallel_for(nb, threads, [&](size_t lo, size_t hi) {
    const size_t mm = hi - lo; std::vector<Aff> P(mm, A); std::vector<Jac> J(mm);
    batch_mul_var(J.data(), P.data(), &S.a[lo], mm); batch_to_aff(P.data(), J.data(), mm);
    for (size_t k = lo; k < hi; k++) ot_kdf(key[k].data(), S.sidv, (uint32_t)k, base_choice(S, (uint32_t)k), P[k - lo]);
  }, 64);
  // IKNP rows and the KOS check
  std::vector<uint8_t> qcols(128 * nbb);
  parallel_for(128, threads, [&](size_t lo, size_t hi) {
    for (size_t k = lo; k < hi; k++) {
      prg_bits(&qcols[k * nbb], nbb, key[k].data(), ot_salt(S.sidv, (uint32_t)k, base_choice(S, (uint32_t)k)));
      if (base_choice(S, (uint32_t)k)) for (size_t i = 0; i < nbb; i++) qcols[k * nbb + i] ^= u[k * nbb + i];
    }
  });
  std::vector<__m128i> q(mp);
  parallel_for(mp / 128, threads, [&](size_t lo, size_t hi) { transpose128(q.data(), qcols.data(), mp, lo * 128, hi * 128); });
  __m128i Sk; memcpy(&Sk, S.s, 16);
  uint8_t seed[16]; { Hasher h("vole-kos"); h.put(S.sidv.data(), 16); h.put(u, 128 * nbb); h.get(seed, 16); }
  { __m128i qlo = _mm_setzero_si128(), qhi = qlo; Prg chi(seed);
    for (size_t j = 0; j < mp; j++) { __m128i c; chi.bytes(&c, 16); clmul_acc(qlo, qhi, q[j], c); }
    __m128i qq = _mm_xor_si128(gf128_reduce(qlo, qhi), gf128_mul(xs, Sk));
    if (!_mm_test_all_ones(_mm_cmpeq_epi8(qq, tt))) throw Abort("sender: OT extension check failed"); }
  // COPEe: q_{g,i,l} = T_{delta_i} + delta_i u = T0 + delta_i y_l, so K_l = -sum_i 2^i q_{g,i,l}
  std::vector<Fpp> Qbuf((size_t)ng * tb * 252); std::vector<int> badu((size_t)ng * 252, 0);
  parallel_for((size_t)ng * 252, threads, [&](size_t lo, size_t hi) {
    for (size_t gi = lo; gi < hi; gi++) {
      const int g = (int)(gi / 252), i = (int)(gi % 252); const uint32_t k = 128 + (uint32_t)gi; const int del = base_choice(S, k);
      Prg p(key[k].data(), ot_salt(S.sidv, k, del)); uint8_t b[48];
      for (int l = 0; l < tb; l++) {
        p.bytes(b, 48); Fpp T; from_bytes48(T, b);
        const size_t idx = ((size_t)g * tb + l) * 252 + i;
        if (del) { Fpp uu; if (!from_bytes(uu, &U[idx * 32])) { badu[gi] = 1; continue; } add(T, T, uu); }
        Qbuf[idx] = T;
      }
    }
  }, 4);
  if (std::count(badu.begin(), badu.end(), 1)) throw Abort("non-canonical F_p' element");
  S.Kb.assign(ng, std::vector<Fpp>(tb));
  std::vector<std::vector<Fpp>>& Kb = S.Kb;
  parallel_for((size_t)ng * tb, threads, [&](size_t lo, size_t hi) {
    for (size_t gl = lo; gl < hi; gl++) { Fpp acc; set_zero(acc); for (int i = 251; i >= 0; i--) { dbl(acc, acc); add(acc, acc, Qbuf[gl * 252 + i]); } neg(Kb[gl / tb][gl % tb], acc); }
  }, 16);
  // per group: GGM trees, masked level sums, d, the check value and the expansion (the keys of the random
  // VOLE; the derandomization follows in lvole_derand, on V6)
  out.Delta = group_deltas(prm, S.Dg); out.K.assign((size_t)prm.n_inst * prm.n_pos, fe_zero<ModPP>());
  S.AS.assign(ng, fe_zero<ModPP>()); S.rho.assign(ng, {});
  Writer w; w.b.resize(S.G.back().v3off + S.G.back().v3len);
  for (int g = 0; g < ng; g++) {
    const LpnGroup& Gg = S.G[g]; const int h = Gg.h; const size_t L = (size_t)Gg.B;  // leaves used per tree
    std::vector<Fpp> v(Gg.Nc);
    std::vector<__m128i> ls0((size_t)t * h), ls1((size_t)t * h), seeds(t);
    std::vector<Fpp> dsum(t);
    for (int k = 0; k < t; k++) rng.bytes(&seeds[k], 16);
    parallel_for((size_t)t, threads, [&](size_t lo, size_t hi) {
      std::vector<__m128i> cur, nxt;
      for (size_t k = lo; k < hi; k++) {
        cur.assign(1, seeds[k]);
        for (int l = 0; l < h; l++) {
          Aes128 A0, A1; S.aes.key(A0, (uint32_t)g, (uint32_t)k, (uint32_t)l, 0); S.aes.key(A1, (uint32_t)g, (uint32_t)k, (uint32_t)l, 1);
          nxt.resize(cur.size() * 2); __m128i s0 = _mm_setzero_si128(), s1 = s0;
          for (size_t i = 0; i < cur.size(); i++) { ggm_children(cur[i], nxt[2 * i], nxt[2 * i + 1], A0, A1); s0 = _mm_xor_si128(s0, nxt[2 * i]); s1 = _mm_xor_si128(s1, nxt[2 * i + 1]); }
          ls0[k * h + l] = s0; ls1[k * h + l] = s1; cur.swap(nxt);
        }
        Aes128 AL; S.aes.key(AL, (uint32_t)g, (uint32_t)k, 0, 2);
        Fpp sum; set_zero(sum);
        for (size_t i = 0; i < L; i++) { leaf_field(v[k * L + i], cur[i], AL); add(sum, sum, v[k * L + i]); }
        if (cur.size() > L) {  // psi = leaf_field(XOR of the unused leaves)
          __m128i xu = _mm_setzero_si128(); for (size_t i = L; i < cur.size(); i++) xu = _mm_xor_si128(xu, cur[i]);
          Fpp psi; leaf_field(psi, xu, AL); add(sum, sum, psi);
        }
        dsum[k] = sum;
      }
    });
    uint8_t* part = w.b.data() + Gg.v3off;
    for (int k = 0; k < t; k++)
      for (int l = 0; l < h; l++) {
        const size_t j = Gg.ot0 + (size_t)k * h + l;
        __m128i m0 = _mm_xor_si128(ls0[k * h + l], tccr(j, q[j], S.aes.tc)), m1 = _mm_xor_si128(ls1[k * h + l], tccr(j, _mm_xor_si128(q[j], Sk), S.aes.tc));
        if (S.tam.ggm_ot == (long)j) m0 = _mm_xor_si128(m0, _mm_set_epi64x(0, 1));
        _mm_storeu_si128((__m128i*)(part + ((size_t)k * h + l) * 32), m0); _mm_storeu_si128((__m128i*)(part + ((size_t)k * h + l) * 32 + 16), m1);
      }
    for (int k = 0; k < t; k++) {
      Fpp d; sub(d, Kb[g][k], dsum[k]);
      if (S.tam.d_tree == (long)g * t + k) add(d, d, fe_u64<ModPP>(1));
      to_bytes(part + (size_t)t * h * 32 + (size_t)k * 32, d);
    }
    uint8_t cseed[16]; chk_seed(cseed, S.sidv, g, part, Gg.v3len);
    copee_seed(S.rho[g].data(), S.sidv, g, part, Gg.v3len);
    sub(S.AS[g], chi_sum(v, cseed, threads), Kb[g][t]);
    uint8_t es[16]; code_seed(es, S.sidv, S.cn, g);
    std::vector<Fpp> Kg(Gg.n);
    ea_expand_dense(v, Kg.data(), Gg.n, es, S.cfg.kb, threads);
    std::vector<Fpp>().swap(v);
    const std::vector<int> P = prm.group_positions(g);
    parallel_for((size_t)prm.n_inst, threads, [&](size_t lo, size_t hi) {
      for (size_t e = lo; e < hi; e++)
        for (int qi = 0; qi < Gg.pg; qi++) {
          const int tp = P[qi]; Fpp Kv = Kg[e * Gg.pg + qi];
          for (int x = 0; x < prm.expo_of(tp); x++) dbl(Kv, Kv);
          out.K[e * prm.n_pos + tp] = Kv;
        }
    }, 64);
  }
  return w.b;
}

// ---------------------------------------------------------------- V4 (R)
inline Bytes lvole_v4(const Params& prm, const Bytes& v3, LvoleR& R, VoleR& out, int threads) {
  const int t = R.cfg.t, ng = prm.n_groups();
  if (v3.size() != R.G.back().v3off + R.G.back().v3len) throw Abort("short message");
  out.X = R.X; out.M.assign((size_t)prm.n_inst * prm.n_pos, fe_zero<ModPP>());
  Writer w;
  for (int g = 0; g < ng; g++) {
    const LpnGroup& Gg = R.G[g]; const int h = Gg.h; const size_t L = (size_t)Gg.B;  // leaves used per tree
    const uint8_t* part = v3.data() + Gg.v3off;
    std::vector<Fpp> wv(Gg.Nc); std::vector<int> bad(t, 0);
    parallel_for((size_t)t, threads, [&](size_t lo, size_t hi) {
      std::vector<__m128i> cur, nxt;
      for (size_t k = lo; k < hi; k++) {
        const uint32_t al = R.alpha[g][k];
        cur.assign(1, _mm_setzero_si128()); size_t p = 0;  // p: index of the unknown node on the path to alpha
        for (int l = 0; l < h; l++) {
          const int b = (int)((al >> (h - 1 - l)) & 1), side = 1 - b;
          const size_t j = Gg.ot0 + k * h + l;
          __m128i msg = _mm_loadu_si128((const __m128i*)(part + (k * h + l) * 32 + 16 * side));
          msg = _mm_xor_si128(msg, tccr(j, R.t[j], R.aes.tc));  // the level sum of side 1 - b
          Aes128 A0, A1; R.aes.key(A0, (uint32_t)g, (uint32_t)k, (uint32_t)l, 0); R.aes.key(A1, (uint32_t)g, (uint32_t)k, (uint32_t)l, 1);
          nxt.assign(cur.size() * 2, _mm_setzero_si128());
          __m128i known = _mm_setzero_si128();
          for (size_t i = 0; i < cur.size(); i++) {
            if (i == p) continue;
            ggm_children(cur[i], nxt[2 * i], nxt[2 * i + 1], A0, A1);
            known = _mm_xor_si128(known, nxt[2 * i + side]);
          }
          nxt[2 * p + side] = _mm_xor_si128(msg, known);
          p = 2 * p + b; cur.swap(nxt);
        }
        Aes128 AL; R.aes.key(AL, (uint32_t)g, (uint32_t)k, 0, 2);
        Fpp sum; set_zero(sum);
        for (size_t i = 0; i < L; i++) { if (i == al) continue; leaf_field(wv[k * L + i], cur[i], AL); add(sum, sum, wv[k * L + i]); }
        if (cur.size() > L) {  // psi from the unused leaves, all known since al < B
          __m128i xu = _mm_setzero_si128(); for (size_t i = L; i < cur.size(); i++) xu = _mm_xor_si128(xu, cur[i]);
          Fpp psi; leaf_field(psi, xu, AL); add(sum, sum, psi);
        }
        Fpp d; if (!from_bytes(d, part + (size_t)t * h * 32 + k * 32)) { bad[k] = 1; continue; }
        Fpp wa; sub(wa, R.Mb[g][k], d); sub(wa, wa, sum); wv[k * L + al] = wa;  // = v_alpha + beta Delta
      }
    });
    if (std::count(bad.begin(), bad.end(), 1)) throw Abort("non-canonical F_p' element");
    uint8_t cseed[16]; chk_seed(cseed, R.sidv, g, part, Gg.v3len);
    Fpp VR; sub(VR, chi_sum(wv, cseed, threads), R.Mb[g][t]);
    if (g == 0) R.VR.assign(ng, fe_zero<ModPP>());
    R.VR[g] = VR;
    Fpp xs; set_zero(xs);
    for (int k = 0; k < t; k++) { Fpp c; mul(c, chi_at(cseed, (size_t)k * L + R.alpha[g][k]), R.beta[g][k]); add(xs, xs, c); }
    Fpp xp; sub(xp, xs, R.beta[g][t]);
    if (R.tam.xprime_g == g) add(xp, xp, fe_u64<ModPP>(1));
    w.field(xp);
    // the COPEe check: y = sum_{l <= t} rho_l y_l + y_{t+1} and its MAC, from the base correlations alone
    { uint8_t rs[16]; copee_seed(rs, R.sidv, g, part, Gg.v3len); Prg pr(rs);
      Fpp yc = R.beta[g][t + 1], mc = R.Mb[g][t + 1], tq;
      for (int l = 0; l <= t; l++) { Fpp rho = pr.field<ModPP>(); mul(tq, rho, R.beta[g][l]); add(yc, yc, tq); mul(tq, rho, R.Mb[g][l]); add(mc, mc, tq); }
      if (R.tam.copee_chk_g == g) add(yc, yc, fe_u64<ModPP>(1));
      w.field(yc); w.field(mc); }
    uint8_t es[16]; code_seed(es, R.sidv, R.cn, g);
    std::vector<Fpp> Mg(Gg.n);
    ea_expand_dense(wv, Mg.data(), Gg.n, es, R.cfg.kb, threads);
    const std::vector<int> P = prm.group_positions(g);
    for (long e = 0; e < prm.n_inst; e++)
      for (int qi = 0; qi < Gg.pg; qi++) {
        const int tp = P[qi]; Fpp Mv = Mg[(size_t)e * Gg.pg + qi];
        for (int x = 0; x < prm.expo_of(tp); x++) dbl(Mv, Mv);
        out.M[(size_t)e * prm.n_pos + tp] = Mv;
      }
  }
  return w.b;
}

// ---------------------------------------------------------------- the check (S), on V4
// The sender checks the COPEe correlations (M = K + y Delta_g on a random combination) before it reveals
// anything that depends on Delta_g, and computes V_S for V5.
inline void lvole_check(const Params& prm, const Bytes& v4, LvoleS& S) {
  const int t = S.cfg.t, ng = prm.n_groups();
  Reader rd(v4);
  S.VS.assign(ng, fe_zero<ModPP>());
  for (int g = 0; g < ng; g++) {
    Fpp xp, yc, mc;
    if (!from_bytes(xp, rd.take(32))) throw Abort("non-canonical F_p' element");
    if (!from_bytes(yc, rd.take(32)) || !from_bytes(mc, rd.take(32))) throw Abort("non-canonical F_p' element");
    Prg pr(S.rho[g].data()); Fpp kc = S.Kb[g][t + 1], tq;
    for (int l = 0; l <= t; l++) { Fpp rho = pr.field<ModPP>(); mul(tq, rho, S.Kb[g][l]); add(kc, kc, tq); }
    mul(tq, yc, S.Dg[g]); add(kc, kc, tq);
    if (!eq(kc, mc) && !S.tam.skip_check) throw Abort("sender: COPEe check failed");
    mul(tq, xp, S.Dg[g]); add(S.VS[g], S.AS[g], tq);
  }
  rd.done();
}
// V5 (S): the 256-bit H(V_S) per group
inline Bytes lvole_v5(const Params& prm, const LvoleS& S) {
  Writer w; for (int g = 0; g < prm.n_groups(); g++) { uint8_t h[32]; chk_hash(h, S.sidv, g, S.VS[g]); w.put(h, 32); }
  return w.b;
}
// V5 received (R): before the receiver sends anything computed from its MACs, LPN outputs or inputs (V6, M2)
inline void lvole_confirm(const Params& prm, const Bytes& v5, LvoleR& R) {
  Reader rd(v5);
  for (int g = 0; g < prm.n_groups(); g++) { uint8_t h[32]; chk_hash(h, R.sidv, g, R.VR[g]); if (memcmp(h, rd.take(32), 32)) throw Abort("receiver: VOLE consistency check failed"); }
  rd.done();
  R.confirmed = true;
}
// V6 (R): the derandomization of every real and sacrificed instance (the mask instance keeps x = r).
// The malicious schedule sends it only after lvole_confirm; the semi-honest variant sends it with V4.
inline Bytes lvole_v6(const Params& prm, const LvoleR& R, int threads) {
  if (prm.full && !R.confirmed) throw std::logic_error("lvole_v6 before the receiver's check (lvole_confirm)");
  return lvole_corrections(prm, R, 0, prm.N + prm.lam_link, threads);
}
// V6 received (S): K <- K - c Delta_t on every real and sacrificed instance
inline void lvole_derand(const Params& prm, const Bytes& v6, VoleS& out, int threads) {
  if (v6.size() != (size_t)(prm.N + prm.lam_link) * prm.n_pos * 32) throw Abort("short message");
  lvole_apply(prm, v6.data(), out, 0, prm.N + prm.lam_link, threads);
}
}  // namespace ari
