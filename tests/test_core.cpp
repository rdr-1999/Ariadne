// Correctness tests for the fields, SHAKE256, the curve and multi-exponentiation.
#include <openssl/evp.h>
#include <cstdio>
#include <string>
#include "../src/curve.h"
using namespace ari;

static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)
static std::string hex(const uint8_t* b, size_t n) { static const char* d = "0123456789abcdef"; std::string s; for (size_t i = 0; i < n; i++) { s += d[b[i] >> 4]; s += d[b[i] & 15]; } return s; }
static std::vector<uint8_t> unhex(const std::string& s) { std::vector<uint8_t> v; for (size_t i = 0; i + 1 < s.size(); i += 2) v.push_back((uint8_t)std::stoi(s.substr(i, 2), nullptr, 16)); return v; }
template <class Mod> static std::string fe_hex(const Fe<Mod>& a) { uint8_t b[32]; to_bytes(b, a); return hex(b, 32); }

int main() {
  Prg rng(1);
  // SHAKE256 against OpenSSL
  for (int len : {0, 1, 7, 135, 136, 137, 271, 272, 1000}) {
    std::vector<uint8_t> in(len); rng.bytes(in.data(), len);
    for (int outlen : {1, 32, 136, 137, 300}) {
      std::vector<uint8_t> a(outlen), b(outlen);
      Shake256 s; s.put(in.data(), in.size()); s.get(a.data(), outlen);
      EVP_MD_CTX* c = EVP_MD_CTX_new(); EVP_DigestInit_ex(c, EVP_shake256(), nullptr); EVP_DigestUpdate(c, in.data(), in.size()); EVP_DigestFinalXOF(c, b.data(), outlen); EVP_MD_CTX_free(c);
      CHECK(a == b);
    }
  }
  // spec vectors (tools/ref/test_vectors.json)
  {
    auto enc = unhex("4d465053492d7631020a0000000000000003000000060000000603000102030801");
    for (int i = 0; i < 16; i++) enc.push_back((uint8_t)i);
    for (int i = 16; i < 32; i++) enc.push_back((uint8_t)i);
    auto sid = H("sid", enc, 32);
    CHECK(hex(sid.data(), 32) == "fb228ab5ab3ff770eb9049c9dcdf678de08dc3e94f611d1ddf3423bc2a3f1db7");
    Hasher h1("fs-link"); h1.put("abc", 3); Fp z = hash_to_field<ModP>(h1);
    CHECK(fe_hex(z) == "05bdf3347caf7384acb40df60f60670560f0d97a84d5a0a3bd885fb13675140d");
    Hasher h2("bitchk"); h2.put(sid.data(), 32); uint8_t zero16[16] = {0}; h2.put(zero16, 16); h2.put_be(3, 2);
    Fpp c = hash_to_field<ModPP>(h2);
    CHECK(fe_hex(c) == "072a68f62223b636e217b2cc1a9106db175dccf878ce98eb6589b40cb6bf31fd");
    uint8_t e[33]; encode(e, g_aff()); CHECK(hex(e, 33) == "0202958b76a5b4c176973d2058c22e60d889a42154cade671b0e3dd97c6e703ca6");
    encode(e, h_aff()); CHECK(hex(e, 33) == "023a3fd49e71f82a06b2ade1acb3f8436f23a12d514c085b3421669206c218e19b");
  }
  // fields
  for (int i = 0; i < 200; i++) {
    Fq a = rng.field<ModQ>(), b = rng.field<ModQ>(true), c, d;
    inv(c, b); mul(d, a, b); mul(d, d, c); CHECK(eq(d, a));
    sqr(c, a); Fq s; CHECK(sqrt(s, c)); Fq s2; sqr(s2, s); CHECK(eq(s2, c));
    uint8_t buf[32]; to_bytes(buf, a); Fq e; CHECK(from_bytes(e, buf)); CHECK(eq(e, a));
    add(c, a, b); sub(c, c, b); CHECK(eq(c, a));
    Fp x = rng.field<ModP>(true), xi, o; inv(xi, x); mul(o, x, xi); CHECK(is_one(o));
    Fpp y = rng.field<ModPP>(true), yi, o2; inv(yi, y); mul(o2, y, yi); CHECK(is_one(o2));
  }
  { uint8_t big[32]; limbs_to_be32(big, k::Q); Fq t; CHECK(!from_bytes(t, big)); }
  // theta has order p'
  { Fp th = fe_const<ModP>(k::THETA), r; pow(r, th, k::PP); CHECK(is_one(r)); }
  // curve
  Aff G = g_aff(), Hh = h_aff();
  CHECK(on_curve(G) && on_curve(Hh));
  {
    Sc pm1; memcpy(pm1.l, k::P, 32); pm1.l[0] -= 1;  // p - 1
    Jac r; mul(r, G, pm1); Aff ra = to_aff(r); CHECK(aff_eq(ra, neg(G)));
    mul_naive(r, G, pm1); ra = to_aff(r); CHECK(aff_eq(ra, neg(G)));
    Sc lam; memcpy(lam.l, k::LAMBDA, 32); mul(r, G, lam); CHECK(aff_eq(to_aff(r), endo(G)));
  }
  for (int i = 0; i < 100; i++) {
    Sc k1 = sc_of(rng.field<ModP>()), k2 = sc_of(rng.field<ModP>());
    Aff P = fb_g().mul_aff(k1);
    Jac a, b; mul(a, P, k2); mul_naive(b, P, k2); CHECK(jac_eq(a, b));
    Fp f1, f2, f3; from_canon(f1, k1.l); from_canon(f2, k2.l); mul(f3, f1, f2);
    Aff c = fb_g().mul_aff(sc_of(f3)); CHECK(aff_eq(to_aff(a), c));
    uint8_t e[33]; encode(e, c); Aff d; CHECK(decode(d, e)); CHECK(aff_eq(c, d));
    e[0] ^= 1; CHECK(decode(d, e) && aff_eq(d, neg(c)));
    Jac s1, s2, s3; from_aff(s1, P); from_aff(s2, c); add(s3, s1, s2); Jac s4 = s1; madd(s4, s4, c); CHECK(jac_eq(s3, s4));
    dbl(s3, s1); add(s4, s1, s1); CHECK(jac_eq(s3, s4));
  }
  // small scalars, edge cases
  { Jac r; mul(r, G, sc_u64(1)); CHECK(aff_eq(to_aff(r), G)); mul(r, G, sc_u64(0)); CHECK(is_inf(r)); Jac t; from_aff(t, G); Jac u; neg(u, t); add(t, t, u); CHECK(is_inf(t)); }
  // decoding rejects twist points and bad prefixes
  {
    int rejected = 0;
    for (int i = 0; i < 64; i++) {
      uint8_t e[33]; e[0] = 2; rng.bytes(e + 1, 32); e[1] &= 0x3f;
      Aff d; if (!decode(d, e)) rejected++; else CHECK(on_curve(d));
    }
    CHECK(rejected > 10 && rejected < 54);
    uint8_t e[33]; encode(e, G); e[0] = 4; Aff d; CHECK(!decode(d, e));
  }
  // multi-exponentiation
  for (size_t n : {0, 1, 2, 5, 40, 49, 200, 700}) {
    std::vector<Aff> P(n); std::vector<Sc> k(n);
    Jac ref; set_inf(ref);
    for (size_t i = 0; i < n; i++) {
      P[i] = fb_g().mul_aff(sc_of(rng.field<ModP>()));
      Fp f = rng.field<ModP>(); if (i % 3 == 0) { uint64_t v[4] = {rng.u64(), rng.u64(), 0, 0}; from_canon(f, v); }
      k[i] = sc_of(f);
      Jac t; mul(t, P[i], k[i]); add(ref, ref, t);
    }
    if (n > 3) P[2] = aff_inf();
    if (n > 3) { set_inf(ref); for (size_t i = 0; i < n; i++) { Jac t; mul(t, P[i], k[i]); add(ref, ref, t); } }
    Jac a, b; msm_straus(a, P.data(), k.data(), n, 255); msm_pippenger(b, P.data(), k.data(), n, 255);
    CHECK(jac_eq(a, ref)); CHECK(jac_eq(b, ref));
  }
  // hashing to the group
  { uint8_t d[3] = {1, 2, 3}; Aff a = hash_to_group("ot-h2g", d, 3), b = hash_to_group("ot-h2g", d, 3); CHECK(on_curve(a) && aff_eq(a, b)); }
  printf("%s (%d failures)\n", fails ? "FAILED" : "all core tests passed", fails);
  return fails != 0;
}
