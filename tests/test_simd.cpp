// The 8-lane IFMA paths must agree exactly with the scalar code.
#include <cstdio>
#include "../src/batch.h"
using namespace ari;
static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)
int main() {
#ifndef ARI_SIMD
  printf("no AVX-512 IFMA: nothing to test\n"); return 0;
#else
  Prg rng(9);
  // field ops
  for (int it = 0; it < 200; it++) {
    Fq a[8], b[8], r[8]; const Fq* pa[8]; const Fq* pb[8]; Fq* pr[8];
    for (int l = 0; l < 8; l++) { a[l] = rng.field<ModQ>(); b[l] = rng.field<ModQ>(); pa[l] = &a[l]; pb[l] = &b[l]; pr[l] = &r[l]; }
    F8 A, B, C; load_fq(A, pa); load_fq(B, pb);
    mul(C, A, B); store_fq(pr, C); for (int l = 0; l < 8; l++) { Fq e; mul(e, a[l], b[l]); CHECK(eq(e, r[l])); }
    sqr(C, A); store_fq(pr, C); for (int l = 0; l < 8; l++) { Fq e; sqr(e, a[l]); CHECK(eq(e, r[l])); }
    add(C, A, B); store_fq(pr, C); for (int l = 0; l < 8; l++) { Fq e; add(e, a[l], b[l]); CHECK(eq(e, r[l])); }
    sub(C, A, B); store_fq(pr, C); for (int l = 0; l < 8; l++) { Fq e; sub(e, a[l], b[l]); CHECK(eq(e, r[l])); }
    addl(C, A, B); addl(C, C, A); mul(C, C, B); store_fq(pr, C);
    for (int l = 0; l < 8; l++) { Fq e, f; add(e, a[l], b[l]); add(e, e, a[l]); mul(f, e, b[l]); CHECK(eq(f, r[l])); }
    if (it < 20) { inv(C, A); mul(C, C, A); store_fq(pr, C); for (int l = 0; l < 8; l++) CHECK(is_one(r[l])); }
  }
  // the exceptional cases of the 8-lane formulas leave Z = 0, and every later step keeps it there:
  // the fallback of batch_mul_var and batch_fixed relies on this
  {
    Aff a[8], c[8]; const Aff* pa[8]; const Aff* pc[8];
    for (int l = 0; l < 8; l++) { a[l] = fb_g().mul_aff(sc_of(rng.field<ModP>())); c[l] = fb_g().mul_aff(sc_of(rng.field<ModP>())); pa[l] = &a[l]; pc[l] = &c[l]; }
    A8 A, C; load_aff(A, pa); load_aff(C, pc);
    A8 nA = A; neg(nA.y, A.y);
    J8 JA; from_aff(JA, A); J8 JC; from_aff(JC, C);
    J8 R2; dbl(R2, JA); J8 JB; madd(JB, R2, C);  // a point with Z != 1
    auto z_zero = [&](const J8& X) { Jac o[8]; Jac* po[8]; for (int l = 0; l < 8; l++) po[l] = &o[l]; store_jac(po, X); bool all = true; for (int l = 0; l < 8; l++) all &= is_inf(o[l]); return all; };
    J8 S; madd(S, JA, A); CHECK(z_zero(S));     // P + P through the addition formula
    J8 S1; madd(S1, JA, nA); CHECK(z_zero(S1)); // P - P
    J8 S2; add(S2, JA, JA); CHECK(z_zero(S2));
    J8 T; dbl(T, S); CHECK(z_zero(T));
    madd(T, S, C); CHECK(z_zero(T));
    add(T, S, JB); CHECK(z_zero(T));
    CHECK(!z_zero(JB));
  }
  // group operations, including n not a multiple of 8 and k = 0
  for (size_t n : {1, 7, 8, 9, 23, 64}) {
    std::vector<Sc> k(n); std::vector<Aff> P(n);
    for (size_t i = 0; i < n; i++) { k[i] = sc_of(rng.field<ModP>()); P[i] = fb_g().mul_aff(sc_of(rng.field<ModP>())); }
    if (n > 3) { k[2] = sc_u64(0); k[3] = sc_u64(1); }
    if (n > 5) { memcpy(k[4].l, k::P, 32); k[4].l[0] -= 1; uint64_t sm[4] = {5, 0, 0, 0}; memcpy(k[5].l, sm, 32); }
    std::vector<Jac> a(n), b(n);
    batch_mul_var(a.data(), P.data(), k.data(), n); batch_mul_var_scalar(b.data(), P.data(), k.data(), n);
    for (size_t i = 0; i < n; i++) CHECK(jac_eq(a[i], b[i]));
    batch_fixed_g(a.data(), k.data(), n); batch_fixed_g_scalar(b.data(), k.data(), n);
    for (size_t i = 0; i < n; i++) CHECK(jac_eq(a[i], b[i]));
    batch_fixed_h(a.data(), k.data(), n);
    for (size_t i = 0; i < n; i++) { fb_h().mul(b[i], k[i]); CHECK(jac_eq(a[i], b[i])); }
    std::vector<uint8_t> enc(n * PT); for (size_t i = 0; i < n; i++) encode(&enc[i * PT], P[i]);
    std::vector<Aff> d(n); CHECK(batch_decode(d.data(), enc.data(), n));
    for (size_t i = 0; i < n; i++) CHECK(aff_eq(d[i], P[i]));
    // an invalid encoding anywhere is rejected
    for (int bad = 0; bad < 3; bad++) {
      std::vector<uint8_t> e2 = enc; size_t at = rng.u64() % n;
      for (;;) { uint8_t t[33]; t[0] = 2; rng.bytes(t + 1, 32); t[1] &= 0x3f; Aff z; if (!decode(z, t)) { memcpy(&e2[at * PT], t, 33); break; } }
      CHECK(!batch_decode(d.data(), e2.data(), n));
    }
  }
  // the edge check's sums, including the cases a cheating sender can force: repeated points,
  // P and -P in one list, sums that cancel to the identity, the identity itself, padding lanes
  for (int it = 0; it < 6; it++) {
    size_t S = 1 + rng.u64() % 12;
    std::vector<Aff> P(S * 8), Pc(S * 8); std::vector<Sc> xi(S * 8); std::vector<uint8_t> valid(S * 8);
    for (size_t i = 0; i < S * 8; i++) {
      P[i] = fb_g().mul_aff(sc_of(rng.field<ModP>())); Pc[i] = fb_g().mul_aff(sc_of(rng.field<ModP>()));
      xi[i] = {{rng.u64(), rng.u64(), 0, 0}}; valid[i] = (rng.u64() % 5) != 0;
    }
    if (S >= 3) {
      P[8] = P[0]; xi[8] = xi[0]; valid[0] = valid[8] = 1;            // equal points, equal coefficients (lane 0)
      P[17] = neg(P[1]); xi[17] = xi[1]; valid[1] = valid[17] = 1;     // P and -P with equal coefficients (lane 1)
      Pc[18] = Pc[2]; valid[2] = valid[18] = 1;                         // repeated point, other coefficient (lane 2)
      P[3] = aff_inf(); valid[3] = 1;                                   // the identity
      xi[4].l[0] &= ~1ULL; xi[5].l[0] |= 1;                             // even and odd coefficients
      if (S == 3) { P[16 + 6] = neg(P[6]); P[8 + 6] = aff_inf(); xi[22] = xi[6]; valid[6] = valid[22] = 1; valid[14] = 0; }
    }
    std::vector<Proj> oP(8), oC(8);
    msm8_pair(oP.data(), oC.data(), P.data(), Pc.data(), xi.data(), valid.data(), S);
    for (int l = 0; l < 8; l++) {
      Jac rp, rc; set_inf(rp); set_inf(rc);
      for (size_t s = 0; s < S; s++) {
        size_t i = s * 8 + l; if (!valid[i] || P[i].inf || Pc[i].inf) continue;
        Jac t; mul(t, P[i], xi[i]); add(rp, rp, t); mul(t, Pc[i], xi[i]); add(rc, rc, t);
      }
      CHECK(aff_eq(proj_to_aff(oP[l]), to_aff(rp))); CHECK(aff_eq(proj_to_aff(oC[l]), to_aff(rc)));
    }
  }
  printf("%s (%d failures)\n", fails ? "FAILED" : "all SIMD tests passed", fails);
  return fails != 0;
#endif
}
