// Unit costs of the 8-lane AVX-512 IFMA paths, in microseconds per element (best of 5, one core).
#include <cstdio>
#include "../src/batch.h"
#include "../src/util.h"
using namespace ari;
template <class F> static double best_us(int reps, F f) {
  double b = 1e30;
  for (int pass = 0; pass < 5; pass++) { Timer t; f(); b = std::min(b, t.sec() * 1e6 / reps); }
  return b;
}
int main() {
#ifndef ARI_SIMD
  printf("no AVX-512 IFMA on this machine\n"); return 0;
#else
  Prg rng(4);
  volatile uint64_t sink = 0;
  { Fq a[8]; const Fq* pa[8]; for (int l = 0; l < 8; l++) { a[l] = rng.field<ModQ>(); pa[l] = &a[l]; }
    F8 A, B; load_fq(A, pa); B = A;
    printf("F8 multiplication, per element      %8.4f us\n", best_us(8 * 100000, [&] { for (int i = 0; i < 100000; i++) mul(A, A, B); sink += _mm512_reduce_add_epi64(A.v[0]); }));
    printf("F8 squaring, per element            %8.4f us\n", best_us(8 * 100000, [&] { for (int i = 0; i < 100000; i++) sqr(A, A); sink += _mm512_reduce_add_epi64(A.v[0]); })); }
  const int n = 1024;
  std::vector<Sc> k(n); std::vector<Aff> P(n); std::vector<Jac> out(n);
  for (int i = 0; i < n; i++) { k[i] = sc_of(rng.field<ModP>()); P[i] = fb_g().mul_aff(sc_of(rng.field<ModP>())); }
  printf("variable-base (GLV), per element    %8.2f us   (scalar %.2f)\n", best_us(n, [&] { batch_mul_var(out.data(), P.data(), k.data(), n); sink += out[0].x.l[0]; }),
         best_us(n / 8, [&] { batch_mul_var_scalar(out.data(), P.data(), k.data(), n / 8); sink += out[0].x.l[0]; }));
  printf("fixed-base g, per element           %8.2f us   (scalar %.2f)\n", best_us(n, [&] { batch_fixed_g(out.data(), k.data(), n); sink += out[0].x.l[0]; }),
         best_us(n / 8, [&] { batch_fixed_g_scalar(out.data(), k.data(), n / 8); sink += out[0].x.l[0]; }));
  std::vector<uint8_t> enc(n * PT); for (int i = 0; i < n; i++) encode(&enc[i * PT], P[i]);
  std::vector<Aff> d(n);
  printf("decode with validation, per element %8.2f us   (scalar %.2f)\n", best_us(n, [&] { batch_decode(d.data(), enc.data(), n); sink += d[0].x.l[0]; }),
         best_us(n / 8, [&] { batch_decode_scalar(d.data(), enc.data(), n / 8); sink += d[0].x.l[0]; }));
  { uint8_t buf[8][100], ob[8][24]; uint8_t* po[8]; const uint8_t* pi[8]; size_t li[8];
    for (int l = 0; l < 8; l++) { memset(buf[l], l, 100); po[l] = ob[l]; pi[l] = buf[l]; li[l] = 100; }
    printf("SHAKE256 x8, 100 B in, 24 out, per message %6.3f us\n", best_us(8 * 10000, [&] { for (int i = 0; i < 10000; i++) { shake256_x8(po, 24, pi, li); buf[0][0] = ob[7][0]; } sink += ob[0][0]; })); }
  printf("(sink %llu)\n", (unsigned long long)(sink & 1));
#endif
}
