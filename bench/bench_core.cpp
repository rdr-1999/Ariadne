// Unit costs of the scalar arithmetic, in microseconds per call (best of 5 passes, one core).
#include <cstdio>
#include "../src/util.h"
using namespace ari;
template <class F> static double best_us(int reps, F f) {
  double b = 1e30;
  for (int pass = 0; pass < 5; pass++) { Timer t; f(); b = std::min(b, t.sec() * 1e6 / reps); }
  return b;
}
int main() {
  Prg rng(3);
  const int n = 4096;
  std::vector<Fq> a(n), b(n); for (int i = 0; i < n; i++) { a[i] = rng.field<ModQ>(); b[i] = rng.field<ModQ>(); }
  volatile uint64_t sink = 0;
  printf("Fq multiplication           %8.4f us\n", best_us(n * 100, [&] { Fq x = a[0]; for (int r = 0; r < 100; r++) for (int i = 0; i < n; i++) mul(x, x, b[i]); sink += x.l[0]; }));
  printf("Fq inversion                %8.3f us\n", best_us(200, [&] { Fq x = a[1]; for (int r = 0; r < 200; r++) inv(x, x); sink += x.l[0]; }));
  printf("Fq square root              %8.3f us\n", best_us(200, [&] { Fq x = a[2], y; for (int r = 0; r < 200; r++) { sqrt(y, x); add(x, x, b[r]); } sink += x.l[0]; }));
  std::vector<Fpp> e(n); for (auto& x : e) x = rng.field<ModPP>();
  printf("theta-map (fixed base Z_p)  %8.3f us\n", best_us(n, [&] { Fp acc; set_one(acc); for (int i = 0; i < n; i++) { Fp t = theta()(e[i]); mul(acc, acc, t); } sink += acc.l[0]; }));
  std::vector<Sc> k(256); for (auto& s : k) s = sc_of(rng.field<ModP>());
  std::vector<Aff> P(256); for (int i = 0; i < 256; i++) P[i] = fb_g().mul_aff(k[(i + 7) % 256]);
  printf("G variable-base (GLV)       %8.2f us\n", best_us(256, [&] { for (int i = 0; i < 256; i++) { Jac r; mul(r, P[i], k[i]); sink += r.x.l[0]; } }));
  printf("G fixed-base (comb)         %8.2f us\n", best_us(256, [&] { for (int i = 0; i < 256; i++) { Jac r; fb_g().mul(r, k[i]); sink += r.x.l[0]; } }));
  std::vector<uint8_t> enc(256 * PT); for (int i = 0; i < 256; i++) encode(&enc[i * PT], P[i]);
  printf("G decode (with sqrt)        %8.2f us\n", best_us(256, [&] { for (int i = 0; i < 256; i++) { Aff x; decode(x, &enc[i * PT]); sink += x.x.l[0]; } }));
  printf("G encode (affine input)     %8.2f us\n", best_us(256, [&] { uint8_t o[PT]; for (int i = 0; i < 256; i++) { encode(o, P[i]); sink += o[3]; } }));
  for (int m : {16, 64, 256}) {
    std::vector<Sc> k128(m); for (auto& s : k128) { s.l[0] = rng.u64(); s.l[1] = rng.u64(); s.l[2] = s.l[3] = 0; }
    printf("MSM, %3d terms of 128 bits  %8.2f us per term\n", m, best_us(m, [&] { Jac r; msm(r, P.data(), k128.data(), m, 128); sink += r.x.l[0]; }));
  }
  { Shake256 s; uint8_t buf[100] = {0}, out[24];
    printf("SHAKE256, 100 B in, 24 out  %8.3f us\n", best_us(10000, [&] { for (int i = 0; i < 10000; i++) { Hasher h("tab"); h.put(buf, 89); h.get(out, 24); buf[0] = out[0]; } })); }
  printf("(sink %llu)\n", (unsigned long long)(sink & 1));
}
