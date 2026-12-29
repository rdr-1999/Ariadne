// Threads, timing, byte readers/writers and the theta-map.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <functional>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include "curve.h"

namespace ari {
typedef std::vector<uint8_t> Bytes;
struct Abort : std::runtime_error { explicit Abort(const std::string& s) : std::runtime_error(s) {} };

// parallel_for(n, threads, f): f(begin, end) on contiguous chunks; threads <= 1 runs inline
inline void parallel_for(size_t n, int threads, const std::function<void(size_t, size_t)>& f, size_t grain = 1) {
  if (n == 0) return;
  if (threads <= 1 || n <= grain) { f(0, n); return; }
  size_t chunks = std::min<size_t>((size_t)threads * 8, (n + grain - 1) / grain);
  size_t step = (n + chunks - 1) / chunks;
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++)
    pool.emplace_back([&] {
      for (;;) {
        size_t c = next.fetch_add(1);
        size_t b = c * step;
        if (b >= n) return;
        f(b, std::min(n, b + step));
      }
    });
  for (auto& th : pool) th.join();
}

// parallel sort: chunks sorted concurrently, then merged pairwise
template <class T, class Cmp> inline void parallel_sort(std::vector<T>& v, Cmp cmp, int threads) {
  const size_t n = v.size();
  if (threads <= 1 || n < 4096) { std::sort(v.begin(), v.end(), cmp); return; }
  size_t parts = 1; while (parts < (size_t)threads * 2) parts *= 2;
  std::vector<size_t> b(parts + 1);
  for (size_t i = 0; i <= parts; i++) b[i] = n * i / parts;
  parallel_for(parts, threads, [&](size_t lo, size_t hi) { for (size_t i = lo; i < hi; i++) std::sort(v.begin() + b[i], v.begin() + b[i + 1], cmp); });
  std::vector<T> tmp(n);
  for (size_t w = 1; w < parts; w *= 2) {
    size_t pairs = parts / (2 * w);
    parallel_for(pairs, threads, [&](size_t lo, size_t hi) {
      for (size_t p = lo; p < hi; p++) {
        size_t a = b[2 * w * p], m = b[2 * w * p + w], e = b[2 * w * p + 2 * w];
        std::merge(v.begin() + a, v.begin() + m, v.begin() + m, v.begin() + e, tmp.begin() + a, cmp);
      }
    });
    v.swap(tmp);
  }
}

struct Timer {
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  double sec() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }
};
inline double cpu_seconds() {  // CPU time of the whole process (all threads)
  timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts); return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

// ---------------------------------------------------------------- byte I/O in the spec's formats
struct Writer {
  Bytes b;
  void put(const void* p, size_t n) { const uint8_t* q = (const uint8_t*)p; b.insert(b.end(), q, q + n); }
  void put_u8(uint8_t v) { b.push_back(v); }
  void put_be(uint64_t v, int n) { for (int i = n - 1; i >= 0; i--) b.push_back((uint8_t)(v >> (8 * i))); }
  void point(const Aff& a) { size_t o = b.size(); b.resize(o + PT); encode(&b[o], a); }
  template <class Mod> void field(const Fe<Mod>& a) { size_t o = b.size(); b.resize(o + 32); to_bytes(&b[o], a); }
  void scalar(const Sc& s) { size_t o = b.size(); b.resize(o + 32); limbs_to_be32(&b[o], s.l); }
};
struct Reader {
  const uint8_t* p; size_t n, o = 0;
  Reader(const uint8_t* p_, size_t n_) : p(p_), n(n_) {}
  explicit Reader(const Bytes& v) : p(v.data()), n(v.size()) {}
  const uint8_t* take(size_t k) { if (o + k > n) throw Abort("short message"); const uint8_t* r = p + o; o += k; return r; }
  uint64_t be(int k) { const uint8_t* q = take((size_t)k); uint64_t v = 0; for (int i = 0; i < k; i++) v = (v << 8) | q[i]; return v; }
  Aff point() { Aff a; if (!decode(a, take(PT))) throw Abort("bad point encoding"); return a; }
  Sc scalar() { Sc s; be32_to_limbs(s.l, take(32)); if (!canon_valid<ModP>(s.l)) throw Abort("non-canonical scalar"); return s; }
  Fpp fpp() { Fpp v; if (!from_bytes(v, take(32))) throw Abort("non-canonical F_p' element"); return v; }
  void done() const { if (o != n) throw Abort("trailing bytes"); }
};

// ---------------------------------------------------------------- the theta-map F_p' -> <theta> in Z_p^*
// theta^e with a fixed-base table of 32 windows of 8 bits (31 multiplications at most)
struct ThetaMap {
  std::vector<Fp> T;  // T[i*256 + j] = theta^(j 256^i)
  ThetaMap() : T(32 * 256) {
    Fp base = fe_const<ModP>(k::THETA);
    for (int i = 0; i < 32; i++) {
      set_one(T[(size_t)i * 256]);
      for (int j = 1; j < 256; j++) mul(T[(size_t)i * 256 + j], T[(size_t)i * 256 + j - 1], base);
      mul(base, T[(size_t)i * 256 + 255], base);  // theta^(256^(i+1))
    }
  }
  // e given in canonical form (< p')
  void pow_canon(Fp& r, const uint64_t* e) const {
    bool started = false;
    for (int i = 0; i < 32; i++) {
      unsigned byte = (unsigned)((e[i >> 3] >> (8 * (i & 7))) & 0xff);
      if (!byte) continue;
      if (!started) { r = T[(size_t)i * 256 + byte]; started = true; } else mul(r, r, T[(size_t)i * 256 + byte]);
    }
    if (!started) set_one(r);
  }
  Fp operator()(const Fpp& e) const { uint64_t c[4]; to_canon(c, e); Fp r; pow_canon(r, c); return r; }
  Fp inv_of(const Fpp& e) const { Fpp m; neg(m, e); return (*this)(m); }  // theta^(-e)
};
inline const ThetaMap& theta() { static ThetaMap t; return t; }
}  // namespace ari
