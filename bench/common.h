// Helpers shared by bench_protocol and bench_net: set sizes, the exact answer, clustered inputs.
#pragma once
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include "../src/session.h"

namespace ari {
inline long parse_count(const char* s) {
  std::string t(s);
  if (t.size() > 2 && t[0] == '2' && t[1] == '^') return 1L << atoi(t.c_str() + 2);
  return atol(s);
}
// the exact output in O(N + M) time: hash the sender's points into cells of side delta + 1 (every
// radius is at most delta); a sender point matches within its own radius, and is output with it
inline std::set<std::pair<long, Pt>> exact(const Params& prm, const std::vector<Pt>& W, const std::vector<Pt>& Q) {
  struct H { size_t operator()(const Pt& p) const { size_t h = 0; for (auto x : p) h = h * 0x9e3779b97f4a7c15ULL + x; return h; } };
  std::unordered_map<Pt, std::vector<size_t>, H> grid;
  const uint64_t s = prm.delta + 1;
  for (size_t i = 0; i < Q.size(); i++) { Pt c(prm.d); for (int j = 0; j < prm.d; j++) c[j] = Q[i][j] / s; grid[c].push_back(i); }
  std::set<std::pair<long, Pt>> out;
  for (size_t i = 0; i < W.size(); i++) {
    Pt c(prm.d); for (int j = 0; j < prm.d; j++) c[j] = W[i][j] / s;
    long n3 = 1; for (int j = 0; j < prm.d; j++) n3 *= 3;
    for (long code = 0; code < n3; code++) {
      Pt nb(prm.d); long v = code; bool ok = true;
      for (int j = 0; j < prm.d; j++) { int off = (int)(v % 3) - 1; v /= 3; if ((off < 0 && c[j] == 0)) ok = false; nb[j] = c[j] + off; }
      if (!ok) continue;
      auto it = grid.find(nb); if (it == grid.end()) continue;
      for (size_t qi : it->second) if (linf(W[i].data(), Q[qi].data(), prm.d) <= prm.radius_of(Q[qi])) out.insert({(long)i, Q[qi]});
    }
  }
  return out;
}
inline void clustered_sets(const Params& prm, uint64_t seed, std::vector<Pt>& W, std::vector<Pt>& Q) {
  // 16 clusters; every point within delta of its cluster centre, so cells, balls and matches pile up
  Prg rng(seed);
  const uint64_t U = prm.umax();
  std::vector<Pt> ctr(16, Pt(prm.d));
  for (auto& c : ctr) for (auto& x : c) x = prm.delta + rng.u64() % (U - 2 * prm.delta);
  auto gen = [&](long n, std::vector<Pt>& S) {
    std::set<Pt> st;
    while ((long)st.size() < n) {
      const Pt& c = ctr[rng.u64() % ctr.size()]; Pt p(prm.d);
      for (int j = 0; j < prm.d; j++) p[j] = c[j] - prm.delta + rng.u64() % (2 * prm.delta + 1);
      st.insert(p);
    }
    S.assign(st.begin(), st.end());
  };
  gen(prm.M, Q); gen(prm.N, W);
}
// the residue mod 2^(max level) at which one coordinate's cover has the fewest (most = false) or
// the most (most = true) cells; covers repeat with this period, since every cell of a level in Lam
// is aligned to a multiple of its size
inline uint64_t cover_residue(const Params& prm, bool most) {
  const uint64_t P = 1ULL << prm.Lam.back(), base = (prm.umax() >> 1) & ~(P - 1);
  uint64_t best = 0; size_t bs = most ? 0 : SIZE_MAX;
  for (uint64_t r = 0; r < P; r++) {
    size_t s = min_cover(base + r - prm.delta, base + r + prm.delta, prm.Lam).size();
    if (most ? s > bs : s < bs) { bs = s; best = r; }
  }
  return best;
}
// every sender coordinate at that residue (dist=aligned: fewest cells per point; dist=misaligned:
// most), away from the domain's edges; the receiver's points as in gen_sets, half of them planted
// within delta of a sender point
inline void grid_sets(const Params& prm, uint64_t seed, bool most, std::vector<Pt>& W, std::vector<Pt>& Q) {
  Prg rng(seed);
  const uint64_t U = prm.umax(), P = 1ULL << prm.Lam.back(), r = cover_residue(prm, most);
  auto rnd = [&]() { return prm.u == 64 ? rng.u64() : rng.u64() & U; };
  auto snap = [&](uint64_t x) {
    x = (x & ~(P - 1)) | r;
    if (x < prm.delta + P) x += 2 * P;  // keep the ball inside the domain, so no cover is clipped
    if (x > U - prm.delta - P) x -= 2 * P;
    return x;
  };
  std::set<Pt> Qs;
  while ((long)Qs.size() < prm.M) { Pt q(prm.d); for (auto& x : q) x = snap(rnd()); Qs.insert(q); }
  Q.assign(Qs.begin(), Qs.end());
  std::set<Pt> Ws;
  for (long k = 0; k < std::max<long>(1, prm.N / 2); k++) {
    const Pt& q = Q[rng.u64() % Q.size()]; Pt w(prm.d);
    for (int j = 0; j < prm.d; j++) w[j] = q[j] - prm.delta + rng.u64() % (2 * prm.delta + 1);
    Ws.insert(w);
  }
  while ((long)Ws.size() < prm.N) { Pt w(prm.d); for (auto& x : w) x = rnd(); Ws.insert(w); }
  W.assign(Ws.begin(), Ws.end()); W.resize(prm.N);
}

}  // namespace ari
