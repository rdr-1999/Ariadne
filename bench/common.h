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
// the exact output in O(N + M) time: hash the sender's points into cells of side delta + 1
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
      for (size_t qi : it->second) if (linf(W[i].data(), Q[qi].data(), prm.d) <= prm.delta) out.insert({(long)i, Q[qi]});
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

}  // namespace ari
