// One session of Ariadne between the two parties in this process (tests and benchmarks), with the
// ideal F_bVOLE of the paper's proofs (vole_dealer) unless VOLE values are supplied.
#pragma once
#include "protocol.h"

namespace ari {
struct SessionResult {
  bool aborted = false; std::string abort_msg;
  std::set<std::pair<long, Pt>> out;
  size_t size[6] = {0, 0, 0, 0, 0, 0};  // M1..M5 in bytes (index 1..5)
  double wall[6] = {0, 0, 0, 0, 0, 0}, cpu[6] = {0, 0, 0, 0, 0, 0};  // per step: 0 keygen, 1 M1 (S), 2 M2 (R), 3 M3 (S), 4 M4 (R), 5 M5 (S); finish in wall[0] of R
  double fin_wall = 0, fin_cpu = 0;
  double r_proofs = 0, r_Y = 0, r_edge = 0;  // wall-clock phases of M4: proof checks, Y values, edge check
};
inline SessionResult run_session(const Params& prm, const std::vector<Pt>& W, const std::vector<Pt>& Q, uint64_t seed, int threads = 1,
                                 SenderTamper st = SenderTamper(), ReceiverTamper rt = ReceiverTamper(), const VoleS* given_s = nullptr, const VoleR* given_r = nullptr) {
  SessionResult res;
  Prg rngD(seed), rngS(seed * 7 + 1), rngR(seed * 7 + 2);
  Sender S(prm, Q, rngS, threads, st);
  Receiver R(prm, W, rngR, threads, rt);
  uint8_t nR[16], nS[16]; rngD.bytes(nR, 16); rngD.bytes(nS, 16);
  Bytes sid = sid_of(prm, nR, nS);
  VoleS own_s; VoleR own_r;  // the dealer's values, unless the caller supplies VOLE values (not copied)
  if (given_s) R.X = given_r->X; else vole_dealer(prm, R.vole_inputs(), rngD, own_s, own_r);
  const VoleS& vs = given_s ? *given_s : own_s;
  const VoleR& vr = given_s ? *given_r : own_r;
  auto step = [&](int i, const std::function<void()>& f) { Timer t; double c = cpu_seconds(); f(); res.wall[i] += t.sec(); res.cpu[i] += cpu_seconds() - c; };
  try {
    step(0, [&] { S.keygen(vs); });
    Bytes m1, m2, m3, m4, m5;
    step(1, [&] { m1 = S.msg1(sid); }); res.size[1] = m1.size();
    step(2, [&] { m2 = R.msg2(sid, m1, vr.M); }); res.size[2] = m2.size();
    step(3, [&] { m3 = S.msg3(m2); }); res.size[3] = m3.size();
    if (prm.full) {
      step(4, [&] { m4 = R.msg4(m3); }); res.size[4] = m4.size();
      res.r_proofs = R.t_proofs; res.r_Y = R.t_Y; res.r_edge = R.t_edge;
      step(5, [&] { m5 = S.msg5(m4); }); res.size[5] = m5.size();
      Timer t; double c = cpu_seconds(); res.out = R.finish(m5); res.fin_wall = t.sec(); res.fin_cpu = cpu_seconds() - c;
    } else {
      step(4, [&] { R.msg4(m3); });
      Timer t; double c = cpu_seconds(); res.out = R.finish(Bytes()); res.fin_wall = t.sec(); res.fin_cpu = cpu_seconds() - c;
    }
  } catch (Abort& e) { res.aborted = true; res.abort_msg = e.what(); }
  return res;
}

// random sets with planted near matches, a near miss at distance delta+1, and the corners
inline void gen_sets(const Params& prm, uint64_t seed, std::vector<Pt>& W, std::vector<Pt>& Q) {
  Prg rng(seed);
  const uint64_t U = prm.umax();
  auto rnd = [&]() { return prm.u == 64 ? rng.u64() : rng.u64() & U; };
  std::set<Pt> Qs; Qs.insert(Pt(prm.d, 0)); Qs.insert(Pt(prm.d, U));
  while ((long)Qs.size() < prm.M) { Pt q(prm.d); for (auto& x : q) x = rnd(); Qs.insert(q); }
  Q.assign(Qs.begin(), Qs.end());
  std::set<Pt> Ws;
  long planted = std::max<long>(1, prm.N / 2);
  for (long k = 0; k < planted && k < (long)Q.size(); k++) {
    const Pt& q = Q[rng.u64() % Q.size()];
    Pt w(prm.d);
    for (int j = 0; j < prm.d; j++) {
      int64_t off = (int64_t)(rng.u64() % (2 * prm.delta + 1)) - (int64_t)prm.delta;
      int64_t v = (int64_t)q[j] + off; if (v < 0) v = 0; if ((uint64_t)v > U) v = (int64_t)U;
      w[j] = (uint64_t)v;
    }
    Ws.insert(w);
  }
  { const Pt& q = Q[rng.u64() % Q.size()]; Pt w(prm.d); for (int j = 0; j < prm.d; j++) w[j] = std::min(U, q[j] + prm.delta + 1); Ws.insert(w); }
  while ((long)Ws.size() < prm.N) { Pt w(prm.d); for (auto& x : w) x = rnd(); Ws.insert(w); }
  W.assign(Ws.begin(), Ws.end()); W.resize(prm.N);
}

// the allowed radius whose worst-case cover is the largest (the largest such radius on ties)
inline uint64_t worst_radius(const Params& prm) {
  uint64_t best = prm.radii.back(); int bf = -1;
  for (uint64_t r : prm.radii) { int f = f_max_of(r, prm.Lam, prm.L_top); if (f >= bf) { bf = f; best = r; } }
  return best;
}
// With several allowed radii (Params::var), append a radius to every sender point: drawn uniformly
// from R (choice "uniform"), or the same for every point: the smallest ("min"), the largest ("max")
// or the one with the largest worst-case cover ("worst"). Without, the points stay as they are.
inline void add_radii(const Params& prm, uint64_t seed, std::vector<Pt>& Q, const std::string& choice = "uniform") {
  if (!prm.var) return;
  Prg rng(seed ^ 0x5241444949ULL);
  uint64_t fixed = choice == "min" ? prm.radii.front() : choice == "max" ? prm.radii.back() : choice == "worst" ? worst_radius(prm) : 0;
  if (choice != "uniform" && choice != "min" && choice != "max" && choice != "worst") throw std::invalid_argument("rchoice must be uniform, min, max or worst");
  for (auto& q : Q) q.push_back(choice == "uniform" ? prm.radii[rng.u64() % prm.radii.size()] : fixed);
}
}  // namespace ari
