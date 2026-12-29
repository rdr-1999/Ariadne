// Two simpler designs that the paper compares Ariadne with (Section 10.4), on the RR22 OPRF of
// volePSI (the library behind the code of ZC26):
//   design=expand  sender-side ball expansion: the receiver queries a maliciously secure OPRF on
//                  its N points; the sender sends a table with one entry for every occurrence of a
//                  grid point in one of its balls, M (2 delta + 1)^d entries, indexed by occurrence
//                  as Ariadne's. Malicious security against either party, any inputs.
//   design=covers  a semi-honest protocol with Ariadne's canonical covers: the receiver queries a
//                  semi-honest OPRF on the N m^d cells of its points (distinct cells, padded with
//                  dummies to N m^d); the sender sends a table of M f^d entries.
// usage: bench_baselines design d u delta N M [reps] [lam=0,1,..] [tag=bytes] [dist=uniform|clustered]
// Both parties run in this process on one thread; a buffering socket carries the OPRF's messages,
// which gives the communication and the number of flights. The table is one more flight. Every
// output is checked against the exact answer. Times: "compute" sums both parties; the network model
// adds RTT/2 per flight and bytes/bandwidth (LAN 10 Gbps, 0.02 ms RTT; WAN 400 Mbps, 80 ms RTT).
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include <sys/resource.h>
#include "volePSI/RsOprf.h"
#include "coproto/Socket/BufferingSocket.h"
#include "cryptoTools/Crypto/PRNG.h"
#include "cryptoTools/Crypto/AES.h"
#include "cryptoTools/Crypto/RandomOracle.h"
#include "macoro/sync_wait.h"
#include "macoro/when_all.h"
#include "../../src/params.h"  // min_cover, f_max_of: the canonical covers of Ariadne (Section 5)

using namespace volePSI;
using oc::block;
using Pt = ari::Pt;
typedef std::chrono::steady_clock Clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

static long parse_count(const char* s) {
  std::string t(s);
  if (t.size() > 2 && t[0] == '2' && t[1] == '^') return 1L << atoi(t.c_str() + 2);
  return atol(s);
}
static uint64_t linf(const Pt& a, const Pt& b) {
  uint64_t m = 0;
  for (size_t j = 0; j < a.size(); j++) m = std::max(m, a[j] > b[j] ? a[j] - b[j] : b[j] - a[j]);
  return m;
}
// the sets of bench_protocol's generator: uniform, half of the receiver's points within delta of a
// sender point, one near miss at delta + 1, and the corners; or 16 tight clusters
static void make_sets(int d, int u, uint64_t delta, long N, long M, bool clustered, uint64_t seed, std::vector<Pt>& W, std::vector<Pt>& Q) {
  oc::PRNG rng(block(seed, 0x6261736531ULL));
  const uint64_t U = u == 64 ? ~0ULL : (1ULL << u) - 1;
  auto rnd = [&]() { return rng.get<uint64_t>() & U; };
  std::set<Pt> Qs, Ws;
  if (clustered) {
    std::vector<Pt> ctr(16, Pt(d));
    for (auto& c : ctr) for (auto& x : c) x = delta + rng.get<uint64_t>() % (U - 2 * delta);
    auto gen = [&](long n, std::set<Pt>& S) {
      while ((long)S.size() < n) { const Pt& c = ctr[rng.get<uint64_t>() % 16]; Pt p(d); for (int j = 0; j < d; j++) p[j] = c[j] - delta + rng.get<uint64_t>() % (2 * delta + 1); S.insert(p); }
    };
    gen(M, Qs); gen(N, Ws);
  } else {
    Qs.insert(Pt(d, 0)); Qs.insert(Pt(d, U));
    while ((long)Qs.size() < M) { Pt q(d); for (auto& x : q) x = rnd(); Qs.insert(q); }
    std::vector<Pt> Qv(Qs.begin(), Qs.end());
    for (long k = 0; k < std::max<long>(1, N / 2); k++) {
      const Pt& q = Qv[rng.get<uint64_t>() % Qv.size()]; Pt w(d);
      for (int j = 0; j < d; j++) {
        int64_t v = (int64_t)q[j] + (int64_t)(rng.get<uint64_t>() % (2 * delta + 1)) - (int64_t)delta;
        if (v < 0) v = 0;
        if ((uint64_t)v > U) v = (int64_t)U;
        w[j] = (uint64_t)v;
      }
      Ws.insert(w);
    }
    { const Pt& q = Qv[rng.get<uint64_t>() % Qv.size()]; Pt w(d); for (int j = 0; j < d; j++) w[j] = std::min(U, q[j] + delta + 1); Ws.insert(w); }
    while ((long)Ws.size() < N) { Pt w(d); for (auto& x : w) x = rnd(); Ws.insert(w); }
  }
  Q.assign(Qs.begin(), Qs.end()); Q.resize(M);
  W.assign(Ws.begin(), Ws.end()); W.resize(N);
}
static std::set<std::pair<long, Pt>> exact(uint64_t delta, const std::vector<Pt>& W, const std::vector<Pt>& Q) {
  struct H { size_t operator()(const Pt& p) const { size_t h = 0; for (auto x : p) h = h * 0x9e3779b97f4a7c15ULL + x; return h; } };
  std::unordered_map<Pt, std::vector<size_t>, H> grid;
  const uint64_t s = delta + 1; const int d = (int)W[0].size();
  for (size_t i = 0; i < Q.size(); i++) { Pt c(d); for (int j = 0; j < d; j++) c[j] = Q[i][j] / s; grid[c].push_back(i); }
  std::set<std::pair<long, Pt>> out;
  long n3 = 1; for (int j = 0; j < d; j++) n3 *= 3;
  for (size_t i = 0; i < W.size(); i++) {
    Pt c(d); for (int j = 0; j < d; j++) c[j] = W[i][j] / s;
    for (long code = 0; code < n3; code++) {
      Pt nb(d); long v = code; bool ok = true;
      for (int j = 0; j < d; j++) { int off = (int)(v % 3) - 1; v /= 3; if (off < 0 && c[j] == 0) ok = false; nb[j] = c[j] + off; }
      if (!ok) continue;
      auto it = grid.find(nb); if (it == grid.end()) continue;
      for (size_t qi : it->second) if (linf(W[i], Q[qi]) <= delta) out.insert({(long)i, Q[qi]});
    }
  }
  return out;
}

// keys of the OPRF: a point (expand) or a cell (covers), packed into 128 bits when they fit, else hashed
struct Encoder {
  int d, u; bool pack;
  Encoder(int d_, int u_) : d(d_), u(u_), pack(d_ * (u_ + 7) <= 128) {}
  block cell(const std::vector<int>& lv, const std::vector<uint64_t>& pf) const {  // level 0 everywhere: a point
    if (pack) {
      unsigned __int128 x = 0;
      for (int j = 0; j < d; j++) { x = (x << 7) | (unsigned)lv[j]; x = u == 64 ? x << 63 << 1 : x << u; x |= pf[j]; }
      return block((uint64_t)(x >> 64), (uint64_t)x);
    }
    oc::RandomOracle ro(16);
    for (int j = 0; j < d; j++) { uint8_t l = (uint8_t)lv[j]; ro.Update(l); ro.Update(pf[j]); }
    block b; ro.Final(b); return b;
  }
};

// table entries: tag || (point XOR pad), with tag || pad = H(F(key), occurrence)
struct Table {
  int tag, pay, d, u; size_t EL;
  Table(int tag_, int d_, int u_) : tag(tag_), pay(d_ * ((u_ + 7) / 8)), d(d_), u(u_), EL((size_t)tag_ + d_ * ((u_ + 7) / 8)) {}
  void pad(uint8_t* out, const block& F, uint32_t o) const {  // EL bytes, from the fixed-key AES hash
    std::array<block, 3> in, h;
    for (int k = 0; k < 3; k++) in[k] = F ^ block(((uint64_t)o << 2) | (uint64_t)k, 0x7461626c65ULL);
    oc::mAesFixedKey.hashBlocks<3>(in.data(), h.data());
    memcpy(out, h.data(), EL);
  }
  void enc_point(uint8_t* out, const Pt& q) const { int B = pay / d; for (int j = 0; j < d; j++) for (int b = 0; b < B; b++) out[j * B + b] = (uint8_t)(q[j] >> (8 * b)); }
  Pt dec_point(const uint8_t* in) const { int B = pay / d; Pt q(d, 0); for (int j = 0; j < d; j++) for (int b = 0; b < B; b++) q[j] |= (uint64_t)in[j * B + b] << (8 * b); return q; }
};

// runs the two OPRF parties over buffering sockets: counts bytes, flights and each party's time
struct OprfRun { double t_s = 0, t_r = 0; size_t bytes = 0; int flights = 0; };
static OprfRun run_oprf(RsOprfSender& S, RsOprfReceiver& R, u64 n, std::vector<block>& vals, std::vector<block>& outs, bool mal) {
  OprfRun res;
  S.mMalicious = mal; R.mMalicious = mal;
  coproto::BufferingSocket ss, rs;
  oc::PRNG p0(block(1, 2)), p1(block(3, 4));
  auto t0 = Clock::now();
  auto blk = macoro::make_blocking(macoro::when_all_ready(S.send(n, p0, ss, 1), R.receive(vals, outs, p1, rs, 1)));
  double start = since(t0);  // both parties up to their first wait
  std::array<coproto::BufferingSocket*, 2> s{{&ss, &rs}};
  double t[2] = {0, 0}; int last = -1;
  for (bool progress = true; progress;) {
    progress = false;
    for (int i = 0; i < 2; i++) {
      auto bb = s[i]->getOutbound();
      if (!bb) { s[1 ^ i]->setError(coproto::code::remoteClosed); continue; }
      if (!bb->size()) continue;
      if (last != i) { res.flights++; last = i; }
      res.bytes += bb->size();
      auto tp = Clock::now(); s[1 ^ i]->processInbound(*bb); t[1 ^ i] += since(tp);
      progress = true;
    }
  }
  auto r = blk.get();
  std::get<0>(r).result(); std::get<1>(r).result();
  res.t_s = t[0] + start / 2; res.t_r = t[1] + start / 2;
  return res;
}

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 7) { fprintf(stderr, "usage: bench_baselines expand|covers d u delta N M [reps] [lam=..] [tag=bytes] [dist=uniform|clustered]\n"); return 2; }
  std::string design = argv[1];
  int d = atoi(argv[2]), u = atoi(argv[3]); uint64_t delta = strtoull(argv[4], 0, 10);
  long N = parse_count(argv[5]), M = parse_count(argv[6]);
  int reps = argc > 7 ? atoi(argv[7]) : 1;
  std::vector<int> Lam; int tagb = design == "expand" ? 16 : 10; bool clustered = false;
  for (int i = 8; i < argc; i++) {
    std::string a = argv[i];
    if (a.rfind("lam=", 0) == 0) { size_t p = 4; while (p < a.size()) { size_t q = a.find(',', p); Lam.push_back(atoi(a.substr(p, q - p).c_str())); if (q == std::string::npos) break; p = q + 1; } }
    else if (a.rfind("tag=", 0) == 0) tagb = atoi(a.c_str() + 4);
    else if (a == "dist=clustered") clustered = true;
    else if (a != "dist=uniform") { fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
  }
  if (design != "expand" && design != "covers") { fprintf(stderr, "design: expand or covers\n"); return 2; }
  const int L_top = 63 - __builtin_clzll(2 * delta + 1);
  if (Lam.empty()) { bool keep_top = ((delta + 1) & delta) == 0; for (int l = 0; l <= (keep_top ? L_top : L_top - 1); l++) Lam.push_back(l); }
  std::sort(Lam.begin(), Lam.end());
  const int m = (int)Lam.size();
  const int fmax = design == "covers" ? ari::f_max_of(delta, Lam, L_top) : 0;
  long md = 1, fd = 1, ball = 1; for (int j = 0; j < d; j++) { md *= m; fd *= fmax; ball *= (long)(2 * delta + 1); }
  const uint64_t U = u == 64 ? ~0ULL : (1ULL << u) - 1;
  const long n_query = design == "expand" ? N : N * md;          // OPRF queries
  const long n_table = design == "expand" ? M * ball : M * fd;   // padded table length
  Table tab(tagb, d, u); Encoder enc(d, u);
  std::string lams; for (int l : Lam) lams += (lams.empty() ? "" : ",") + std::to_string(l);
  printf("%s: d=%d u=%d delta=%llu N=%ld M=%ld%s; %ld OPRF queries (%s RR22 OPRF of volePSI), table of %ld entries of %zu bytes (tag %d), one thread, %d rep(s), %s points\n",
         design == "expand" ? "Sender-side ball expansion" : "Semi-honest covers", d, u, (unsigned long long)delta, N, M,
         design == "covers" ? (" Lam={" + lams + "} (m=" + std::to_string(m) + ", f=" + std::to_string(fmax) + ")").c_str() : "",
         n_query, design == "expand" ? "malicious" : "semi-honest", n_table, tab.EL, tagb, reps, clustered ? "clustered" : "uniform");

  std::vector<double> tc, ts, trv; double mb = 0; int flights = 0; bool all_ok = true;
  for (int rep = 0; rep < reps; rep++) {
    std::vector<Pt> W, Q; make_sets(d, u, delta, N, M, clustered, 1000 + rep, W, Q);
    // receiver: its keys
    double t_r = 0, t_s = 0;
    auto tp = Clock::now();
    std::vector<block> rkeys;                 // OPRF inputs, distinct, padded with dummies
    std::vector<std::vector<long>> owner;     // for covers: the receiver points of each distinct cell
    if (design == "expand") {
      rkeys.resize(N);
      std::vector<int> lv0(d, 0);
      for (long i = 0; i < N; i++) rkeys[i] = enc.cell(lv0, W[i]);
    } else {
      std::unordered_map<block, long> idx; idx.reserve((size_t)n_query);
      std::vector<int> lv(d); std::vector<uint64_t> pf(d);
      for (long i = 0; i < N; i++) {
        for (long r = 0; r < md; r++) {
          long v = r;
          for (int j = 0; j < d; j++) { lv[j] = Lam[v % m]; v /= m; pf[j] = W[i][j] >> lv[j]; }
          block k = enc.cell(lv, pf);
          auto it = idx.find(k);
          if (it == idx.end()) { idx.emplace(k, (long)rkeys.size()); rkeys.push_back(k); owner.push_back({i}); }
          else owner[it->second].push_back(i);
        }
      }
      oc::PRNG dum(block(77, rep));
      while ((long)rkeys.size() < n_query) rkeys.push_back(dum.get<block>());  // hide the number of distinct cells
    }
    t_r += since(tp);
    // the OPRF
    RsOprfSender S; RsOprfReceiver R;
    std::vector<block> rout(rkeys.size());
    OprfRun orun = run_oprf(S, R, (u64)rkeys.size(), rkeys, rout, design == "expand");
    t_s += orun.t_s; t_r += orun.t_r;
    // sender: the keys of its table, their occurrence indices, the entries
    tp = Clock::now();
    std::vector<block> skeys; std::vector<uint32_t> sowner;  // key and sender point of every real entry
    skeys.reserve((size_t)n_table); sowner.reserve((size_t)n_table);
    if (design == "expand") {
      std::vector<int> lv0(d, 0); Pt y(d);
      for (long qi = 0; qi < M; qi++) {
        std::vector<uint64_t> lo(d), hi(d);
        for (int j = 0; j < d; j++) { lo[j] = Q[qi][j] >= delta ? Q[qi][j] - delta : 0; hi[j] = U - Q[qi][j] >= delta ? Q[qi][j] + delta : U; }
        y = lo;
        while (true) {  // every grid point of the clipped ball
          skeys.push_back(enc.cell(lv0, y)); sowner.push_back((uint32_t)qi);
          int j = 0;
          while (j < d && y[j] == hi[j]) { y[j] = lo[j]; j++; }
          if (j == d) break;
          y[j]++;
        }
      }
    } else {
      std::vector<std::vector<ari::Cell>> side(d);
      std::vector<int> lv(d); std::vector<uint64_t> pf(d);
      for (long qi = 0; qi < M; qi++) {
        for (int j = 0; j < d; j++) {
          uint64_t a = Q[qi][j] >= delta ? Q[qi][j] - delta : 0, b = U - Q[qi][j] >= delta ? Q[qi][j] + delta : U;
          side[j] = ari::min_cover(a, b, Lam);
        }
        std::vector<size_t> ix(d, 0);
        while (true) {
          for (int j = 0; j < d; j++) { lv[j] = side[j][ix[j]].level; pf[j] = side[j][ix[j]].prefix; }
          skeys.push_back(enc.cell(lv, pf)); sowner.push_back((uint32_t)qi);
          int j = 0;
          while (j < d && ix[j] + 1 == side[j].size()) { ix[j] = 0; j++; }
          if (j == d) break;
          ix[j]++;
        }
      }
    }
    // occurrence indices: sort the keys, number the equal ones in the order of the sender's points
    const size_t nreal = skeys.size();
    std::vector<uint32_t> occ(nreal, 1);
    {
      auto h64 = [](const block& k) { uint64_t a = k.get<uint64_t>(0), b = k.get<uint64_t>(1); return (a ^ (b * 0x9e3779b97f4a7c15ULL)) * 0xff51afd7ed558ccdULL; };
      std::vector<std::pair<uint64_t, uint32_t>> hs(nreal);
      for (size_t i = 0; i < nreal; i++) hs[i] = {h64(skeys[i]), (uint32_t)i};
      std::sort(hs.begin(), hs.end());
      for (size_t k = 0; k < nreal;) {  // runs of equal hashes; equal keys get 1, 2, ... in point order
        size_t e = k + 1; while (e < nreal && hs[e].first == hs[k].first) e++;
        if (e - k > 1)
          for (size_t a = k; a < e; a++) { uint32_t c = 1; for (size_t b = k; b < a; b++) if (skeys[hs[b].second] == skeys[hs[a].second]) c++; occ[hs[a].second] = c; }
        k = e;
      }
    }
    std::vector<block> sF(nreal);
    S.eval(skeys, sF, 1);
    std::vector<uint8_t> L((size_t)n_table * tab.EL);
    oc::PRNG fill(block(99, rep));
    for (size_t e = 0; e < nreal; e++) {
      uint8_t* p = &L[e * tab.EL]; uint8_t pt[64];
      tab.pad(p, sF[e], occ[e]);
      tab.enc_point(pt, Q[sowner[e]]);
      for (int b = 0; b < tab.pay; b++) p[tab.tag + b] ^= pt[b];
    }
    fill.get(L.data() + nreal * tab.EL, ((size_t)n_table - nreal) * tab.EL);  // padding entries
    {  // sort the entries by tag (hides which entry belongs to which point)
      std::vector<std::pair<uint64_t, uint32_t>> o2(n_table);
      for (long i = 0; i < n_table; i++) { uint64_t k = 0; memcpy(&k, &L[i * tab.EL], std::min(8, tab.tag)); o2[i] = {__builtin_bswap64(k), (uint32_t)i}; }
      std::sort(o2.begin(), o2.end());
      std::vector<uint8_t> L2(L.size());
      for (long i = 0; i < n_table; i++) memcpy(&L2[i * tab.EL], &L[(size_t)o2[i].second * tab.EL], tab.EL);
      L.swap(L2);
    }
    t_s += since(tp);
    // receiver: index the tags (it does not trust the order), then look up its keys
    tp = Clock::now();
    std::vector<std::pair<uint64_t, uint32_t>> ix(n_table);
    for (long i = 0; i < n_table; i++) { uint64_t k = 0; memcpy(&k, &L[i * tab.EL], std::min(8, tab.tag)); ix[i] = {k, (uint32_t)i}; }
    std::sort(ix.begin(), ix.end());
    std::set<std::pair<long, Pt>> out;
    std::vector<uint8_t> pad(tab.EL);
    long nr = design == "expand" ? N : (long)owner.size();
    for (long r = 0; r < nr; r++) {
      for (uint32_t o = 1;; o++) {
        tab.pad(pad.data(), rout[r], o);
        uint64_t k = 0; memcpy(&k, pad.data(), std::min(8, tab.tag));
        auto it = std::lower_bound(ix.begin(), ix.end(), std::make_pair(k, (uint32_t)0));
        bool hit = false;
        for (; it != ix.end() && it->first == k; ++it) {
          const uint8_t* e = &L[(size_t)it->second * tab.EL];
          if (memcmp(e, pad.data(), tab.tag)) continue;
          hit = true;
          uint8_t pt[64]; for (int b = 0; b < tab.pay; b++) pt[b] = e[tab.tag + b] ^ pad[tab.tag + b];
          Pt q = tab.dec_point(pt);
          if (design == "expand") { if (linf(W[r], q) <= delta) out.insert({r, q}); }
          else for (long i : owner[r]) if (linf(W[i], q) <= delta) out.insert({i, q});
        }
        if (!hit) break;
      }
    }
    t_r += since(tp);
    bool ok = out == exact(delta, W, Q);
    all_ok &= ok;
    double bytes = (double)orun.bytes + (double)L.size();
    mb = bytes / 1048576; flights = orun.flights + 1;
    tc.push_back(t_s + t_r); ts.push_back(t_s); trv.push_back(t_r);
    printf("  rep %d: %s (%zu matches); OPRF %.3f MB in %d flights (sender %.3f s, receiver %.3f s); table %.3f MB; sender %.3f s, receiver %.3f s\n",
           rep, ok ? "ok" : "MISMATCH", out.size(), orun.bytes / 1048576.0, orun.flights, orun.t_s, orun.t_r, L.size() / 1048576.0, t_s, t_r);
  }
  std::sort(tc.begin(), tc.end()); std::sort(ts.begin(), ts.end()); std::sort(trv.begin(), trv.end());
  const int mdn = reps / 2;
  auto net = [&](double bw, double rtt) { return tc[mdn] + flights * rtt / 2 + mb * 1048576 * 8 / bw; };
  struct rusage ru; getrusage(RUSAGE_SELF, &ru);
  printf("RESULT design=%s d=%d u=%d delta=%llu N=%ld M=%ld lam=%s tag=%d queries=%ld entries=%ld dist=%s comm_mb=%.3f flights=%d compute_s=%.3f sender_s=%.3f receiver_s=%.3f lan_s=%.3f wan_s=%.3f rss_mb=%.0f reps=%d check=%s\n",
         design.c_str(), d, u, (unsigned long long)delta, N, M, design == "covers" ? lams.c_str() : "-", tagb, n_query, n_table, clustered ? "clustered" : "uniform",
         mb, flights, tc[mdn], ts[mdn], trv[mdn], net(10e9, 0.02e-3), net(400e6, 80e-3), ru.ru_maxrss / 1024.0, reps, all_ok ? "ok" : "MISMATCH");
  return all_ok ? 0 : 1;
}
