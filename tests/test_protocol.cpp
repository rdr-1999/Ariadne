// The reference model's tests (tools/ref/test_ref.py) on the C++ implementation: covers, honest
// sessions against brute force, and every attack, which must abort with the same reason.
#include <cstdio>
#include "../src/session.h"
using namespace ari;

static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)

static int dp_min(uint64_t a, uint64_t b, const std::vector<int>& Lam) {
  std::map<uint64_t, int> best; best[b + 1] = 0;
  for (uint64_t x = b + 1; x-- > a;) {
    int v = 1 << 30;
    for (int l : Lam) if (x % (1ULL << l) == 0 && x + (1ULL << l) - 1 <= b) v = std::min(v, 1 + best[x + (1ULL << l)]);
    best[x] = v;
  }
  return best[a];
}
static void expect_abort(const char* label, const SessionResult& r, const char* must) {
  bool ok = r.aborted && r.abort_msg.find(must) != std::string::npos;
  printf("[attack] %-58s -> %s%s\n", label, ok ? "abort: " : "UNEXPECTED: ", r.aborted ? r.abort_msg.c_str() : "no abort");
  CHECK(ok);
}

int main(int argc, char** argv) {
  int threads = argc > 1 ? atoi(argv[1]) : 2;
  Timer T;
  // covers: partition, levels in Lam, minimal
  {
    Prg rng(11); int nint = 0;
    for (auto Lam : std::vector<std::vector<int>>{{0}, {0, 1}, {0, 2}, {0, 1, 3}, {0, 2, 3}, {0, 1, 2, 3, 4}, {0, 3, 5}})
      for (int it = 0; it < 1500; it++) {
        uint64_t a = rng.u64() % 1024, b = std::min<uint64_t>(1023, a + rng.u64() % 70);
        auto C = min_cover(a, b, Lam);
        std::vector<uint64_t> pts;
        for (auto& c : C) { CHECK(std::find(Lam.begin(), Lam.end(), c.level) != Lam.end()); for (uint64_t x = c.prefix << c.level; x < (c.prefix + 1) << c.level; x++) pts.push_back(x); }
        std::sort(pts.begin(), pts.end());
        bool part = pts.size() == b - a + 1; for (size_t i = 0; part && i < pts.size(); i++) part = pts[i] == a + i;
        CHECK(part); CHECK((int)C.size() == dp_min(a, b, Lam)); nint++;
      }
    printf("[cover] %d random intervals: partition, levels in Lam, minimal (= exact DP)\n", nint);
    struct Cf { uint64_t delta; std::vector<int> Lam; };
    for (auto cf : std::vector<Cf>{{3, {}}, {5, {0, 2}}, {6, {0, 1, 3}}, {7, {0, 3}}, {2, {0}}}) {
      Params prm(1, 8, cf.delta, 1, 1, cf.Lam, 1, 1);
      size_t worst = 0; long checked = 0;
      for (uint64_t qv = 0; qv < 256; qv++) {
        auto cv = prm.covers(&qv);
        worst = std::max(worst, cv[0].size());
        for (uint64_t w = 0; w < 256; w++) {
          int hits = 0;
          for (auto& c : cv[0]) for (int l : prm.Lam) if (c.level == l && c.prefix == (w >> l)) hits++;
          uint64_t dist = w > qv ? w - qv : qv - w;
          CHECK(hits == (dist <= cf.delta ? 1 : 0)); checked++;
        }
      }
      CHECK((int)worst <= prm.f_max);
      printf("[cover] delta=%llu m=%d: unique match for all (q,w) in [0,256)^2; max cover %zu <= f_max %d\n", (unsigned long long)cf.delta, prm.m, worst, prm.f_max);
    }
  }
  // honest sessions
  struct Cfg { const char* name; int d, u; uint64_t delta; long N, M; std::vector<int> Lam; int beta, lam; bool full; int reps; };
  std::vector<Cfg> cfgs = {
      {"d=2 u=10 delta=3 all levels", 2, 10, 3, 6, 6, {}, 3, 8, true, 12},
      {"d=2 u=10 delta=5 Lam={0,2}", 2, 10, 5, 5, 5, {0, 2}, 2, 6, true, 8},
      {"d=2 u=9 delta=6 Lam={0,1,3}", 2, 9, 6, 4, 5, {0, 1, 3}, 4, 4, true, 6},
      {"d=3 u=6 delta=2 all levels", 3, 6, 2, 4, 4, {}, 2, 4, true, 6},
      {"d=2 u=10 delta=3 semi-honest S", 2, 10, 3, 6, 6, {}, 3, -1, false, 8},
      {"d=2 u=32 delta=32 Lam={0..5} N=M=64", 2, 32, 32, 64, 64, {0, 1, 2, 3, 4, 5}, 0, -1, true, 2},
      {"d=1 u=20 delta=100 Lam={0,3,6}", 1, 20, 100, 40, 40, {0, 3, 6}, 0, -1, true, 2},
      {"d=2 u=64 delta=1000 Lam={0,4,8}", 2, 64, 1000, 12, 12, {0, 4, 8}, 0, -1, true, 2},
  };
  for (auto& c : cfgs) {
    Params prm(c.d, c.u, c.delta, c.N, c.M, c.Lam, c.beta, c.lam, c.full);
    int ok = 0; size_t matches = 0; SessionResult last;
    for (int r = 0; r < c.reps; r++) {
      std::vector<Pt> W, Q; gen_sets(prm, 100 + r, W, Q);
      SessionResult res = run_session(prm, W, Q, 200 + r, threads);
      auto truth = brute_force(prm, W, Q);
      if (res.aborted) printf("  unexpected abort: %s\n", res.abort_msg.c_str());
      CHECK(!res.aborted && res.out == truth);
      if (!res.aborted && res.out == truth) ok++;
      matches += truth.size(); last = res;
    }
    printf("[honest] %s: %d/%d sessions == brute force (%zu matches); nodes %d, classes %zu, M' %ld, sizes %zu/%zu/%zu/%zu/%zu\n", c.name, ok, c.reps, matches,
           prm.n_nodes(), prm.classes.size(), prm.M_prime, last.size[1], last.size[2], last.size[3], last.size[4], last.size[5]);
  }
  // the earlier table build (Params::table_fixed off, bench option table=fast) gives the same outputs
  {
    int ok = 0;
    for (auto c : std::vector<std::pair<int, uint64_t>>{{2, 3}, {3, 2}}) {
      Params prm(c.first, c.first == 2 ? 10 : 6, c.second, 6, 6, {}, 2, 4); prm.table_fixed = false;
      for (int r = 0; r < 3; r++) {
        std::vector<Pt> W, Q; gen_sets(prm, 900 + r, W, Q);
        SessionResult res = run_session(prm, W, Q, 950 + r, threads);
        bool good = !res.aborted && res.out == brute_force(prm, W, Q); CHECK(good); ok += good;
      }
    }
    printf("[table] earlier table build (table=fast): %d/6 sessions == brute force\n", ok);
  }
  // radii: every sender point with its own radius from a public set R (Params::var)
  {
    // the covers of every allowed radius: a pair meets in exactly one cell iff it is within that radius,
    // and the largest cover over R and all positions (clipped ones too) is f_max
    struct Cr { uint64_t delta; std::vector<int> Lam; std::vector<uint64_t> R; };
    for (auto cf : std::vector<Cr>{{5, {}, {0, 1, 2, 3, 4, 5}}, {6, {0, 1, 3}, {1, 3, 6}}, {7, {0, 3}, {2, 5, 6, 7}}, {9, {0, 2, 3}, {1, 2, 3, 4, 5, 6, 7, 8, 9}}}) {
      Params prm(1, 8, cf.delta, 1, 1, cf.Lam, 1, 1, true, 1, cf.R);
      size_t worst = 0; long checked = 0;
      for (uint64_t r : prm.radii)
        for (uint64_t qv = 0; qv < 256; qv++) {
          auto cv = prm.covers(&qv, r);
          worst = std::max(worst, cv[0].size());
          for (uint64_t w = 0; w < 256; w++) {
            int hits = 0;
            for (auto& c : cv[0]) for (int l : prm.Lam) if (c.level == l && c.prefix == (w >> l)) hits++;
            uint64_t dist = w > qv ? w - qv : qv - w;
            CHECK(hits == (dist <= r ? 1 : 0)); checked++;
          }
        }
      CHECK((int)worst == prm.f_max);
      printf("[radii] delta=%llu m=%d R={%s}: unique match for every radius and all (q,w) in [0,256)^2; max cover %zu = f_max %d\n",
             (unsigned long long)cf.delta, prm.m, prm.radii_str().c_str(), worst, prm.f_max);
    }
    // f_max over R at the headline setting: all radii need 9 cells per side, the menu {8, 16, 32} 7, as one radius
    { std::vector<uint64_t> all; for (uint64_t r = 1; r <= 32; r++) all.push_back(r);
      Params a(2, 32, 32, 64, 64, {0, 1, 2, 3, 4, 5}, 0, -1, true, 16, all), b(2, 32, 32, 64, 64, {0, 1, 2, 3, 4, 5}, 0, -1, true, 16, {8, 16, 32}),
             c(2, 32, 32, 64, 64, {0, 1, 2, 3, 4, 5}, 0, -1, true, 16);
      CHECK(a.f_max == 9 && b.f_max == 7 && c.f_max == 7 && a.rb == 1 && b.rb == 1 && c.rb == 0 && worst_radius(a) == 30);
      printf("[radii] d=2 delta=32 Lam={0..5}: f_max %d for R={1-32} (worst radius %llu), %d for R={8,16,32}, %d for R={32}\n",
             a.f_max, (unsigned long long)worst_radius(a), b.f_max, c.f_max); }
    // honest sessions; the receiver's points include, for some sender points, one at exactly the
    // point's radius and one just past it
    auto var_sets = [](const Params& prm, uint64_t seed, std::vector<Pt>& W, std::vector<Pt>& Q) {
      std::vector<Pt> W0; gen_sets(prm, seed, W0, Q); add_radii(prm, seed, Q);
      Prg rng(seed + 17); const uint64_t U = prm.umax();
      std::set<Pt> Ws;
      for (size_t k = 0; k < Q.size() && (long)Ws.size() + 2 <= prm.N / 2 + 1; k++) {
        const Pt& q = Q[k]; uint64_t r = q[prm.d];
        if (q[0] > U - r - 1) continue;
        Pt a(q.begin(), q.begin() + prm.d), b = a; a[0] = q[0] + r; b[0] = q[0] + r + 1;
        Ws.insert(a); Ws.insert(b);
      }
      for (auto& w : W0) { if ((long)Ws.size() >= prm.N) break; Ws.insert(w); }
      while ((long)Ws.size() < prm.N) { Pt w(prm.d); for (auto& x : w) x = prm.u == 64 ? rng.u64() : rng.u64() & U; Ws.insert(w); }
      W.assign(Ws.begin(), Ws.end());
    };
    auto range = [](uint64_t a, uint64_t b) { std::vector<uint64_t> v; for (uint64_t r = a; r <= b; r++) v.push_back(r); return v; };
    struct Cv { const char* name; int d, u; uint64_t delta; long N, M; std::vector<int> Lam; int beta, lam; bool full; std::vector<uint64_t> R; bool tfix; int reps; };
    std::vector<Cv> vc = {
        {"d=2 u=10 delta=5 R={1-5}", 2, 10, 5, 6, 6, {}, 3, 8, true, range(1, 5), true, 10},
        {"d=2 u=9 delta=6 Lam={0,1,3} R={1,3,6}", 2, 9, 6, 6, 5, {0, 1, 3}, 4, 4, true, {1, 3, 6}, true, 6},
        {"d=3 u=6 delta=3 R={0-3}", 3, 6, 3, 6, 4, {}, 2, 4, true, range(0, 3), true, 6},
        {"d=2 u=10 delta=5 R={1-5} semi-honest", 2, 10, 5, 6, 6, {}, 3, -1, false, range(1, 5), true, 8},
        {"d=2 u=10 delta=5 R={1-5} table=fast", 2, 10, 5, 6, 6, {}, 3, 8, true, range(1, 5), false, 6},
        {"d=2 u=32 delta=32 Lam={0..5} R={1-32} N=M=64", 2, 32, 32, 64, 64, {0, 1, 2, 3, 4, 5}, 0, -1, true, range(1, 32), true, 2},
        {"d=1 u=20 delta=100 Lam={0,3,6} R={10,50,100}", 1, 20, 100, 40, 40, {0, 3, 6}, 0, -1, true, {10, 50, 100}, true, 2},
    };
    for (auto& c : vc) {
      Params prm(c.d, c.u, c.delta, c.N, c.M, c.Lam, c.beta, c.lam, c.full, 1, c.R); prm.table_fixed = c.tfix;
      int ok = 0; size_t matches = 0, boundary = 0; SessionResult last;
      for (int r = 0; r < c.reps; r++) {
        std::vector<Pt> W, Q; var_sets(prm, 300 + r, W, Q);
        SessionResult res = run_session(prm, W, Q, 400 + r, threads);
        auto truth = brute_force(prm, W, Q);
        if (res.aborted) printf("  unexpected abort: %s\n", res.abort_msg.c_str());
        CHECK(!res.aborted && res.out == truth);
        if (!res.aborted && res.out == truth) ok++;
        for (auto& o : truth) { CHECK(o.second.size() == (size_t)prm.d + 1); if (linf(W[o.first].data(), o.second.data(), prm.d) == o.second[prm.d]) boundary++; }
        matches += truth.size(); last = res;
      }
      printf("[radii] %s: %d/%d sessions == brute force (%zu matches, %zu at exactly the radius); f_max %d, M' %ld, M5 %zu B\n", c.name, ok, c.reps, matches, boundary,
             prm.f_max, prm.M_prime, last.size[prm.full ? 5 : 3]);
    }
    // a cheating sender's entries on w0's cell: a point within its claimed radius is output (allowed by F);
    // a point outside its claimed radius, a radius outside R and a radius above delta are not, and do not abort
    Params ap(2, 10, 5, 6, 6, {}, 3, 8, true, 1, {1, 2, 4, 5});
    std::vector<Pt> W, Q; var_sets(ap, 7, W, Q);
    std::vector<Pt> Qm(Q.begin(), Q.end() - 1);
    Pt w0 = W[0];
    auto at = [&](uint64_t dx, uint64_t rad) { Pt p = w0; p[0] = w0[0] + 6 <= 1023 ? w0[0] + dx : w0[0] - dx; p.push_back(rad); return p; };
    Pt e1 = at(2, 2), e2 = at(3, 2), e3 = at(3, 3), e4 = at(6, 6);
    SenderTamper t;
    for (auto& e : {e1, e2, e3, e4}) t.extra_entries.push_back({{0, 0}, {w0[0], w0[1]}, e, 0});
    SessionResult r = run_session(ap, W, Qm, 1, threads, t);
    auto truth = brute_force(ap, W, Qm);
    CHECK(!r.aborted && r.out.count({0, e1}) && !r.out.count({0, e2}) && !r.out.count({0, e3}) && !r.out.count({0, e4}));
    auto rest = r.out; rest.erase({0, e1}); CHECK(rest == truth);
    printf("[attack] S (R={1,2,4,5}): entries on w0's cell: in-radius point output (allowed by F); point outside its radius, radius 3 and radius 6 ignored, no abort\n");
  }
  // attacks (corrupt sender / receiver)
  Params prm(2, 10, 3, 6, 6, {}, 3, 8);
  std::vector<Pt> W, Q; gen_sets(prm, 7, W, Q);
  auto S = [&](std::function<void(SenderTamper&)> f, std::vector<Pt> q = {}) { SenderTamper t; f(t); return run_session(prm, W, q.empty() ? Q : q, 1, threads, t); };
  auto R = [&](std::function<void(ReceiverTamper&)> f) { ReceiverTamper t; f(t); return run_session(prm, W, Q, 1, threads, SenderTamper(), t); };
  expect_abort("S: one U value replaced (instance 2, node 5)", S([](SenderTamper& t) { t.bad_U[0] = 2; t.bad_U[1] = 5; }), "edge check");
  expect_abort("S: wrong edge hash", S([](SenderTamper& t) { t.bad_h = true; }), "edge check");
  expect_abort("S: one E-tree point wrong", S([](SenderTamper& t) { t.bad_E[0] = 0; t.bad_E[1] = 0; t.bad_E[2] = 2; t.bad_E[3] = 1; }), "link / DLEQ");
  expect_abort("S: Fischlin proof bit flipped", S([](SenderTamper& t) { t.bad_fischlin = true; }), "Fischlin");
  expect_abort("S: broken link (c != theta^Delta) at position 4", S([](SenderTamper& t) { t.broken_link_pos = 4; }), "link / DLEQ");
  expect_abort("R: non-bit VOLE input (instance 1, position 3)", R([](ReceiverTamper& t) { t.nonbit_i = 1; t.nonbit_t = 3; }), "bit check");
  expect_abort("R: lies about one sacrificed bit", R([](ReceiverTamper& t) { t.lie_s = 0; t.lie_t = 2; }), "sacrificed opening");
  // malicious table content on w0's cell: a far point (filtered) and a point within delta (allowed by F)
  {
    std::vector<Pt> Qm(Q.begin(), Q.end() - 1);
    Pt w0 = W[0], far(2), near(2);
    for (int j = 0; j < 2; j++) { far[j] = (w0[j] + 200) % 1024; near[j] = std::min<uint64_t>(1023, w0[j] + 2); }
    SenderTamper t; t.extra_entries = {{{0, 0}, w0, far, 0}, {{0, 0}, w0, near, 0}};
    SessionResult r = run_session(prm, W, Qm, 1, threads, t);
    auto truth = brute_force(prm, W, Qm);
    CHECK(!r.aborted && !r.out.count({0, far}) && r.out.count({0, near}));
    auto rest = r.out; rest.erase({0, near}); CHECK(rest == truth);
    printf("[attack] S: extra table entries on w0's cell: far point filtered by the distance check, in-ball point output (allowed by F)\n");
  }
  // shared cells: two sender points whose covers overlap give distinct tags
  {
    Params p2(2, 10, 3, 2, 2, {}, 3, 4);
    std::vector<Pt> Qs = {{500, 37}, {502, 38}};
    std::set<std::string> c0, c1; size_t shared = 0;
    for (int qi = 0; qi < 2; qi++) {
      auto cv = p2.covers(Qs[qi].data());
      for (auto& a : cv[0]) for (auto& b : cv[1]) { char k[64]; snprintf(k, 64, "%d,%llu,%d,%llu", a.level, (unsigned long long)a.prefix, b.level, (unsigned long long)b.prefix); (qi ? c1 : c0).insert(k); }
    }
    for (auto& k : c0) shared += c1.count(k);
    Prg rng(5); Sender snd(p2, Qs, rng, 1); snd.sid.assign(32, 0);
    VoleS v; v.Delta.assign(p2.n_pos, fe_u64<ModPP>(7)); v.K.assign((size_t)p2.n_inst * p2.n_pos, fe_u64<ModPP>(1));
    snd.keygen(v);
    Bytes L = snd.table(); size_t EL = Params::TAU + p2.pl();
    std::set<std::string> tags; for (long n = 0; n < p2.M_prime; n++) tags.insert(std::string((const char*)&L[n * EL], Params::TAU));
    CHECK(shared > 0 && (long)tags.size() == p2.M_prime);
    printf("[leak fix] %zu cells shared by two sender points; all %ld table tags distinct\n", shared, p2.M_prime);
  }
  // an entry placed after a gap in the occurrence index is unreachable
  {
    std::vector<Pt> Qm(Q.begin(), Q.end() - 1);
    Pt w0 = W[0], q1(2), q2(2); for (int j = 0; j < 2; j++) { q1[j] = std::min<uint64_t>(1023, w0[j] + 1); q2[j] = std::min<uint64_t>(1023, w0[j] + 2); }
    SenderTamper t; t.extra_entries = {{{0, 0}, w0, q1, 0}}; t.orphan_entries = {{{0, 0}, w0, q2, 3}};
    SessionResult r = run_session(prm, W, Qm, 1, threads, t);
    CHECK(!r.aborted && r.out.count({0, q1}) && !r.out.count({0, q2}));
    printf("[attack] S: entry placed after a gap in the occurrence index is unreachable; the chained entry is output\n");
  }
  // broken link + guessed sacrificed bits: the link check passes with probability 2^-lam_link
  {
    Params p2(2, 10, 3, 6, 6, {}, 3, 2);
    std::vector<Pt> W2, Q2; gen_sets(p2, 7, W2, Q2);
    int passes = 0, edge_fail = 0, trials = 60;
    for (int r = 0; r < trials; r++) {
      Prg g(900 + r); int gb[2] = {(int)g.bit(), (int)g.bit()};
      SenderTamper t; t.broken_link_pos = 4; t.guess_bits = [gb](int s, int tt) { return tt == 4 ? gb[s] : 0; };
      SessionResult res = run_session(p2, W2, Q2, 500 + r, threads, t);
      if (!(res.aborted && res.abort_msg.find("link") != std::string::npos)) { passes++; if (res.aborted && res.abort_msg.find("edge") != std::string::npos) edge_fail++; }
    }
    CHECK(passes > 3 && passes < 30);
    printf("[attack] broken link + guessed sacrificed bits, lam_link=2: link check passed %d/%d (expect ~%d); of those, the edge check aborted %d\n", passes, trials, trials / 4, edge_fail);
  }
  printf("%s in %.1f s (%d failures)\n", fails ? "FAILED" : "all protocol tests passed", T.sec(), fails);
  return fails != 0;
}
