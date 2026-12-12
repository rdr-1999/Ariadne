// The LPN-based F_bVOLE (src/vole.h): correlations on every instance and position, the key groups,
// sessions on top of it, and tampering by either party, where every run must either abort or end
// with correct correlations.
#include <cstdio>
#include "../src/session.h"
#include "../src/vole.h"
using namespace ari;
static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)

struct Run { bool aborted = false; std::string msg; VoleS vs; VoleR vr; size_t sz[5] = {0, 0, 0, 0, 0}; };
static Run run(const Params& prm, const LpnCfg& cfg, const std::vector<Fpp>& X, uint64_t seed, LvoleTamper ts = {}, LvoleTamper tr = {}) {
  Run o; Prg rS(seed), rR(seed + 1); Bytes sidv(16); rS.bytes(sidv.data(), 16);
  LvoleS S; LvoleR R; S.tam = ts; R.tam = tr;
  try {
    Bytes v1 = lvole_v1(prm, cfg, rS, S, sidv, 2);
    Bytes v2 = lvole_v2(prm, cfg, X, rR, v1, R, sidv, 2);
    Bytes v3 = lvole_v3(prm, v2, rS, S, o.vs, 2);
    Bytes v4 = lvole_v4(prm, v3, R, o.vr, 2);
    lvole_check(prm, v4, S);
    Bytes v5 = lvole_v5(prm, S);
    lvole_confirm(prm, v5, R);
    o.sz[0] = v1.size(); o.sz[1] = v2.size(); o.sz[2] = v3.size(); o.sz[3] = v4.size(); o.sz[4] = v5.size();
  } catch (Abort& e) { o.aborted = true; o.msg = e.what(); }
  return o;
}
// M = K + X Delta_t everywhere; X keeps the receiver's inputs except on the mask instance; Delta_t = 2^{e_t} Delta_g
static bool correct(const Params& prm, const Run& o, const std::vector<Fpp>& X) {
  const size_t n = (size_t)prm.n_inst * prm.n_pos; const long mask = prm.N + prm.lam_link;
  if (o.vs.K.size() != n || o.vr.M.size() != n || o.vr.X.size() != n || (int)o.vs.Delta.size() != prm.n_pos) return false;
  for (size_t e = 0; e < n; e++) {
    Fpp r; mul(r, o.vs.Delta[e % prm.n_pos], o.vr.X[e]); add(r, r, o.vs.K[e]);
    if (!eq(r, o.vr.M[e])) return false;
    if ((long)(e / prm.n_pos) != mask && !eq(o.vr.X[e], X[e])) return false;
  }
  for (int t = 0; t < prm.n_pos; t++) {
    const std::vector<int> P = prm.group_positions(prm.group_of(t));
    Fpp d = o.vs.Delta[P[0]]; for (int x = 0; x < prm.expo_of(t); x++) dbl(d, d);
    if (!eq(d, o.vs.Delta[t]) || is_zero(o.vs.Delta[t])) return false;
  }
  return true;
}

// the expand-accumulate code: one reduction per output (EaAcc) against a term-by-term reference, and the
// sparse encoding of a regular noise vector against the dense encoding of the same vector
static void test_ea() {
  Prg r(4242); int bad = 0;
  Fpp top; for (int j = 0; j < 4; j++) top.l[j] = k::PP[j]; top.l[0] -= 1;  // p' - 1
  for (int it = 0; it < 2000; it++) {
    const int kb = it % 7 == 0 ? 1 : it % 7 == 1 ? 1000 : 2 * (1 + it % 40);
    EaAcc acc; Fpp ref = fe_zero<ModPP>(), t;
    for (int l = 0; l < kb; l++) {
      uint8_t b[16]; r.bytes(b, 16); if (it % 5 == 0) memset(b, 0xff, 16);
      Fpp g = small_fe(b), z = (it % 3 == 0) ? top : r.field<ModPP>(false);
      acc.mac(g, z); mul(t, g, z); add(ref, ref, t);
    }
    Fpp o; acc.reduce(o); bad += !eq(o, ref);
  }
  CHECK(bad == 0);
  for (int kb : {10, 40}) for (long Bk : {2L, 3L, 1000L, 2072L}) {
    const int t = 9; const long Nc = t * Bk, n = 300; uint8_t seed[16]; r.bytes(seed, 16);
    std::vector<uint32_t> alpha(t); std::vector<Fpp> beta(t); std::vector<Fpp> z(Nc, fe_zero<ModPP>());
    for (int i = 0; i < t; i++) { alpha[i] = (uint32_t)(r.u64() % Bk); beta[i] = r.field<ModPP>(true); z[i * Bk + alpha[i]] = beta[i]; }
    std::vector<Fpp> ref(n), dense(n), sparse(n);
    { std::vector<Fpp> A(z); for (long i = 1; i < Nc; i++) add(A[i], A[i], A[i - 1]);
      Prg g(seed); std::vector<uint64_t> pos(kb); std::vector<Fpp> gam(kb); Fpp tt;
      for (long k2 = 0; k2 < n; k2++) { ea_positions(g, Nc, kb, pos.data(), gam.data()); ref[k2] = fe_zero<ModPP>();
        for (int l = 0; l < kb; l++) { mul(tt, gam[l], A[pos[l]]); add(ref[k2], ref[k2], tt); } } }
    std::vector<Fpp> zz(z); ea_expand_dense(zz, dense.data(), n, seed, kb, 2);
    ea_expand_sparse(alpha, beta, Bk, sparse.data(), n, Nc, seed, kb, 2);
    int d1 = 0, d2 = 0; for (long k2 = 0; k2 < n; k2++) { d1 += !eq(dense[k2], ref[k2]); d2 += !eq(sparse[k2], ref[k2]); }
    CHECK(d1 == 0); CHECK(d2 == 0);
  }
  printf("[ea] one reduction per output matches the term-by-term sum (2000 sums, up to 1000 terms); dense and sparse encodings match the reference: %s\n", bad ? "NO" : "yes");
}

int main() {
  test_ea();
  struct Cfg { Params prm; LpnCfg cfg; };
  LpnCfg small; small.t = 16;
  LpnCfg tiny; tiny.t = 8;
  std::vector<Cfg> cfgs = {{Params(2, 32, 32, 40, 40, {}, 0, -1, true, 16), small}, {Params(2, 32, 32, 40, 40, {}, 0, -1, true, 1), small},
                           {Params(3, 8, 2, 5, 7, {}, 0, -1, true, 3), tiny}, {Params(2, 32, 32, 40, 40, {}, 0, -1, true, 16), LpnCfg()},
                           {Params(2, 10, 3, 6, 6, {}, 3, -1, false, 4), tiny}};
  for (size_t ci = 0; ci < cfgs.size(); ci++) {
    const Params& prm = cfgs[ci].prm;
    std::vector<Pt> W, Q; gen_sets(prm, 50 + ci, W, Q);
    Prg rx(7 + ci); Receiver tmp(prm, W, rx, 1); std::vector<Fpp> X = tmp.vole_inputs();
    Run o = run(prm, cfgs[ci].cfg, X, 100 + ci);
    CHECK(!o.aborted); CHECK(correct(prm, o, X));
    SessionResult res = run_session(prm, W, Q, 900 + ci, 2, SenderTamper(), ReceiverTamper(), &o.vs, &o.vr);
    bool ok = !res.aborted && res.out == brute_force(prm, W, Q);
    CHECK(ok);
    printf("[vole] %s groups=%d t=%d: %s; V1 %zu B, V2 %zu B, V3 %zu B, V4 %zu B, V5 %zu B; session %s\n", prm.describe().c_str(), prm.n_groups(), cfgs[ci].cfg.t,
           o.aborted ? ("abort: " + o.msg).c_str() : (correct(prm, o, X) ? "M = K + Delta X on every instance and position" : "WRONG"), o.sz[0], o.sz[1], o.sz[2], o.sz[3], o.sz[4], ok ? "ok" : "MISMATCH");
  }
  // tampering: every run aborts or keeps correct correlations
  const Params prm(2, 32, 32, 40, 40, {}, 0, -1, true, 16);
  std::vector<Pt> W, Q; gen_sets(prm, 77, W, Q);
  Prg rx(8); Receiver tmp(prm, W, rx, 1); std::vector<Fpp> X = tmp.vole_inputs();
  const auto G = lpn_shape(prm, small);
  auto trial = [&](const char* what, LvoleTamper ts, LvoleTamper tr, int& ab, int& good, uint64_t seed) {
    Run o = run(prm, small, X, seed, ts, tr);
    if (o.aborted) ab++; else if (correct(prm, o, X)) good++; else { printf("FAIL %s: passed with wrong correlations\n", what); fails++; }
  };
  int ab = 0, good = 0;
  for (int k = 0; k < 6; k++) { LvoleTamper ts; ts.d_tree = k * 7; trial("d", ts, {}, ab, good, 300 + k); }
  CHECK(ab == 6); printf("[tamper] S: wrong d in a tree: %d/6 aborted\n", ab);
  ab = good = 0;
  for (int g = 0; g < 4; g++) { LvoleTamper tr; tr.xprime_g = g; trial("x'", {}, tr, ab, good, 310 + g); }
  CHECK(ab == 4); printf("[tamper] R: wrong x' in a group: %d/4 aborted\n", ab);
  ab = good = 0;
  for (int k = 0; k < 16; k++) { LvoleTamper tr; tr.kos_byte = 1000 + 997 * k; trial("kos", {}, tr, ab, good, 320 + k); }
  CHECK(ab > 0 && ab + good == 16);
  printf("[tamper] R: one bit of the IKNP matrix flipped: %d/16 aborted (KOS), %d/16 unaffected (key bit 0)\n", ab, good);
  ab = good = 0;
  for (int k = 0; k < 24; k++) { LvoleTamper ts; ts.ggm_ot = (long)G[k % 4].ot0 + 5 * k; trial("ggm", ts, {}, ab, good, 330 + k); }
  CHECK(ab > 0 && good > 0 && ab + good == 24);
  printf("[tamper] S: one masked level sum changed: %d/24 aborted, %d/24 unaffected (the receiver took the other one)\n", ab, good);
  ab = good = 0;
  int by_r = 0;
  for (int k = 0; k < 24; k++) {  // a sender that ignores its own check: the receiver's confirmation must catch it
    LvoleTamper ts; ts.ggm_ot = (long)G[k % 4].ot0 + 5 * k + 1; ts.skip_check = true;
    Run o = run(prm, small, X, 400 + k, ts, {});
    if (o.aborted) { ab++; if (o.msg.find("receiver") != std::string::npos) by_r++; } else if (correct(prm, o, X)) good++; else { printf("FAIL skip: passed with wrong correlations\n"); fails++; }
  }
  CHECK(ab > 0 && good > 0 && ab + good == 24 && by_r == ab);
  printf("[tamper] S changes a level sum and ignores its check: %d/24 aborted by the receiver's confirmation, %d/24 unaffected\n", ab, good);
  ab = good = 0;
  for (int k = 0; k < 24; k++) { LvoleTamper tr; tr.copee_u = (long)(k * 41) * (small.t + 1) + (k % (small.t + 1)); trial("copee", {}, tr, ab, good, 360 + k); }
  CHECK(ab > 0 && good > 0 && ab + good == 24);
  printf("[tamper] R: one COPEe correction changed: %d/24 aborted (key bit 1), %d/24 unaffected (key bit 0)\n", ab, good);
  printf(fails ? "%d FAILURES\n" : "all VOLE tests passed (0 failures)\n", fails);
  return fails != 0;
}
