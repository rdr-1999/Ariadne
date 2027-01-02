// The LPN-based F_bVOLE (src/vole.h): correlations on every instance and position, the key groups,
// sessions on top of it, and tampering by either party, where every run must either abort or end
// with correct correlations.
#include <set>
#include <cstdio>
#include "../src/session.h"
#include "../src/vole.h"
using namespace ari;
static int fails = 0;
#define CHECK(c) do { if (!(c)) { printf("FAIL %s:%d %s\n", __FILE__, __LINE__, #c); fails++; } } while (0)

// reached: the number of VOLE messages completed (1..6), so that a test can tell where a run aborted
struct Run { bool aborted = false; std::string msg; VoleS vs; VoleR vr; size_t sz[6] = {0, 0, 0, 0, 0, 0}; int reached = 0; };
static Run run(const Params& prm, const LpnCfg& cfg, const std::vector<Fpp>& X, uint64_t seed, LvoleTamper ts = {}, LvoleTamper tr = {}) {
  Run o; Prg rS(seed), rR(seed + 1); Bytes sidv(16); rS.bytes(sidv.data(), 16);
  LvoleS S; LvoleR R; S.tam = ts; R.tam = tr;
  try {
    Bytes v1 = lvole_v1(prm, cfg, rS, S, sidv, 2); o.sz[0] = v1.size(); o.reached = 1;
    Bytes v2 = lvole_v2(prm, cfg, X, rR, v1, R, sidv, 2); o.sz[1] = v2.size(); o.reached = 2;
    Bytes v3 = lvole_v3(prm, v2, rS, S, o.vs, 2); o.sz[2] = v3.size(); o.reached = 3;
    Bytes v4 = lvole_v4(prm, v3, R, o.vr, 2); o.sz[3] = v4.size();
    lvole_check(prm, v4, S); o.reached = 4;
    Bytes v5 = lvole_v5(prm, S); o.sz[4] = v5.size();
    lvole_confirm(prm, v5, R); o.reached = 5;
    Bytes v6 = lvole_v6(prm, R, 2); o.sz[5] = v6.size();
    lvole_derand(prm, v6, o.vs, 2); o.reached = 6;
  } catch (Abort& e) { o.aborted = true; o.msg = e.what(); }
  return o;
}
// A whole session on the LPN VOLE in the order of the flights, V1 | V2 | V3 | V4 | V5 | V6 | M1 | M2 | M3 |
// M4 | M5, recording what the receiver sends; the receiver checks V5 before it sends V6 or M2.
struct Sched { bool aborted = false; std::string msg; std::vector<std::string> sent_by_R; bool out_ok = false; };
static Sched run_schedule(const Params& prm, const LpnCfg& cfg, const std::vector<Pt>& W, const std::vector<Pt>& Q, uint64_t seed, LvoleTamper ts = {}) {
  Sched o; Prg rS(seed), rR(seed + 1), rngS(seed + 2), rngR(seed + 3); Bytes sidv(16); rS.bytes(sidv.data(), 16);
  uint8_t nR[16], nS[16]; rS.bytes(nR, 16); rS.bytes(nS, 16); Bytes sid = sid_of(prm, nR, nS);
  Sender S(prm, Q, rngS, 2); Receiver R(prm, W, rngR, 2);
  LvoleS ls; LvoleR lr; ls.tam = ts; VoleS vs; VoleR vr;
  try {
    Bytes v1 = lvole_v1(prm, cfg, rS, ls, sidv, 2);
    Bytes v2 = lvole_v2(prm, cfg, R.vole_inputs(), rR, v1, lr, sidv, 2); o.sent_by_R.push_back("V2");
    Bytes v3 = lvole_v3(prm, v2, rS, ls, vs, 2);
    Bytes v4 = lvole_v4(prm, v3, lr, vr, 2); R.X = vr.X; o.sent_by_R.push_back("V4");
    lvole_check(prm, v4, ls); Bytes v5 = lvole_v5(prm, ls);
    lvole_confirm(prm, v5, lr); Bytes v6 = lvole_v6(prm, lr, 2); o.sent_by_R.push_back("V6");
    lvole_derand(prm, v6, vs, 2); S.keygen(vs); Bytes m1 = S.msg1(sid);
    Bytes m2 = R.msg2(sid, m1, vr.M); o.sent_by_R.push_back("M2");
    Bytes m3 = S.msg3(m2);
    Bytes m4 = R.msg4(m3); o.sent_by_R.push_back("M4");
    Bytes m5 = S.msg5(m4);
    o.out_ok = R.finish(m5) == brute_force(prm, W, Q);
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

// A receiver whose GGM choice bits point at a leaf outside the block (index B < 2^h) learns every used leaf.
// Without psi, d + (sum of the used leaves) would be the sender's COPEe key K_beta, and Delta_g would follow
// from M_beta = K_beta + beta Delta_g. With psi, neither that sum nor its completion with the unused leaves
// that the receiver knows gives K_beta.
static void test_unused_leaf() {
  LpnCfg small; small.t = 16;
  const Params prm(2, 32, 32, 40, 40, {}, 0, -1, true, 16);
  std::vector<Pt> W, Q; gen_sets(prm, 78, W, Q);
  Prg rx(9); Receiver tmp(prm, W, rx, 1); std::vector<Fpp> X = tmp.vole_inputs();
  const auto G = lpn_shape(prm, small);
  CHECK((1L << G[0].h) > G[0].B);  // the case that needs psi
  int leaked = 0, trials = 8;
  for (int it = 0; it < trials; it++) {
    const int k = (it * 5) % small.t;
    Prg rS(1100 + it), rR(1200 + it); Bytes sidv(16); rS.bytes(sidv.data(), 16);
    LvoleS S; LvoleR R; VoleS vs; R.tam.unused_leaf = k;
    Bytes v1 = lvole_v1(prm, small, rS, S, sidv, 2);
    Bytes v2 = lvole_v2(prm, small, X, rR, v1, R, sidv, 2);
    Bytes v3 = lvole_v3(prm, v2, rS, S, vs, 2);
    const LpnGroup& Gg = R.G[0]; const int h = Gg.h; const size_t L = (size_t)Gg.B; const uint32_t al = R.alpha[0][k];
    CHECK(al == L);
    const uint8_t* part = v3.data() + Gg.v3off;
    std::vector<__m128i> cur(1, _mm_setzero_si128()), nxt; size_t p = 0;  // the receiver's reconstruction, as in lvole_v4
    for (int l = 0; l < h; l++) {
      const int b = (int)((al >> (h - 1 - l)) & 1), side = 1 - b; const size_t j = Gg.ot0 + (size_t)k * h + l;
      __m128i msg = _mm_xor_si128(_mm_loadu_si128((const __m128i*)(part + ((size_t)k * h + l) * 32 + 16 * side)), tccr(j, R.t[j], R.aes.tc));
      Aes128 A0, A1; R.aes.key(A0, 0, (uint32_t)k, (uint32_t)l, 0); R.aes.key(A1, 0, (uint32_t)k, (uint32_t)l, 1);
      nxt.assign(cur.size() * 2, _mm_setzero_si128()); __m128i known = _mm_setzero_si128();
      for (size_t i = 0; i < cur.size(); i++) { if (i == p) continue; ggm_children(cur[i], nxt[2 * i], nxt[2 * i + 1], A0, A1); known = _mm_xor_si128(known, nxt[2 * i + side]); }
      nxt[2 * p + side] = _mm_xor_si128(msg, known); p = 2 * p + b; cur.swap(nxt);
    }
    Aes128 AL; R.aes.key(AL, 0, (uint32_t)k, 0, 2);
    Fpp sum = fe_zero<ModPP>(), lf; for (size_t i = 0; i < L; i++) { leaf_field(lf, cur[i], AL); add(sum, sum, lf); }
    __m128i xu = _mm_setzero_si128(); for (size_t i = L; i < cur.size(); i++) if (i != al) xu = _mm_xor_si128(xu, cur[i]);
    Fpp d; CHECK(from_bytes(d, part + (size_t)small.t * h * 32 + (size_t)k * 32));
    Fpp k1, k2; add(k1, d, sum); leaf_field(lf, xu, AL); add(k2, k1, lf);
    leaked += eq(k1, S.Kb[0][k]) || eq(k2, S.Kb[0][k]);
  }
  CHECK(leaked == 0);
  printf("[unused leaf] R punctures leaf B of a tree (B = %ld of %ld leaves): K_beta recovered in %d/%d runs\n", G[0].B, 1L << G[0].h, leaked, trials);
}

// The 128-bit keying of the VOLE's AES: every (group, tree, level, use) of a session gets its own key, the
// keys of two sessions differ, and the base-OT expansions get distinct salts (Section 8 of the paper).
static void test_keying() {
  const Params prm(2, 32, 32, 1L << 12, 1L << 12, {}, 0, -1, true, 16);
  const auto G = lpn_shape(prm, LpnCfg());
  Bytes sa(16, 0x11), sb(16, 0x22); VoleAes A, B; A.init(sa); B.init(sb);
  std::set<std::string> keys; size_t n = 0; int clash = 0;
  for (int g = 0; g < prm.n_groups(); g++)
    for (int k = 0; k < 128; k++)
      for (int l = 0; l < G[g].h; l++)
        for (int u = 0; u < 3; u++) {
          if (u == 2 && l) continue;
          for (const VoleAes* V : {&A, &B}) {
            Aes128 a; V->key(a, (uint32_t)g, (uint32_t)k, (uint32_t)l, (uint32_t)u);
            keys.insert(std::string((const char*)&a.rk[0], 16)); n++;
          }
        }
  clash += (int)(n - keys.size());
  std::set<uint64_t> salts; size_t ns = 0;
  for (uint32_t k = 0; k < base_ot_count(prm); k++) for (int b = 0; b < 2; b++) { salts.insert(ot_salt(sa, k, b)); ns++; }
  clash += (int)(ns - salts.size());
  uint8_t key[16] = {7}, o1[64], o2[64]; Prg p1(key, ot_salt(sa, 5, 0)), p2(key, ot_salt(sa, 6, 0)); p1.bytes(o1, 64); p2.bytes(o2, 64);
  CHECK(clash == 0 && memcmp(o1, o2, 64) != 0);
  printf("[keying] %zu GGM and leaf keys over two sessions and %zu base-OT salts at N = 2^12, w = 16: all distinct\n", n, ns);
}

int main() {
  test_ea();
  test_unused_leaf();
  test_keying();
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
    printf("[vole] %s groups=%d t=%d: %s; V1 %zu B, V2 %zu B, V3 %zu B, V4 %zu B, V5 %zu B, V6 %zu B; session %s\n", prm.describe().c_str(), prm.n_groups(), cfgs[ci].cfg.t,
           o.aborted ? ("abort: " + o.msg).c_str() : (correct(prm, o, X) ? "M = K + Delta X on every instance and position" : "WRONG"), o.sz[0], o.sz[1], o.sz[2], o.sz[3], o.sz[4], o.sz[5], ok ? "ok" : "MISMATCH");
    if (prm.full) {  // the same session in the order of the flights
      Sched sc = run_schedule(prm, cfgs[ci].cfg, W, Q, 600 + ci);
      CHECK(!sc.aborted && sc.out_ok);
      printf("[schedule] %s: eleven flights, %s\n", prm.describe().c_str(), !sc.aborted && sc.out_ok ? "output equals brute force" : ("FAILED " + sc.msg).c_str());
    }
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
  int ab = 0, good = 0, by_r = 0, early = 0;
  for (int k = 0; k < 6; k++) {
    LvoleTamper ts; ts.d_tree = k * 7; Run o = run(prm, small, X, 300 + k, ts, {});
    if (o.aborted) { ab++; by_r += o.msg.find("receiver") != std::string::npos && o.reached == 4; } else if (correct(prm, o, X)) good++; else { printf("FAIL d: passed with wrong correlations\n"); fails++; }
  }
  CHECK(ab == 6 && by_r == 6); printf("[tamper] S: wrong d in a tree: %d/6 aborted, all by the receiver's check of V5\n", ab);
  // the scenario of the d_tree review: the receiver must abort before it sends anything computed from its MACs
  { int before_m2 = 0;
    for (int k = 0; k < 6; k++) {
      LvoleTamper ts; ts.d_tree = k * 7 + 3; Sched sc = run_schedule(prm, small, W, Q, 700 + k, ts);
      before_m2 += sc.aborted && sc.msg.find("receiver: VOLE consistency check failed") != std::string::npos && sc.sent_by_R == std::vector<std::string>{"V2", "V4"};
    }
    CHECK(before_m2 == 6);
    printf("[tamper] S: wrong d in a tree, whole session: %d/6 aborted by the receiver after V2 and V4 only, before V6 and M2\n", before_m2); }
  ab = good = 0;
  for (int g = 0; g < 4; g++) { LvoleTamper tr; tr.xprime_g = g; trial("x'", {}, tr, ab, good, 310 + g); }
  CHECK(ab == 4); printf("[tamper] R: wrong x' in a group: %d/4 aborted\n", ab);
  ab = good = 0;
  for (int k = 0; k < 16; k++) { LvoleTamper tr; tr.kos_byte = 1000 + 997 * k; trial("kos", {}, tr, ab, good, 320 + k); }
  CHECK(ab > 0 && ab + good == 16);
  printf("[tamper] R: one bit of the IKNP matrix flipped: %d/16 aborted (KOS), %d/16 unaffected (key bit 0)\n", ab, good);
  ab = good = by_r = 0;
  for (int k = 0; k < 24; k++) {
    LvoleTamper ts; ts.ggm_ot = (long)G[k % 4].ot0 + 5 * k; Run o = run(prm, small, X, 330 + k, ts, {});
    if (o.aborted) { ab++; by_r += o.msg.find("receiver") != std::string::npos && o.reached == 4; } else if (correct(prm, o, X)) good++; else { printf("FAIL ggm: passed with wrong correlations\n"); fails++; }
  }
  CHECK(ab > 0 && good > 0 && ab + good == 24 && by_r == ab);
  printf("[tamper] S: one masked level sum changed: %d/24 aborted by the receiver's check, %d/24 unaffected (the receiver took the other one)\n", ab, good);
  ab = good = by_r = 0;
  for (int k = 0; k < 24; k++) {  // the sender skips its own (COPEe) check: the receiver's check still catches its deviations
    LvoleTamper ts; ts.ggm_ot = (long)G[k % 4].ot0 + 5 * k + 1; ts.skip_check = true;
    Run o = run(prm, small, X, 400 + k, ts, {});
    if (o.aborted) { ab++; if (o.msg.find("receiver") != std::string::npos) by_r++; } else if (correct(prm, o, X)) good++; else { printf("FAIL skip: passed with wrong correlations\n"); fails++; }
  }
  CHECK(ab > 0 && good > 0 && ab + good == 24 && by_r == ab);
  printf("[tamper] S changes a level sum and skips its own check: %d/24 aborted by the receiver, %d/24 unaffected\n", ab, good);
  ab = good = early = 0;
  for (int k = 0; k < 24; k++) {  // l = k mod (t + 2) covers the noise values and both check masks
    LvoleTamper tr; tr.copee_u = (long)(k * 41) * (small.t + 2) + (k % (small.t + 2)); Run o = run(prm, small, X, 360 + k, {}, tr);
    if (o.aborted) { ab++; early += o.msg == "sender: COPEe check failed" && o.reached == 3; } else if (correct(prm, o, X)) good++; else { printf("FAIL copee: passed with wrong correlations\n"); fails++; }
  }
  CHECK(ab > 0 && good > 0 && ab + good == 24 && early == ab);
  printf("[tamper] R: one COPEe correction changed: %d/24 aborted by the sender's COPEe check before V5 (key bit 1), %d/24 unaffected (key bit 0)\n", ab, good);
  ab = good = early = 0;
  for (int g = 0; g < 4; g++) {
    LvoleTamper tr; tr.copee_chk_g = g; Run o = run(prm, small, X, 380 + g, {}, tr);
    if (o.aborted) { ab++; early += o.msg == "sender: COPEe check failed" && o.reached == 3; } else good++;
  }
  CHECK(ab == 4 && early == 4); printf("[tamper] R: wrong COPEe check value in a group: %d/4 aborted by the sender before V5\n", ab);
  printf(fails ? "%d FAILURES\n" : "all VOLE tests passed (0 failures)\n", fails);
  return fails != 0;
}
