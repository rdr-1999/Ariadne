// Ariadne (Section 7, Figures 6-7): the sender and the receiver, message by message, with the
// message formats of the reference model (tools/ref/mfpsi_ref.py, spec v1.1). F_bVOLE is an input
// here (src/vole.h realizes it). Heavy loops run on `threads` threads.
#pragma once
#include <algorithm>
#include <functional>
#include <map>
#include <set>
#include <unordered_map>
#include "params.h"
#include "util.h"
#include "batch.h"

namespace ari {
// ---------------------------------------------------------------- F_bVOLE values
// Receiver inputs X and MACs M = K + Delta_t X, row-major over instances e (real i < N, sacrificed
// N + s, mask N + lam_link) and positions t.
struct VoleS { std::vector<Fpp> Delta, K; };
struct VoleR { std::vector<Fpp> X, M; };
// Delta_t = 2^{e_t} Delta_g for the key group g of t (Params::w)
inline std::vector<Fpp> group_deltas(const Params& prm, const std::vector<Fpp>& Dg) {
  std::vector<Fpp> D(prm.n_pos);
  for (int t = 0; t < prm.n_pos; t++) { D[t] = Dg[prm.group_of(t)]; for (int e = 0; e < prm.expo_of(t); e++) dbl(D[t], D[t]); }
  return D;
}
inline void vole_dealer(const Params& prm, const std::vector<Fpp>& X, Prg& rng, VoleS& S, VoleR& R) {
  std::vector<Fpp> Dg(prm.n_groups());
  for (auto& d : Dg) d = rng.field<ModPP>(true);
  S.Delta = group_deltas(prm, Dg);
  size_t n = (size_t)prm.n_inst * prm.n_pos;
  S.K.resize(n); R.X = X; R.M.resize(n);
  for (size_t e = 0; e < n; e++) {
    S.K[e] = rng.field<ModPP>();
    Fpp t; mul(t, S.Delta[e % prm.n_pos], X[e]); add(R.M[e], S.K[e], t);
  }
}

// ---------------------------------------------------------------- hashing helpers
inline Bytes sid_of(const Params& prm, const uint8_t* nonce_R, const uint8_t* nonce_S) {
  Bytes in = prm.enc(); in.insert(in.end(), nonce_R, nonce_R + 16); in.insert(in.end(), nonce_S, nonce_S + 16);
  return H("sid", in, 32);
}
inline Fpp bit_challenge(const Bytes& sid, const uint8_t* seed, int t) {
  Hasher h("bitchk"); h.put(sid.data(), 32); h.put(seed, 16); h.put_be((uint64_t)t, 2); return hash_to_field<ModPP>(h);
}
ARI_INLINE Sc sc_from_bytes16(const uint8_t* b) { Sc s = {{0, 0, 0, 0}}; for (int i = 0; i < 16; i++) s.l[(15 - i) / 8] |= (uint64_t)b[i] << (8 * ((15 - i) % 8)); return s; }
// a batching coefficient of the link and tree statements: 18 big-endian bytes, uniform in [0, 2^144), so that
// the 3n statements of a session fail together with probability at most 3n 2^-144 per oracle answer
constexpr int COEF_BYTES = 18;
inline Sc sc_coef(const uint8_t* b) { Sc s = {{0, 0, 0, 0}}; for (int i = 0; i < COEF_BYTES; i++) s.l[(COEF_BYTES - 1 - i) / 8] |= (uint64_t)b[i] << (8 * ((COEF_BYTES - 1 - i) % 8)); return s; }
inline Fp fp_of_sc(const Sc& s) { Fp r; from_canon(r, s.l); return r; }  // s < 2^255 may exceed p only for 16-byte inputs, never here

// ---------------------------------------------------------------- Sigma statements (link and tree)
struct Eq { std::vector<std::pair<Aff, int>> bases; Aff pub; };  // prod base^(w[idx]) = pub
struct Stmt { std::vector<Eq> eqs; int nw; };

// The canonical statement list of the reference model's link_statements(); tree(j,k,l,x) returns
// E[l][x] of segment k in dimension j (l = 0: g, l = 1: D_{t1,x}).
inline std::vector<Stmt> link_statements(const Params& prm, const std::vector<Aff>& A0, const std::vector<Aff>& A1,
                                         const std::vector<uint8_t>& xs, const std::vector<Fpp>& Ms, const std::vector<Aff>& D,
                                         const std::function<const Aff&(int, int, int, uint32_t)>& tree,
                                         const Bytes& sid, const Bytes& T2, const uint8_t* m3hash, int threads, std::vector<Sc>* glink_out) {
  const int lam = prm.lam_link, n = prm.n_pos;
  std::vector<Stmt> st(n + prm.dleq.size());
  Bytes gl((size_t)COEF_BYTES * lam * n);
  { Hasher h("link-coef"); h.put(sid.data(), 32); h.put(T2.data(), 32); h.put(m3hash, 32); h.get(gl.data(), gl.size()); }
  std::vector<Sc> glink((size_t)lam * n);
  for (int t = 0; t < n; t++) for (int s = 0; s < lam; s++) glink[(size_t)s * n + t] = sc_coef(&gl[COEF_BYTES * ((size_t)t * lam + s)]);
  const Aff G = g_aff(), Hh = h_aff();
  parallel_for((size_t)n, threads, [&](size_t b, size_t e) {
    for (size_t t = b; t < e; t++) {
      std::vector<Aff> P0, P1; std::vector<Sc> k; Fp gsum; set_zero(gsum);
      for (int s = 0; s < lam; s++) {
        size_t i = (size_t)s * n + t;
        if (xs[i] != 1) continue;
        P0.push_back(A0[i]); P1.push_back(A1[i]); k.push_back(glink[i]);
        Fp tm = theta()(Ms[i]), g = fp_of_sc(glink[i]); mul(tm, tm, g); add(gsum, gsum, tm);
      }
      Aff C1 = msm_aff(P0, k), C2 = msm_aff(P1, k);
      Aff Gs = fb_g().mul_aff(sc_of(gsum));
      Stmt& S = st[t]; S.nw = 2;
      S.eqs = {Eq{{{G, 1}}, C1}, Eq{{{Gs, 0}, {Hh, 1}}, C2}, Eq{{{D[2 * t + 1], 0}}, D[2 * t]}};
    }
  });
  size_t n_gam = 0; for (auto& q : prm.dleq) n_gam += (size_t)1 << q.l;
  Bytes gs(COEF_BYTES * n_gam);
  { Hasher h("dleq-coef"); h.put(sid.data(), 32); h.put(T2.data(), 32); h.put(m3hash, 32); h.get(gs.data(), gs.size()); }
  std::vector<size_t> off(prm.dleq.size()); { size_t gi = 0; for (size_t q = 0; q < prm.dleq.size(); q++) { off[q] = gi; gi += (size_t)1 << prm.dleq[q].l; } }
  parallel_for(prm.dleq.size(), threads, [&](size_t b, size_t e) {
    for (size_t q = b; q < e; q++) {
      const Dleq& dq = prm.dleq[q];
      size_t L = (size_t)1 << dq.l;
      std::vector<Aff> Pp(L), Qq(L); std::vector<Sc> gam(L);
      for (size_t x = 0; x < L; x++) {
        gam[x] = sc_coef(&gs[COEF_BYTES * (off[q] + x)]);
        Pp[x] = tree(dq.j, dq.k, dq.l, (uint32_t)x); Qq[x] = tree(dq.j, dq.k, dq.l + 1, (uint32_t)(2 * x + dq.bb));
      }
      Aff P = msm_aff(Pp, gam), Qp = msm_aff(Qq, gam);
      int t = prm.pos(prm.segs[dq.k].first + dq.l, dq.j);
      Stmt& S = st[n + q]; S.nw = 1;
      S.eqs = {Eq{{{G, 0}}, D[2 * t + dq.bb]}, Eq{{{P, 0}}, Qp}};
    }
  });
  if (glink_out) *glink_out = glink;
  return st;
}
inline Sc fs_challenge(const Bytes& prefix, const std::vector<Aff>& T) {
  Hasher h("fs-link"); h.put(prefix.data(), prefix.size());
  uint8_t e[PT];
  for (auto& a : T) { encode_hash(e, a); h.put(e, PT); }
  return sc_of(hash_to_field<ModP>(h));
}
inline Bytes sigma_prove(const std::vector<Stmt>& st, const std::vector<std::vector<Fp>>& W, const Bytes& prefix, Prg& rng, int threads) {
  std::vector<std::vector<Fp>> K(st.size());
  for (size_t i = 0; i < st.size(); i++) { K[i].resize(W[i].size()); for (auto& k : K[i]) k = rng.field<ModP>(); }
  std::vector<size_t> base(st.size() + 1, 0);
  for (size_t i = 0; i < st.size(); i++) base[i + 1] = base[i] + st[i].eqs.size();
  std::vector<Aff> T(base.back());
  // the commitments: every term of every equation as one flat list of products, 8 per vector
  std::vector<size_t> eo(base.back() + 1, 0);
  for (size_t i = 0; i < st.size(); i++)
    for (size_t q = 0; q < st[i].eqs.size(); q++) eo[base[i] + q + 1] = eo[base[i] + q] + st[i].eqs[q].bases.size();
  const size_t nt = eo.back();
  std::vector<Aff> P(nt); std::vector<Sc> Ks(nt); std::vector<Jac> R(nt);
  parallel_for(st.size(), threads, [&](size_t b, size_t e) {
    for (size_t i = b; i < e; i++)
      for (size_t q = 0; q < st[i].eqs.size(); q++) {
        size_t o = eo[base[i] + q];
        for (auto& bw : st[i].eqs[q].bases) { P[o] = bw.first; Ks[o] = sc_of(K[i][bw.second]); o++; }
      }
  });
  parallel_for((nt + 255) / 256, threads, [&](size_t b, size_t e) {
    for (size_t blk = b; blk < e; blk++) { size_t lo = blk * 256; batch_mul_var(&R[lo], &P[lo], &Ks[lo], std::min<size_t>(256, nt - lo)); }
  });
  std::vector<Jac> S(base.back());
  parallel_for(base.back(), threads, [&](size_t b, size_t e) {
    for (size_t i = b; i < e; i++) { set_inf(S[i]); for (size_t o = eo[i]; o < eo[i + 1]; o++) add(S[i], S[i], R[o]); }
  }, 256);
  parallel_for((base.back() + 1023) / 1024, threads, [&](size_t b, size_t e) {
    for (size_t blk = b; blk < e; blk++) { size_t lo = blk * 1024; batch_to_aff(&T[lo], &S[lo], std::min<size_t>(1024, base.back() - lo)); }
  });
  Sc ch = fs_challenge(prefix, T);
  Fp chf = fp_of_sc(ch);
  Writer w; w.scalar(ch);
  for (size_t i = 0; i < st.size(); i++)
    for (size_t j = 0; j < W[i].size(); j++) { Fp r; mul(r, chf, W[i][j]); add(r, r, K[i][j]); w.scalar(sc_of(r)); }
  return w.b;
}
inline bool sigma_verify(const std::vector<Stmt>& st, const Sc& ch, const std::vector<std::vector<Sc>>& resp, const Bytes& prefix, int threads) {
  std::vector<size_t> base(st.size() + 1, 0);
  for (size_t i = 0; i < st.size(); i++) base[i + 1] = base[i] + st[i].eqs.size();
  std::vector<Aff> T(base.back());
  Fp mch; { Fp c = fp_of_sc(ch); neg(mch, c); }
  Sc mchs = sc_of(mch);
  // every term of every equation as one flat list of variable-base products, 8 per vector
  std::vector<size_t> eo(base.back() + 1, 0);
  for (size_t i = 0; i < st.size(); i++)
    for (size_t q = 0; q < st[i].eqs.size(); q++) eo[base[i] + q + 1] = eo[base[i] + q] + st[i].eqs[q].bases.size() + 1;
  std::vector<Aff> P(eo.back()); std::vector<Sc> K(eo.back()); std::vector<Jac> R(eo.back());
  parallel_for(st.size(), threads, [&](size_t b, size_t e) {
    for (size_t i = b; i < e; i++)
      for (size_t q = 0; q < st[i].eqs.size(); q++) {
        size_t o = eo[base[i] + q];
        for (auto& bw : st[i].eqs[q].bases) { P[o] = bw.first; K[o] = resp[i][bw.second]; o++; }
        P[o] = st[i].eqs[q].pub; K[o] = mchs;
      }
  });
  const size_t nt = eo.back();
  parallel_for((nt + 255) / 256, threads, [&](size_t b, size_t e) {
    for (size_t blk = b; blk < e; blk++) { size_t lo = blk * 256; batch_mul_var(&R[lo], &P[lo], &K[lo], std::min<size_t>(256, nt - lo)); }
  });
  std::vector<Jac> S(base.back());
  parallel_for(base.back(), threads, [&](size_t b, size_t e) {
    for (size_t i = b; i < e; i++) { S[i] = R[eo[i]]; for (size_t o = eo[i] + 1; o < eo[i + 1]; o++) add(S[i], S[i], R[o]); }
  }, 256);
  parallel_for((base.back() + 1023) / 1024, threads, [&](size_t b, size_t e) {
    for (size_t blk = b; blk < e; blk++) { size_t lo = blk * 1024; batch_to_aff(&T[lo], &S[lo], std::min<size_t>(1024, base.back() - lo)); }
  });
  Sc c2 = fs_challenge(prefix, T);
  return memcmp(c2.l, ch.l, 32) == 0;
}

// ---------------------------------------------------------------- the sender
struct SenderTamper {  // deviations for the attack tests (tests/test_protocol.cpp)
  int broken_link_pos = -1;
  std::function<int(int, int)> guess_bits;
  int bad_E[4] = {-1, -1, -1, -1};
  int bad_U[2] = {-1, -1};
  bool bad_fischlin = false, bad_h = false;
  struct Entry { std::vector<int> levels; std::vector<uint64_t> prefs; Pt q; uint32_t o; };
  std::vector<Entry> extra_entries, orphan_entries;
};

struct Sender {
  const Params& prm;
  std::vector<Pt> Q;
  Prg& rng;
  int threads;
  SenderTamper tam;
  std::vector<Fpp> Delta, K;
  Fp z; std::vector<Fp> dd[2], c;
  Bytes sid, seed, m1, T2;
  std::vector<Fp> a; std::vector<Sc> ra; std::vector<Aff> A0, A1;
  std::vector<uint8_t> xs; std::vector<Fpp> Ms;
  std::vector<std::vector<std::vector<std::vector<Fp>>>> ex;  // ex[j][k][l][x]
  std::vector<std::vector<std::vector<std::vector<Aff>>>> E;  // E[j][k][l][x], l >= 2
  std::vector<Aff> D; Aff Zp;
  std::vector<uint8_t> m5_classes_ok;

  // a sender point is (q_1, ..., q_d), or (q_1, ..., q_d, r) with r in R when the radii vary (Params::var)
  Sender(const Params& p, std::vector<Pt> q, Prg& r, int th = 1, SenderTamper t = SenderTamper()) : prm(p), Q(std::move(q)), rng(r), threads(th), tam(std::move(t)) {
    for (auto& x : Q)
      if (x.size() != (size_t)prm.d + (prm.var ? 1 : 0) || (prm.var && !prm.in_R(x[prm.d]))) throw std::invalid_argument("a sender point needs d coordinates, and a radius from R when the radii vary");
  }

  void keygen(const VoleS& v) {  // S6: d_{t,1} = d_{t,0} theta^Delta_t
    Delta = v.Delta; K = v.K;
    z = rng.field<ModP>(true);
    dd[0].resize(prm.n_pos); dd[1].resize(prm.n_pos); c.resize(prm.n_pos);
    for (int t = 0; t < prm.n_pos; t++) {
      dd[0][t] = rng.field<ModP>(true);
      c[t] = theta()(Delta[t]);
      if (t == tam.broken_link_pos) { Fp seven = fe_u64<ModP>(7); mul(c[t], c[t], seven); }
      mul(dd[1][t], dd[0][t], c[t]);
    }
  }
  // the keys after the VOLE's last derandomization (V6, which travels with M2), before msg3
  void set_keys(const VoleS& v) { K = v.K; }
  const Fpp& Kv(long e, int t) const { return K[(size_t)e * prm.n_pos + t]; }

  Bytes msg1(const Bytes& sid_) {  // S7: seed and ElGamal commitments to theta^K of the sacrificed instances
    sid = sid_;
    seed.resize(16); rng.bytes(seed.data(), 16);
    Writer w; w.put(seed.data(), 16);
    if (prm.full) {
      size_t n = (size_t)prm.lam_link * prm.n_pos;
      a.resize(n); ra.resize(n); A0.resize(n); A1.resize(n);
      for (size_t i = 0; i < n; i++) {
        int s = (int)(i / prm.n_pos), t = (int)(i % prm.n_pos);
        a[i] = theta()(Kv(prm.N + s, t));
        if (tam.guess_bits && tam.guess_bits(s, t) == 1) {  // cheater: commit as if the bit were 1
          Fpp kd; add(kd, Kv(prm.N + s, t), Delta[t]);
          Fp ci; inv(ci, c[t]); a[i] = theta()(kd); mul(a[i], a[i], ci);
        }
        ra[i] = sc_of(rng.field<ModP>());
      }
      std::vector<Jac> J0(n), J1(n), Jh(n); std::vector<Sc> as(n);
      for (size_t i = 0; i < n; i++) as[i] = sc_of(a[i]);
      parallel_for((n + 63) / 64, threads, [&](size_t b, size_t e) {  // blocks of 64, 8 per vector
        for (size_t blk = b; blk < e; blk++) {
          size_t lo = blk * 64, cnt = std::min<size_t>(64, n - lo);
          batch_fixed_g(&J0[lo], &ra[lo], cnt); batch_fixed_g(&J1[lo], &as[lo], cnt); batch_fixed_h(&Jh[lo], &ra[lo], cnt);
          for (size_t i = lo; i < lo + cnt; i++) add(J1[i], J1[i], Jh[i]);
        }
      });
      batch_to_aff(A0.data(), J0.data(), n); batch_to_aff(A1.data(), J1.data(), n);
      for (size_t i = 0; i < n; i++) { w.point(A0[i]); w.point(A1[i]); }
    }
    m1 = w.b;
    return m1;
  }

  const Aff& tree_point(int j, int k, int l, uint32_t x) const {
    static const Aff G = g_aff();
    if (l == 0) return G;
    if (l == 1) return D[2 * prm.pos(prm.segs[k].first, j) + x];
    return E[j][k][l][x];
  }
  Fp class_exp(const Class& cl) const { return ex[cl.j][cl.k][prm.segs[cl.k].second][cl.pi]; }

  Bytes msg3(const Bytes& m2) {  // S7 checks on M2, then M3
    Reader rd(m2);
    const long N = prm.N, lam = prm.lam_link, mask = N + lam;
    const int n = prm.n_pos;
    for (int t = 0; t < n; t++) {  // bit check (QuickSilver), real instances
      Fpp U = rd.fpp(), V = rd.fpp();
      Fpp chi = bit_challenge(sid, seed.data(), t), acc, cp; set_zero(acc); set_one(cp);
      for (long i = 0; i < N; i++) {
        mul(cp, cp, chi);
        const Fpp& Ki = Kv(i, t); Fpp s, pr; add(s, Ki, Delta[t]); mul(pr, Ki, s); mul(pr, pr, cp); add(acc, acc, pr);
      }
      add(acc, acc, Kv(mask, t));
      Fpp rhs; mul(rhs, Delta[t], V); sub(rhs, U, rhs);
      if (!eq(acc, rhs)) throw Abort("sender: bit check failed");
    }
    xs.assign((size_t)lam * n, 0); Ms.resize((size_t)lam * n);
    for (long s = 0; s < lam; s++)
      for (int t = 0; t < n; t++) {
        uint8_t x = *rd.take(1); Fpp Mv = rd.fpp();
        Fpp ex_; Fpp xf = fe_u64<ModPP>(x); mul(ex_, Delta[t], xf); add(ex_, ex_, Kv(N + s, t));
        if (x > 1 || !eq(Mv, ex_)) throw Abort("sender: bad sacrificed opening");
        xs[(size_t)s * n + t] = x; Ms[(size_t)s * n + t] = Mv;
      }
    rd.done();
    { Bytes in = sid; in.insert(in.end(), m1.begin(), m1.end()); in.insert(in.end(), m2.begin(), m2.end()); T2 = H("T2", in, 32); }
    Writer w;
    if (prm.full) {
      Zp = fb_g().mul_aff(sc_of(z));
      D.resize(2 * n);
      { std::vector<Jac> J(2 * n); for (int t = 0; t < n; t++) for (int b = 0; b < 2; b++) fb_g().mul(J[2 * t + b], sc_of(dd[b][t])); batch_to_aff(D.data(), J.data(), J.size()); }
      // tree exponents and points
      ex.assign(prm.d, {}); E.assign(prm.d, {});
      Bytes Ebytes;
      for (int j = 0; j < prm.d; j++) {
        ex[j].resize(prm.segs.size()); E[j].resize(prm.segs.size());
        for (size_t k = 0; k < prm.segs.size(); k++) {
          int st = prm.segs[k].first, wd = prm.segs[k].second;
          auto& X = ex[j][k]; X.assign(wd + 1, {}); X[0] = {fe_one<ModP>()};
          for (int l = 0; l < wd; l++) {
            int t = prm.pos(st + l, j);
            X[l + 1].resize((size_t)1 << (l + 1));
            for (size_t x = 0; x < X[l + 1].size(); x++) mul(X[l + 1][x], X[l][x >> 1], dd[x & 1][t]);
          }
          E[j][k].assign(wd + 1, {});
          for (int l = 2; l <= wd; l++) {
            size_t L = (size_t)1 << l;
            std::vector<Jac> J(L);
            parallel_for(L, threads, [&](size_t b, size_t e) { for (size_t x = b; x < e; x++) fb_g().mul(J[x], sc_of(X[l][x])); }, 64);
            E[j][k][l].resize(L); batch_to_aff(E[j][k][l].data(), J.data(), L);
            for (size_t x = 0; x < L; x++) {
              if (tam.bad_E[0] == j && tam.bad_E[1] == (int)k && tam.bad_E[2] == l && tam.bad_E[3] == (int)x) { Jac t; from_aff(t, E[j][k][l][x]); madd(t, t, g_aff()); E[j][k][l][x] = to_aff(t); }
              size_t o = Ebytes.size(); Ebytes.resize(o + PT); encode(&Ebytes[o], E[j][k][l][x]);
            }
          }
        }
      }
      Writer zd; zd.point(Zp); for (int t = 0; t < n; t++) { zd.point(D[2 * t]); zd.point(D[2 * t + 1]); }
      uint8_t m3hash[32];
      { Hasher h("m3"); h.put(zd.b.data(), zd.b.size()); h.put(Ebytes.data(), Ebytes.size()); h.get(m3hash, 32); }
      w.put(zd.b.data(), zd.b.size()); w.put(Ebytes.data(), Ebytes.size());
      Bytes fis = fischlin();
      w.put(fis.data(), fis.size());
      for (long s = 0; s < lam; s++) for (int t = 0; t < n; t++) if (xs[(size_t)s * n + t] == 0) w.scalar(ra[(size_t)s * n + t]);
      Bytes lp = link_proof(m3hash);
      w.put(lp.data(), lp.size());
    }
    // U-values: U[i][node] = g^(z prod_{S(node)} d0 theta^-K)
    const int nn = prm.n_nodes();
    size_t off = w.b.size();
    w.b.resize(off + (size_t)N * nn * PT);
    uint8_t* outU = w.b.data() + off;
    const size_t BLK = 8;
    parallel_for(((size_t)N + BLK - 1) / BLK, threads, [&](size_t b, size_t e) {
      std::vector<Fp> mk(n), eo(nn);
      std::vector<Sc> sc(BLK * nn);
      std::vector<Jac> J(BLK * nn); std::vector<Aff> Af(BLK * nn);
      for (size_t blk = b; blk < e; blk++) {
        size_t i0 = blk * BLK, i1 = std::min((size_t)N, i0 + BLK), cntp = (i1 - i0) * nn;
        for (size_t i = i0; i < i1; i++) {
          for (int t = 0; t < n; t++) { Fp tk = theta().inv_of(Kv((long)i, t)); mul(mk[t], dd[0][t], tk); }
          u_exponents(mk, eo);
          for (int v = 0; v < nn; v++) { Fp x; mul(x, z, eo[v]); sc[(i - i0) * nn + v] = sc_of(x); }
        }
        batch_fixed_g(J.data(), sc.data(), cntp);
        for (size_t i = i0; i < i1; i++) if ((long)i == tam.bad_U[0]) madd(J[(i - i0) * nn + tam.bad_U[1]], J[(i - i0) * nn + tam.bad_U[1]], g_aff());
        batch_to_aff(Af.data(), J.data(), cntp);
        for (size_t q = 0; q < cntp; q++) encode(outU + (i0 * nn + q) * PT, Af[q]);
      }
    });
    if (!prm.full) { Bytes L = table(); w.put(L.data(), L.size()); }
    return w.b;
  }
  // exponents of the U-values of one instance from mk[t] = d0[t] theta^-K[t]
  void u_exponents(const std::vector<Fp>& mk, std::vector<Fp>& eo) const {
    for (int v = 0; v < prm.n_nodes(); v++) {
      const Node& nd = prm.nodes[v];
      Fp e;
      if (prm.full) {
        if (nd.parent == -1) set_one(e); else e = eo[nd.parent];
        int st = prm.segs[nd.ek].first, wd = prm.segs[nd.ek].second;
        for (int l = 0; l < wd; l++) mul(e, e, mk[prm.pos(st + l, nd.ej)]);
      } else {
        set_one(e);
        for (int j = 0; j < prm.d; j++) for (int t0 = 0; t0 < nd.plen[j]; t0++) mul(e, e, mk[prm.pos(t0, j)]);
      }
      eo[v] = e;
    }
  }

  Bytes fischlin() {  // S8(d): straight-line proof of knowledge of z and every d0[t]
    const int n = prm.n_pos, nw = n + 1, R = Params::RHO;
    std::vector<Aff> Ys(nw); Ys[0] = Zp; for (int t = 0; t < n; t++) Ys[1 + t] = D[2 * t];
    std::vector<Sc> ws(nw); ws[0] = sc_of(z); for (int t = 0; t < n; t++) ws[1 + t] = sc_of(dd[0][t]);
    Bytes Yb((size_t)nw * PT); for (int i = 0; i < nw; i++) encode(&Yb[(size_t)i * PT], Ys[i]);
    for (;;) {
      std::vector<Sc> ks((size_t)R * nw);
      for (auto& k : ks) k = sc_of(rng.field<ModP>());
      std::vector<Jac> J(ks.size()); std::vector<Aff> Rs(ks.size());
      parallel_for(ks.size(), threads, [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) fb_g().mul(J[i], ks[i]); }, 16);
      batch_to_aff(Rs.data(), J.data(), J.size());
      Bytes Rb(ks.size() * PT); for (size_t i = 0; i < ks.size(); i++) encode(&Rb[i * PT], Rs[i]);
      uint8_t comdig[32];
      { Hasher h("fis-com"); h.put(sid.data(), 32); h.put(T2.data(), 32); h.put(Yb.data(), Yb.size()); h.put(Rb.data(), Rb.size()); h.get(comdig, 32); }
      std::vector<Bytes> reps(R);
      std::vector<int> found(R, 0);
      parallel_for((size_t)R, threads, [&](size_t b, size_t e) {
        for (size_t rep = b; rep < e; rep++) {
          std::vector<Sc> s(ks.begin() + rep * nw, ks.begin() + (rep + 1) * nw);
          Bytes sb((size_t)nw * 32);
          for (uint32_t chv = 0; chv < (1u << Params::FIS_T); chv++) {
            if (chv) for (int i = 0; i < nw; i++) mod_add4(s[i].l, s[i].l, ws[i].l, k::P);  // s = k + chv w
            for (int i = 0; i < nw; i++) limbs_to_be32(&sb[(size_t)i * 32], s[i].l);
            Hasher h("fis"); h.put(comdig, 32); h.put_u8((uint8_t)rep); h.put_be(chv, 2); h.put(sb.data(), sb.size());
            uint8_t z0; h.get(&z0, 1);
            if (z0 == 0) { Writer w; w.put_be(chv, 2); w.put(sb.data(), sb.size()); reps[rep] = w.b; found[rep] = 1; break; }
          }
        }
      });
      if (std::count(found.begin(), found.end(), 1) != R) continue;
      Bytes proof = Rb;
      for (auto& r : reps) proof.insert(proof.end(), r.begin(), r.end());
      if (tam.bad_fischlin) proof.back() ^= 1;
      return proof;
    }
  }

  Bytes link_proof(const uint8_t* m3hash) {  // S8(e)-(g)
    std::vector<Sc> glink;
    auto tr = [&](int j, int k, int l, uint32_t x) -> const Aff& { return tree_point(j, k, l, x); };
    std::vector<Stmt> st = link_statements(prm, A0, A1, xs, Ms, D, tr, sid, T2, m3hash, threads, &glink);
    std::vector<std::vector<Fp>> W(st.size());
    const int n = prm.n_pos;
    for (int t = 0; t < n; t++) {  // f = d0/d1, rho = sum gamma r over x = 1
      Fp f, d1i; inv(d1i, dd[1][t]); mul(f, dd[0][t], d1i);
      Fp rho; set_zero(rho);
      for (int s = 0; s < prm.lam_link; s++) {
        size_t i = (size_t)s * n + t;
        if (xs[i] != 1) continue;
        Fp g = fp_of_sc(glink[i]), r = fp_of_sc(ra[i]); mul(g, g, r); add(rho, rho, g);
      }
      W[t] = {f, rho};
    }
    for (size_t q = 0; q < prm.dleq.size(); q++) {
      const Dleq& dq = prm.dleq[q];
      int t = prm.pos(prm.segs[dq.k].first + dq.l, dq.j);
      W[n + q] = {dd[dq.bb][t]};
    }
    Bytes prefix = sid; prefix.insert(prefix.end(), T2.begin(), T2.end()); prefix.insert(prefix.end(), m3hash, m3hash + 32);
    return sigma_prove(st, W, prefix, rng, threads);
  }

  Bytes msg5(const Bytes& m4) {  // S10: the edge hash over all classes, then the table
    const size_t nc = prm.classes.size();
    if (m4.size() != nc * PT) throw Abort(m4.size() < nc * PT ? "short message" : "trailing bytes");
    std::vector<Aff> B(nc), Wc(nc);
    std::vector<int> bad(nc, 0);
    parallel_for((nc + 63) / 64, threads, [&](size_t b, size_t e) {
      for (size_t blk = b; blk < e; blk++) {
        size_t c0 = blk * 64, c1 = std::min(nc, c0 + 64);
        if (!batch_decode(&B[c0], &m4[c0 * PT], c1 - c0)) { bad[c0] = 1; continue; }
        std::vector<Sc> ks(c1 - c0); std::vector<Jac> J(c1 - c0);
        for (size_t i = c0; i < c1; i++) ks[i - c0] = sc_of(class_exp(prm.classes[i]));
        batch_mul_var(J.data(), &B[c0], ks.data(), c1 - c0);
        batch_to_aff(&Wc[c0], J.data(), c1 - c0);
      }
    });
    if (std::count(bad.begin(), bad.end(), 1)) throw Abort("bad point encoding");
    Hasher h("edge"); h.put(sid.data(), 32);
    for (size_t i = 0; i < nc; i++) {
      uint8_t buf[7 + 2 * PT]; prm.enc_c(buf, prm.classes[i]); encode(buf + 7, B[i]); encode_hash(buf + 7 + PT, Wc[i]);
      h.put(buf, sizeof buf);
    }
    uint8_t hh[Params::HC]; h.get(hh, Params::HC);
    if (tam.bad_h) hh[0] ^= 1;
    Writer w; w.put(hh, Params::HC);
    Bytes L = table(); w.put(L.data(), L.size());
    return w.b;
  }

  // the PRF exponent of a cell: z prod_j prod_{t0 < u - level_j} d_{t0, bit}
  Fp cell_exp(const int* levels, const uint64_t* prefs) const {
    Fp e = z;
    for (int j = 0; j < prm.d; j++) {
      int plen = prm.u - levels[j];
      for (int t0 = 0; t0 < plen; t0++) mul(e, e, dd[(prefs[j] >> (plen - 1 - t0)) & 1][prm.pos(t0, j)]);
    }
    return e;
  }
  // the PRF exponent of one coordinate's prefix: prod_{t0 < u - level} d_{t0, bit}, with u
  // multiplications whatever the level (the factors past the prefix are one), so that the work of
  // the table does not depend on the levels of the sender's cells
  Fp coord_exp(int j, int level, uint64_t prefix) const {
    Fp e, one; set_one(e); set_one(one);
    const int plen = prm.u - level;
    for (int t0 = 0; t0 < prm.u; t0++) {
      const uint64_t in = (uint64_t)0 - (uint64_t)(t0 < plen);
      Fp f = dd[(prefix >> ((plen - 1 - t0) & 63)) & 1][prm.pos(t0, j)];
      for (int i = 0; i < 4; i++) f.l[i] = (f.l[i] & in) | (one.l[i] & ~in);
      mul(e, e, f);
    }
    return e;
  }
  // the same exponent with u - level multiplications (the earlier table build)
  Fp coord_exp_var(int j, int level, uint64_t prefix) const {
    Fp e; set_one(e);
    int plen = prm.u - level;
    for (int t0 = 0; t0 < plen; t0++) mul(e, e, dd[(prefix >> (plen - 1 - t0)) & 1][prm.pos(t0, j)]);
    return e;
  }
  // The earlier table build (Params::table_fixed off): the same table, with one exponentiation per
  // distinct cell and one hash per entry, so that its duration depends on the sender's points.
  // Its cover exponents use coord_exp_var, the version whose work follows the levels.
  Bytes table_fast() {
    const int d = prm.d; const size_t EL = Params::TAU + prm.pl(), PL = prm.enc_P_len();
    const size_t RL = PL + (size_t)prm.pl();  // record: enc_P || enc_q || radius
    std::vector<size_t> off(Q.size() + 1, 0);
    for (size_t qi = 0; qi < Q.size(); qi++) {
      auto cv = prm.covers(Q[qi].data(), prm.radius_of(Q[qi])); size_t c = 1; for (auto& x : cv) c *= x.size(); off[qi + 1] = off[qi] + c;
    }
    std::vector<uint8_t> rec(off.back() * RL); std::vector<Fp> rexp(off.back());
    parallel_for(Q.size(), threads, [&](size_t b, size_t e) {
      std::vector<uint8_t> qe(prm.pl());
      for (size_t qi = b; qi < e; qi++) {
        auto cv = prm.covers(Q[qi].data(), prm.radius_of(Q[qi]));
        std::vector<std::vector<Fp>> ce(d);
        for (int j = 0; j < d; j++) for (auto& c : cv[j]) ce[j].push_back(coord_exp_var(j, c.level, c.prefix));
        prm.enc_payload(qe.data(), Q[qi].data(), prm.radius_of(Q[qi]));
        std::vector<size_t> ix(d, 0);
        for (size_t r = off[qi];; r++) {
          int lv[8]; uint64_t pf[8]; Fp ex_ = z;
          for (int j = 0; j < d; j++) { lv[j] = cv[j][ix[j]].level; pf[j] = cv[j][ix[j]].prefix; mul(ex_, ex_, ce[j][ix[j]]); }
          prm.enc_P(&rec[r * RL], lv, pf); memcpy(&rec[r * RL + PL], qe.data(), prm.pl()); rexp[r] = ex_;
          int j = d - 1;
          while (j >= 0 && ++ix[j] == cv[j].size()) { ix[j] = 0; j--; }
          if (j < 0) break;
        }
      }
    }, 64);
    // cheating senders (tests only): extra points chained after a cell's honest ones, or at a given index
    struct Extra { std::vector<uint8_t> key, qenc; Fp e; uint32_t o; bool chained; };
    std::vector<Extra> extras;
    for (int pass = 0; pass < 2; pass++)
      for (auto& x : pass ? tam.orphan_entries : tam.extra_entries) {
        Extra ex; ex.key.resize(PL); prm.enc_P(ex.key.data(), x.levels.data(), x.prefs.data());
        ex.qenc.resize(prm.pl()); prm.enc_payload(ex.qenc.data(), x.q.data(), prm.radius_of(x.q));
        ex.e = cell_exp(x.levels.data(), x.prefs.data()); ex.o = x.o; ex.chained = pass == 0;
        extras.push_back(ex);
      }
    const size_t np = rexp.size();
    std::vector<uint32_t> ord(np);
    for (size_t i = 0; i < np; i++) ord[i] = (uint32_t)i;
    parallel_sort(ord, [&](uint32_t a, uint32_t b) { return memcmp(&rec[(size_t)a * RL], &rec[(size_t)b * RL], RL) < 0; }, threads);
    // runs of equal cells
    std::vector<uint32_t> run_start, occ(np);
    for (size_t k = 0; k < np; k++) {
      if (k == 0 || memcmp(&rec[(size_t)ord[k] * RL], &rec[(size_t)ord[k - 1] * RL], PL) != 0) run_start.push_back((uint32_t)k);
      occ[k] = (uint32_t)(k - run_start.back() + 1);
    }
    const size_t ncell = run_start.size(), nx = extras.size();
    // PRF values: one fixed-base exponentiation per distinct cell (and per extra entry)
    std::vector<uint8_t> Fenc((ncell + nx) * PT);
    std::vector<Sc> sc(ncell + nx);
    for (size_t c = 0; c < ncell; c++) sc[c] = sc_of(rexp[ord[run_start[c]]]);
    for (size_t x = 0; x < nx; x++) sc[ncell + x] = sc_of(extras[x].e);
    parallel_for((ncell + nx + 63) / 64, threads, [&](size_t b, size_t e) {
      std::vector<Jac> J(64); std::vector<Aff> A(64);
      for (size_t blk = b; blk < e; blk++) {
        size_t c0 = blk * 64, m = std::min<size_t>(64, ncell + nx - c0);
        batch_fixed_g(J.data(), &sc[c0], m); batch_to_aff(A.data(), J.data(), m);
        for (size_t i = 0; i < m; i++) encode(&Fenc[(c0 + i) * PT], A[i]);
      }
    });
    std::vector<uint32_t> cell_of(np);
    for (size_t c = 0; c < ncell; c++) { size_t end = c + 1 < ncell ? run_start[c + 1] : np; for (size_t k = run_start[c]; k < end; k++) cell_of[k] = (uint32_t)c; }
    // occurrence indices of the extras
    std::vector<uint32_t> xo(nx);
    { std::map<std::string, uint32_t> chained_next;
      for (size_t x = 0; x < nx; x++) {
        if (!extras[x].chained) { xo[x] = extras[x].o; continue; }
        std::string k((const char*)extras[x].key.data(), PL);
        auto it = chained_next.find(k);
        if (it == chained_next.end()) {  // honest occurrences of this cell
          uint32_t n0 = 0;
          for (size_t c = 0; c < ncell; c++) if (memcmp(&rec[(size_t)ord[run_start[c]] * RL], extras[x].key.data(), PL) == 0) { n0 = (uint32_t)((c + 1 < ncell ? run_start[c + 1] : np) - run_start[c]); break; }
          it = chained_next.emplace(k, n0).first;
        }
        xo[x] = ++it->second;
      } }
    const size_t total = np + nx;
    if ((long)np > prm.M_prime) throw std::logic_error("table overflow");
    const size_t ntab = std::max<size_t>((size_t)prm.M_prime, total);
    Bytes L(ntab * EL);
    // entries: (tag, pad) = H("tab", sid || enc_P || enc(F) || o), 8 hashes per vector
    Bytes pre = {'M', 'F', 'P', 'S', 'I', '/', 'v', '1', 3, 't', 'a', 'b'}; pre.insert(pre.end(), sid.begin(), sid.end());
    const size_t IL = pre.size() + PL + PT + 4;
    auto input = [&](uint8_t* buf, const uint8_t* keyp, const uint8_t* fenc, uint32_t o) {
      memcpy(buf, pre.data(), pre.size()); memcpy(buf + pre.size(), keyp, PL); memcpy(buf + pre.size() + PL, fenc, PT);
      uint8_t* ob = buf + pre.size() + PL + PT; ob[0] = (uint8_t)(o >> 24); ob[1] = (uint8_t)(o >> 16); ob[2] = (uint8_t)(o >> 8); ob[3] = (uint8_t)o;
    };
    parallel_for((total + 7) / 8, threads, [&](size_t b, size_t e) {
      uint8_t ibuf[8][160], obuf[8][136]; const uint8_t* in[8]; uint8_t* out[8]; size_t len[8];
      for (int l = 0; l < 8; l++) { in[l] = ibuf[l]; out[l] = obuf[l]; len[l] = IL; }
      for (size_t g = b; g < e; g++) {
        const uint8_t* qenc[8];
        for (int l = 0; l < 8; l++) {
          size_t k = std::min(g * 8 + l, total - 1);
          if (k < np) { input(ibuf[l], &rec[(size_t)ord[k] * RL], &Fenc[(size_t)cell_of[k] * PT], occ[k]); qenc[l] = &rec[(size_t)ord[k] * RL + PL]; }
          else { size_t x = k - np; input(ibuf[l], extras[x].key.data(), &Fenc[(ncell + x) * PT], xo[x]); qenc[l] = extras[x].qenc.data(); }
        }
#ifdef ARI_KECCAK8
        shake256_x8(out, EL, in, len);
#else
        for (int l = 0; l < 8; l++) { Shake256 s; s.put(in[l], IL); s.get(out[l], EL); }
#endif
        for (int l = 0; l < 8 && g * 8 + l < total; l++) {
          uint8_t* ent = &L[(g * 8 + l) * EL];
          memcpy(ent, obuf[l], Params::TAU);
          for (int i = 0; i < prm.pl(); i++) ent[Params::TAU + i] = qenc[l][i] ^ obuf[l][Params::TAU + i];
        }
      }
    });
    rng.bytes(&L[total * EL], (ntab - total) * EL);
    std::vector<uint32_t> o2(ntab);
    for (size_t i = 0; i < ntab; i++) o2[i] = (uint32_t)i;
    parallel_sort(o2, [&](uint32_t a, uint32_t b) { return memcmp(&L[(size_t)a * EL], &L[(size_t)b * EL], EL) < 0; }, threads);
    Bytes S(ntab * EL);
    parallel_for(ntab, threads, [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) memcpy(&S[i * EL], &L[(size_t)o2[i] * EL], EL); }, 4096);
    return S;
  }

  // S10: one entry per (point, cell of its cover), padded to M' and sorted. Occurrence indices
  // follow the order of the points' encodings within each cell (spec v1.1). The work does not
  // depend on the sender's points: each point fills f_max^d slots, its cover padded with dummy
  // cells in every dimension, and every slot costs the same field multiplications, one fixed-base
  // exponentiation and one hash, also when its cell repeats another's. Dummy cells have random
  // prefixes and dummy records random keys, and the slots are shuffled before they are sorted, so
  // that dummy slots also access memory like real ones. Slots with a dummy cell become the random
  // padding; their records sort after every real one (enc_P starts with a level below 64), so the
  // real entries and their occurrence indices are unchanged.
  Bytes table() {
    if (!prm.table_fixed) return table_fast();
    const int d = prm.d, fm = prm.f_max; const size_t EL = Params::TAU + prm.pl(), PL = prm.enc_P_len();
    const size_t RL = PL + (size_t)prm.pl();  // record: enc_P || enc_q || radius
    size_t F = 1; for (int j = 0; j < d; j++) F *= (size_t)fm;
    const size_t NQ = std::max(Q.size(), (size_t)prm.M), NS = NQ * F;  // slots: M' for at most M points
    std::vector<uint8_t> rec(NS * RL), isreal(NS); std::vector<Fp> rexp(NS);
    const uint64_t sd0 = rng.u64(), sd1 = rng.u64();  // for the dummy cells and keys
    auto mix = [](uint64_t x) {                         // splitmix64
      x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31);
    };
    parallel_for(NQ, threads, [&](size_t b, size_t e) {
      std::vector<uint8_t> qe(prm.pl()), rl((size_t)d * fm);
      std::vector<Fp> ce((size_t)d * fm); std::vector<int> lvv((size_t)d * fm); std::vector<uint64_t> pfv((size_t)d * fm);
      for (size_t qi = b; qi < e; qi++) {
        // a sender with fewer than M points (tests only) fills the slots of the missing ones with dummies;
        // every point fills f_max^d slots, f_max being the largest cover over all allowed radii
        auto cv = qi < Q.size() ? prm.covers(Q[qi].data(), prm.radius_of(Q[qi])) : std::vector<std::vector<Cell>>(d);
        for (int j = 0; j < d; j++) {
          if ((int)cv[j].size() > fm) throw std::logic_error("cover larger than f_max");
          for (int t = 0; t < fm; t++) {  // the cells of the cover, then dummy cells
            const bool r = t < (int)cv[j].size();
            const size_t at = (size_t)j * fm + t;
            lvv[at] = r ? cv[j][t].level : 0; rl[at] = r;
            pfv[at] = r ? cv[j][t].prefix : mix(sd0 ^ ((qi * d + j) * fm + t)) & prm.umax();
            ce[at] = coord_exp(j, lvv[at], pfv[at]);
          }
        }
        if (qi < Q.size()) prm.enc_payload(qe.data(), Q[qi].data(), prm.radius_of(Q[qi])); else std::fill(qe.begin(), qe.end(), 0);
        for (size_t r = 0; r < F; r++) {
          const size_t slot = qi * F + r; size_t v = r;
          int lv[8]; uint64_t pf[8]; Fp ex_ = z; uint8_t real = 1;
          for (int j = d - 1; j >= 0; j--) {
            const size_t at = (size_t)j * fm + v % fm; v /= fm;
            lv[j] = lvv[at]; pf[j] = pfv[at]; real &= rl[at]; mul(ex_, ex_, ce[at]);
          }
          uint8_t* rp = &rec[slot * RL];
          if (real) { prm.enc_P(rp, lv, pf); memcpy(rp + PL, qe.data(), prm.pl()); }
          else {  // 0xFF, then random bytes within the cell's encoding
            memset(rp, 0, RL); rp[0] = 0xFF;
            const uint64_t k = mix(sd1 ^ slot); const size_t nb = std::min<size_t>(8, PL - 1);
            for (size_t i = 1; i <= nb; i++) rp[i] = (uint8_t)(k >> (8 * (i - 1)));
          }
          rexp[slot] = ex_; isreal[slot] = real;
        }
      }
    }, 64);
    // cheating senders (tests only): extra points chained after a cell's honest ones, or at a given index
    struct Extra { std::vector<uint8_t> key, qenc; Fp e; uint32_t o; bool chained; };
    std::vector<Extra> extras;
    for (int pass = 0; pass < 2; pass++)
      for (auto& x : pass ? tam.orphan_entries : tam.extra_entries) {
        Extra ex; ex.key.resize(PL); prm.enc_P(ex.key.data(), x.levels.data(), x.prefs.data());
        ex.qenc.resize(prm.pl()); prm.enc_payload(ex.qenc.data(), x.q.data(), prm.radius_of(x.q));
        ex.e = cell_exp(x.levels.data(), x.prefs.data()); ex.o = x.o; ex.chained = pass == 0;
        extras.push_back(ex);
      }
    std::vector<uint32_t> ord(NS);
    for (size_t i = 0; i < NS; i++) ord[i] = (uint32_t)i;
    for (size_t i = NS; i > 1; i--) std::swap(ord[i - 1], ord[rng.u64() % i]);  // a random order to sort from
    parallel_sort(ord, [&](uint32_t a, uint32_t b) { return memcmp(&rec[(size_t)a * RL], &rec[(size_t)b * RL], RL) < 0; }, threads);
    // occurrence indices: runs of equal cells (no run mixes real and dummy records)
    std::vector<uint32_t> occ(NS); size_t nreal = 0;
    for (size_t k = 0, rs = 0; k < NS; k++) {
      if (k == 0 || memcmp(&rec[(size_t)ord[k] * RL], &rec[(size_t)ord[k - 1] * RL], PL) != 0) rs = k;
      occ[k] = (uint32_t)(k - rs + 1); nreal += isreal[ord[k]];
    }
    const size_t nx = extras.size(), NT = NS + nx;
    // PRF values: one fixed-base exponentiation per slot (and per extra entry)
    std::vector<Sc> sc(NT);
    for (size_t k = 0; k < NS; k++) sc[k] = sc_of(rexp[ord[k]]);
    for (size_t x = 0; x < nx; x++) sc[NS + x] = sc_of(extras[x].e);
    std::vector<Fp>().swap(rexp);
    std::vector<uint8_t> Fenc(NT * PT);
    parallel_for((NT + 63) / 64, threads, [&](size_t b, size_t e) {
      std::vector<Jac> J(64); std::vector<Aff> A(64);
      for (size_t blk = b; blk < e; blk++) {
        size_t c0 = blk * 64, m = std::min<size_t>(64, NT - c0);
        batch_fixed_g(J.data(), &sc[c0], m); batch_to_aff(A.data(), J.data(), m);
        for (size_t i = 0; i < m; i++) encode(&Fenc[(c0 + i) * PT], A[i]);
      }
    });
    std::vector<Sc>().swap(sc);
    // occurrence indices of the extras
    std::vector<uint32_t> xo(nx);
    { std::map<std::string, uint32_t> chained_next;
      for (size_t x = 0; x < nx; x++) {
        if (!extras[x].chained) { xo[x] = extras[x].o; continue; }
        std::string k((const char*)extras[x].key.data(), PL);
        auto it = chained_next.find(k);
        if (it == chained_next.end()) {  // honest occurrences of this cell
          uint32_t n0 = 0;
          for (size_t i = 0; i < NS; i++) if (isreal[ord[i]] && memcmp(&rec[(size_t)ord[i] * RL], extras[x].key.data(), PL) == 0) n0++;
          it = chained_next.emplace(k, n0).first;
        }
        xo[x] = ++it->second;
      } }
    const size_t total = nreal + nx;
    if ((long)nreal > prm.M_prime) throw std::logic_error("table overflow");
    const size_t ntab = std::max<size_t>((size_t)prm.M_prime, total);
    // entries: (tag, pad) = H("tab", sid || enc_P || enc(F) || o), 8 hashes per vector, for every
    // slot; the slots of dummy cells are then overwritten with random padding drawn for every slot
    Bytes Lf(std::max(ntab, NT) * EL);
    Bytes pre = {'M', 'F', 'P', 'S', 'I', '/', 'v', '1', 3, 't', 'a', 'b'}; pre.insert(pre.end(), sid.begin(), sid.end());
    const size_t IL = pre.size() + PL + PT + 4;
    auto input = [&](uint8_t* buf, const uint8_t* keyp, const uint8_t* fenc, uint32_t o) {
      memcpy(buf, pre.data(), pre.size()); memcpy(buf + pre.size(), keyp, PL); memcpy(buf + pre.size() + PL, fenc, PT);
      uint8_t* ob = buf + pre.size() + PL + PT; ob[0] = (uint8_t)(o >> 24); ob[1] = (uint8_t)(o >> 16); ob[2] = (uint8_t)(o >> 8); ob[3] = (uint8_t)o;
    };
    parallel_for((NT + 7) / 8, threads, [&](size_t b, size_t e) {
      uint8_t ibuf[8][160], obuf[8][136]; const uint8_t* in[8]; uint8_t* out[8]; size_t len[8];
      for (int l = 0; l < 8; l++) { in[l] = ibuf[l]; out[l] = obuf[l]; len[l] = IL; }
      for (size_t g = b; g < e; g++) {
        const uint8_t* qenc[8];
        for (int l = 0; l < 8; l++) {
          size_t k = std::min(g * 8 + l, NT - 1);
          if (k < NS) { input(ibuf[l], &rec[(size_t)ord[k] * RL], &Fenc[k * PT], occ[k]); qenc[l] = &rec[(size_t)ord[k] * RL + PL]; }
          else { size_t x = k - NS; input(ibuf[l], extras[x].key.data(), &Fenc[k * PT], xo[x]); qenc[l] = extras[x].qenc.data(); }
        }
#ifdef ARI_KECCAK8
        shake256_x8(out, EL, in, len);
#else
        for (int l = 0; l < 8; l++) { Shake256 s; s.put(in[l], IL); s.get(out[l], EL); }
#endif
        for (int l = 0; l < 8 && g * 8 + l < NT; l++) {
          uint8_t* ent = &Lf[(g * 8 + l) * EL];
          memcpy(ent, obuf[l], Params::TAU);
          for (int i = 0; i < prm.pl(); i++) ent[Params::TAU + i] = qenc[l][i] ^ obuf[l][Params::TAU + i];
        }
      }
    });
    std::vector<uint8_t>().swap(Fenc); std::vector<uint8_t>().swap(rec);
    Bytes pad(std::max(ntab, NS) * EL); rng.bytes(pad.data(), pad.size());
    Bytes L(ntab * EL);
    for (size_t k = 0; k < ntab; k++) {  // real entries sort first: slots [0, nreal)
      const bool r = k < NS && isreal[ord[k]];
      memcpy(&L[k * EL], r ? &Lf[k * EL] : &pad[k * EL], EL);
    }
    for (size_t x = 0; x < nx; x++) memcpy(&L[(nreal + x) * EL], &Lf[(NS + x) * EL], EL);  // tests only: in place of padding
    Bytes().swap(Lf); Bytes().swap(pad);
    std::vector<uint32_t> o2(ntab);
    for (size_t i = 0; i < ntab; i++) o2[i] = (uint32_t)i;
    parallel_sort(o2, [&](uint32_t a, uint32_t b) { return memcmp(&L[(size_t)a * EL], &L[(size_t)b * EL], EL) < 0; }, threads);
    Bytes S(ntab * EL);
    parallel_for(ntab, threads, [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) memcpy(&S[i * EL], &L[(size_t)o2[i] * EL], EL); }, 4096);
    return S;
  }
};

// ---------------------------------------------------------------- the receiver
struct ReceiverTamper { long nonbit_i = -1; int nonbit_t = -1; long lie_s = -1; int lie_t = -1; };

struct Receiver {
  const Params& prm;
  std::vector<Pt> W;
  Prg& rng;
  int threads;
  ReceiverTamper tam;
  std::vector<Fpp> X, Mv;
  Bytes sid, seed, m1, m2, T2;
  std::vector<Aff> A0, A1;
  std::vector<uint8_t> xs; std::vector<Fpp> Ms;
  Aff Z; std::vector<Aff> D;
  std::vector<std::vector<std::vector<std::vector<Aff>>>> E;
  std::vector<Aff> Y;  // Y[i * n_nodes + node]
  std::vector<Aff> Bs, Xs;
  Bytes L;  // semi-honest mode: the table arrives in M3
  double t_proofs = 0, t_Y = 0, t_edge = 0;  // wall-clock phases of M4

  Receiver(const Params& p, std::vector<Pt> w, Prg& r, int th = 1, ReceiverTamper t = ReceiverTamper()) : prm(p), W(std::move(w)), rng(r), threads(th), tam(t) {
    if ((long)W.size() != prm.N) throw std::invalid_argument("the receiver needs exactly N points");
  }
  std::vector<Fpp> vole_inputs() {  // S5: point bits, random bits for the sacrificed instances, a random mask
    const int n = prm.n_pos;
    X.assign((size_t)prm.n_inst * n, fe_zero<ModPP>());
    for (long i = 0; i < prm.N; i++)
      for (int j = 0; j < prm.d; j++)
        for (int t0 = 0; t0 < prm.u; t0++) if (prm.bit_of(W[i][j], t0)) set_one(X[(size_t)i * n + prm.pos(t0, j)]);
    for (long s = 0; s < prm.lam_link; s++) for (int t = 0; t < n; t++) if (rng.bit()) set_one(X[(size_t)(prm.N + s) * n + t]);
    for (int t = 0; t < n; t++) X[(size_t)(prm.N + prm.lam_link) * n + t] = rng.field<ModPP>();
    if (tam.nonbit_i >= 0) X[(size_t)tam.nonbit_i * n + tam.nonbit_t] = fe_u64<ModPP>(2);
    return X;
  }
  const Fpp& Mx(long e, int t) const { return Mv[(size_t)e * prm.n_pos + t]; }
  const Fpp& Xx(long e, int t) const { return X[(size_t)e * prm.n_pos + t]; }

  Bytes msg2(const Bytes& sid_, const Bytes& m1_, const std::vector<Fpp>& M) {  // S7
    sid = sid_; m1 = m1_; Mv = M;
    Reader rd(m1);
    const uint8_t* sd = rd.take(16); seed.assign(sd, sd + 16);
    const int n = prm.n_pos; const long N = prm.N, lam = prm.lam_link, mask = N + lam;
    if (prm.full) {
      size_t cnt = (size_t)lam * n;
      if (rd.n - rd.o < cnt * 2 * PT) throw Abort("short message");
      A0.resize(cnt); A1.resize(cnt);
      std::vector<int> bad(cnt, 0);
      const uint8_t* base = rd.take(cnt * 2 * PT);
      parallel_for(cnt, threads, [&](size_t b, size_t e) {
        for (size_t i = b; i < e; i++) if (!decode(A0[i], base + 2 * i * PT) || !decode(A1[i], base + (2 * i + 1) * PT)) bad[i] = 1;
      }, 64);
      if (std::count(bad.begin(), bad.end(), 1)) throw Abort("bad point encoding");
    }
    rd.done();
    Writer w;
    std::vector<Fpp> out(2 * (size_t)n);
    parallel_for((size_t)n, threads, [&](size_t b, size_t e) {
      for (size_t t = b; t < e; t++) {
        Fpp chi = bit_challenge(sid, seed.data(), (int)t), A0s, A1s, cp; set_zero(A0s); set_zero(A1s); set_one(cp);
        Fpp one = fe_one<ModPP>();
        for (long i = 0; i < N; i++) {
          mul(cp, cp, chi);
          const Fpp& Mi = Mx(i, (int)t);
          Fpp tq; sqr(tq, Mi); mul(tq, tq, cp); add(A0s, A0s, tq);
          Fpp f; dbl(f, Xx(i, (int)t)); sub(f, f, one); mul(f, f, Mi); mul(f, f, cp); add(A1s, A1s, f);
        }
        add(out[2 * t], A0s, Mx(mask, (int)t)); add(out[2 * t + 1], A1s, Xx(mask, (int)t));
      }
    });
    for (auto& v : out) w.field(v);
    xs.assign((size_t)lam * n, 0); Ms.resize((size_t)lam * n);
    for (long s = 0; s < lam; s++)
      for (int t = 0; t < n; t++) {
        uint8_t x = is_one(Xx(N + s, t)) ? 1 : 0;
        if (s == tam.lie_s && t == tam.lie_t) x ^= 1;
        xs[(size_t)s * n + t] = x; Ms[(size_t)s * n + t] = Mx(N + s, t);
        w.put_u8(x); w.field(Ms[(size_t)s * n + t]);
      }
    m2 = w.b;
    return m2;
  }

  const Aff& tree_point(int j, int k, int l, uint32_t x) const {
    static const Aff G = g_aff();
    if (l == 0) return G;
    if (l == 1) return D[2 * prm.pos(prm.segs[k].first, j) + x];
    return E[j][k][l][x];
  }

  Bytes msg4(const Bytes& m3) {  // S9
    Timer tph;
    { Bytes in = sid; in.insert(in.end(), m1.begin(), m1.end()); in.insert(in.end(), m2.begin(), m2.end()); T2 = H("T2", in, 32); }
    Reader rd(m3);
    const int n = prm.n_pos;
    if (prm.full) {
      size_t st0 = rd.o;
      Z = rd.point();
      D.resize(2 * n); for (auto& p : D) p = rd.point();
      E.assign(prm.d, {});
      for (int j = 0; j < prm.d; j++) {
        E[j].resize(prm.segs.size());
        for (size_t k = 0; k < prm.segs.size(); k++) {
          int wd = prm.segs[k].second;
          E[j][k].assign(wd + 1, {});
          for (int l = 2; l <= wd; l++) {
            size_t L_ = (size_t)1 << l;
            E[j][k][l].resize(L_);
            const uint8_t* base = rd.take(L_ * PT);
            const size_t nb = (L_ + 63) / 64;
            std::vector<int> bad(nb, 0);
            parallel_for(nb, threads, [&](size_t b, size_t e) {
              for (size_t q = b; q < e; q++) { size_t lo = q * 64, cnt = std::min<size_t>(64, L_ - lo); if (!batch_decode(&E[j][k][l][lo], base + lo * PT, cnt)) bad[q] = 1; }
            });
            if (std::count(bad.begin(), bad.end(), 1)) throw Abort("bad point encoding");
          }
        }
      }
      uint8_t m3hash[32];
      { Hasher h("m3"); h.put(m3.data() + st0, rd.o - st0); h.get(m3hash, 32); }
      verify_fischlin(rd);
      std::vector<size_t> opened; std::vector<Sc> rs;
      for (long s = 0; s < prm.lam_link; s++)
        for (int t = 0; t < n; t++) { size_t i = (size_t)s * n + t; if (xs[i] == 0) { opened.push_back(i); rs.push_back(rd.scalar()); } }
      std::vector<int> badop(opened.size(), 0);
      parallel_for((opened.size() + 63) / 64, threads, [&](size_t b, size_t e) {  // blocks of 64, 8 per vector
        Jac J0[64], J1[64], Jh[64]; Aff P0[64], P1[64]; Sc ms[64];
        for (size_t blk = b; blk < e; blk++) {
          size_t lo = blk * 64, cnt = std::min<size_t>(64, opened.size() - lo);
          for (size_t q = 0; q < cnt; q++) ms[q] = sc_of(theta()(Ms[opened[lo + q]]));
          batch_fixed_g(J0, &rs[lo], cnt); batch_fixed_g(J1, ms, cnt); batch_fixed_h(Jh, &rs[lo], cnt);
          for (size_t q = 0; q < cnt; q++) add(J1[q], J1[q], Jh[q]);
          batch_to_aff(P0, J0, cnt); batch_to_aff(P1, J1, cnt);
          for (size_t q = 0; q < cnt; q++) { size_t i = opened[lo + q]; if (!aff_eq(P0[q], A0[i]) || !aff_eq(P1[q], A1[i])) badop[lo + q] = 1; }
        }
      });
      if (std::count(badop.begin(), badop.end(), 1)) throw Abort("receiver: link opening failed");
      auto tr = [&](int j, int k, int l, uint32_t x) -> const Aff& { return tree_point(j, k, l, x); };
      std::vector<Stmt> st = link_statements(prm, A0, A1, xs, Ms, D, tr, sid, T2, m3hash, threads, nullptr);
      Sc ch = rd.scalar();
      std::vector<std::vector<Sc>> resp(st.size());
      for (size_t i = 0; i < st.size(); i++) { resp[i].resize(st[i].nw); for (auto& r : resp[i]) r = rd.scalar(); }
      Bytes prefix = sid; prefix.insert(prefix.end(), T2.begin(), T2.end()); prefix.insert(prefix.end(), m3hash, m3hash + 32);
      if (!sigma_verify(st, ch, resp, prefix, threads)) throw Abort("receiver: link / DLEQ proof failed");
    }
    t_proofs = tph.sec(); tph = Timer();
    // U-values, then Y = U^(prod alpha), alpha = theta^M
    const int nn = prm.n_nodes(); const long N = prm.N;
    const uint8_t* Ub = rd.take((size_t)N * nn * PT);
    Y.resize((size_t)N * nn);
    std::vector<int> bad(N, 0);
    const size_t BLK = 8;  // instances per batch: whole vectors of 8 lanes
    parallel_for(((size_t)N + BLK - 1) / BLK, threads, [&](size_t b, size_t e) {
      std::vector<Fp> al(n), ao(nn); std::vector<Aff> U(BLK * nn); std::vector<Sc> sc(BLK * nn);
      std::vector<Jac> J(BLK * nn);
      for (size_t blk = b; blk < e; blk++) {
        size_t i0 = blk * BLK, i1 = std::min((size_t)N, i0 + BLK), cntp = (i1 - i0) * nn;
        if (!batch_decode(U.data(), Ub + i0 * nn * PT, cntp)) { bad[i0] = 1; continue; }
        for (size_t i = i0; i < i1; i++) {
          for (int t = 0; t < n; t++) al[t] = theta()(Mx((long)i, t));
          for (int v = 0; v < nn; v++) {
            const Node& nd = prm.nodes[v];
            Fp a;
            if (prm.full) {
              if (nd.parent == -1) set_one(a); else a = ao[nd.parent];
              int st = prm.segs[nd.ek].first, wd = prm.segs[nd.ek].second;
              for (int l = 0; l < wd; l++) mul(a, a, al[prm.pos(st + l, nd.ej)]);
            } else {
              set_one(a);
              for (int j = 0; j < prm.d; j++) for (int t0 = 0; t0 < nd.plen[j]; t0++) mul(a, a, al[prm.pos(t0, j)]);
            }
            ao[v] = a; sc[(i - i0) * nn + v] = sc_of(a);
          }
        }
        batch_mul_var(J.data(), U.data(), sc.data(), cntp);
        batch_to_aff(&Y[i0 * nn], J.data(), cntp);
      }
    });
    if (std::count(bad.begin(), bad.end(), 1)) throw Abort("bad point encoding");
    t_Y = tph.sec(); tph = Timer();
    if (!prm.full) {
      size_t EL = Params::TAU + prm.pl();
      const uint8_t* t = rd.take((size_t)prm.M_prime * EL); L.assign(t, t + (size_t)prm.M_prime * EL);
      rd.done();
      return Bytes();
    }
    rd.done();
    Bytes m4 = edge_check();
    t_edge = tph.sec();
    return m4;
  }

  Bytes edge_check() {  // S9: B_c = g^mu prod Yparent^xi, X_c = D_c^mu prod Ychild^xi
    const int nn = prm.n_nodes(); const long N = prm.N; const size_t nc = prm.classes.size();
    // bucket the edges (i, node) by class
    std::vector<uint32_t> cls((size_t)N * nn), cnt(nc + 1, 0);
    for (long i = 0; i < N; i++)
      for (int v = 0; v < nn; v++) {
        const Node& nd = prm.nodes[v];
        uint32_t c = (uint32_t)prm.class_index(nd.ej, nd.ek, prm.seg_pattern(W[i][nd.ej], nd.ek));
        cls[(size_t)i * nn + v] = c; cnt[c + 1]++;
      }
    for (size_t c = 0; c < nc; c++) cnt[c + 1] += cnt[c];
    std::vector<uint32_t> edges((size_t)N * nn), fill(cnt.begin(), cnt.end() - 1);
    for (size_t e = 0; e < edges.size(); e++) edges[fill[cls[e]]++] = (uint32_t)e;
    ecnt = cnt; eedges = edges;
    std::vector<Sc>& xi = exi; xi.resize(edges.size());
    for (auto& x : xi) { x.l[0] = rng.u64(); x.l[1] = rng.u64(); x.l[2] = x.l[3] = 0; }
    std::vector<Sc> mu(nc);
    for (auto& m : mu) m = sc_of(rng.field<ModP>());
    Bs.resize(nc); Xs.resize(nc);
    std::vector<int> redo(nc, 0);
#ifdef ARI_SIMD
    {
      std::vector<Jac> gm(nc), dm(nc); std::vector<Aff> Dc(nc);
      for (size_t c = 0; c < nc; c++) { const Class& cl = prm.classes[c]; Dc[c] = tree_point(cl.j, cl.k, prm.segs[cl.k].second, cl.pi); }
      parallel_for((nc + 63) / 64, threads, [&](size_t b, size_t e) {
        for (size_t blk = b; blk < e; blk++) {
          size_t c0 = blk * 64, c1 = std::min(nc, c0 + 64);
          batch_fixed_g(&gm[c0], &mu[c0], c1 - c0); batch_mul_var(&dm[c0], &Dc[c0], &mu[c0], c1 - c0);
        }
      });
      // jobs of at most CH terms (a class may span several jobs), 8 jobs per vector group. With
      // prm.edge_fixed, every job runs exactly CH terms (lanes beyond a job's length count nothing)
      // and dummy jobs pad the list to floor((E + nc (CH - 1)) / CH), the most that any input can
      // need, so the vector operations do not depend on how the edges spread over the classes.
      const bool fixed = prm.edge_fixed;
      const size_t CH = fixed ? (size_t)std::max(1, prm.edge_ch) : 64;
      struct Job { uint32_t c, start, len; };
      std::vector<Job> jobs;
      for (size_t c = 0; c < nc; c++) {
        uint32_t m = cnt[c + 1] - cnt[c];
        if (!m) continue;
        for (uint32_t s0 = 0; s0 < m; s0 += CH) jobs.push_back({(uint32_t)c, s0, std::min<uint32_t>((uint32_t)CH, m - s0)});
      }
      if (fixed) {
        const size_t jmax = (edges.size() + nc * (CH - 1)) / CH;
        if (jobs.size() > jmax) throw std::logic_error("edge check: job bound");
        jobs.resize((jmax + 7) / 8 * 8, Job{(uint32_t)nc, 0, 0});  // dummy jobs, summed into an extra slot
      } else {
        std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.len > b.len; });
      }
      std::vector<Proj> JP(jobs.size()), JC(jobs.size());
      parallel_for((jobs.size() + 7) / 8, threads, [&](size_t b, size_t e) {
        std::vector<Aff> P, Pc; std::vector<Sc> k; std::vector<uint8_t> val;
        for (size_t g = b; g < e; g++) {
          size_t S = fixed ? CH : 1;
          if (!fixed) for (int l = 0; l < 8; l++) { size_t oi = g * 8 + l; if (oi < jobs.size()) S = std::max<size_t>(S, jobs[oi].len); }
          P.assign(S * 8, aff_inf()); Pc.assign(S * 8, aff_inf()); k.assign(S * 8, Sc{{0, 0, 0, 0}}); val.assign(S * 8, 0);
          for (int l = 0; l < 8; l++) {
            size_t oi = g * 8 + l; if (oi >= jobs.size()) continue;
            const Job& jb = jobs[oi];
            for (size_t q = 0; q < jb.len; q++) {
              size_t pos_ = cnt[jb.c] + jb.start + q;
              uint32_t ed = edges[pos_]; size_t i = ed / nn; int v = (int)(ed % nn); int par = prm.nodes[v].parent;
              P[q * 8 + l] = par == -1 ? Z : Y[i * nn + par]; Pc[q * 8 + l] = Y[ed]; k[q * 8 + l] = xi[pos_]; val[q * 8 + l] = 1;
            }
          }
          Proj oP[8], oC[8];
          msm8_pair(oP, oC, P.data(), Pc.data(), k.data(), val.data(), S);
          for (int l = 0; l < 8; l++) { size_t oi = g * 8 + l; if (oi < jobs.size()) { JP[oi] = oP[l]; JC[oi] = oC[l]; } }
        }
      });
      // per class: the sum of its jobs (complete scalar additions); slot nc collects the dummy jobs
      std::vector<Jac> SP(nc + 1), SC(nc + 1);
      for (size_t c = 0; c <= nc; c++) { set_inf(SP[c]); set_inf(SC[c]); }
      auto pj = [](const Proj& a) { Jac r; mul(r.x, a.x, a.z); sqr(r.z, a.z); mul(r.y, a.y, r.z); r.z = a.z; return r; };  // (X Z, Y Z^2, Z)
      for (size_t oi = 0; oi < jobs.size(); oi++) { uint32_t c = jobs[oi].c; add(SP[c], SP[c], pj(JP[oi])); add(SC[c], SC[c], pj(JC[oi])); }
      std::vector<Jac> JB(nc), JX(nc);
      for (size_t c = 0; c < nc; c++) { add(JB[c], gm[c], SP[c]); add(JX[c], dm[c], SC[c]); }  // B_c = g^mu + sum, X_c = D_c^mu + sum
      batch_to_aff(Bs.data(), JB.data(), nc); batch_to_aff(Xs.data(), JX.data(), nc);
      for (size_t c = 0; c < nc; c++) if (Bs[c].inf) redo[c] = 1;
    }
#else
    parallel_for(nc, threads, [&](size_t b, size_t e) {
      for (size_t c = b; c < e; c++) {
        if (!class_points(c, mu[c], Bs[c], Xs[c])) redo[c] = 1;
      }
    }, 8);
#endif
    for (size_t c = 0; c < nc; c++)
      while (redo[c]) {  // mu redrawn until B_c is not the identity (probability ~ 2^-255)
        mu[c] = sc_of(rng.field<ModP>());
        if (class_points(c, mu[c], Bs[c], Xs[c])) redo[c] = 0;
      }
    Writer w; for (auto& B : Bs) w.point(B);
    return w.b;
  }

  std::vector<uint32_t> ecnt, eedges; std::vector<Sc> exi;  // the edges of each class and their coefficients
  bool class_points(size_t c, const Sc& mu, Aff& B, Aff& X) const {
    const int nn = prm.n_nodes();
    const Class& cl = prm.classes[c];
    size_t m = ecnt[c + 1] - ecnt[c];
    std::vector<Aff> P(m), Pc(m);
    for (size_t q = 0; q < m; q++) {
      uint32_t ed = eedges[ecnt[c] + q]; size_t i = ed / nn; int v = (int)(ed % nn);
      int par = prm.nodes[v].parent;
      P[q] = par == -1 ? Z : Y[i * nn + par]; Pc[q] = Y[ed];
    }
    Jac b, x, t;
    msm(b, P.data(), &exi[ecnt[c]], m, 128); fb_g().mul(t, mu); add(b, b, t);
    if (is_inf(b)) return false;
    msm(x, Pc.data(), &exi[ecnt[c]], m, 128); mul(t, tree_point(cl.j, cl.k, prm.segs[cl.k].second, cl.pi), mu); add(x, x, t);
    B = to_aff(b); X = to_aff(x);
    return true;
  }

  void verify_fischlin(Reader& rd) {
    const int n = prm.n_pos, nw = n + 1, R = Params::RHO;
    std::vector<Aff> Ys(nw); Ys[0] = Z; for (int t = 0; t < n; t++) Ys[1 + t] = D[2 * t];
    Bytes Yb((size_t)nw * PT); for (int i = 0; i < nw; i++) encode(&Yb[(size_t)i * PT], Ys[i]);
    const uint8_t* Rraw = rd.take((size_t)R * nw * PT);
    std::vector<Aff> Rs((size_t)R * nw);
    std::vector<int> bad(Rs.size(), 0);
    parallel_for(Rs.size(), threads, [&](size_t b, size_t e) { for (size_t i = b; i < e; i++) if (!decode(Rs[i], Rraw + i * PT)) bad[i] = 1; }, 64);
    if (std::count(bad.begin(), bad.end(), 1)) throw Abort("bad point encoding");
    uint8_t comdig[32];
    { Hasher h("fis-com"); h.put(sid.data(), 32); h.put(T2.data(), 32); h.put(Yb.data(), Yb.size()); h.put(Rraw, (size_t)R * nw * PT); h.get(comdig, 32); }
    std::vector<uint32_t> chv(R); std::vector<std::vector<Sc>> s(R, std::vector<Sc>(nw));
    for (int rep = 0; rep < R; rep++) {
      chv[rep] = (uint32_t)rd.be(2);
      const uint8_t* sb = rd.take((size_t)nw * 32);
      for (int i = 0; i < nw; i++) { be32_to_limbs(s[rep][i].l, sb + 32 * i); if (!canon_valid<ModP>(s[rep][i].l)) throw Abort("non-canonical scalar"); }
      Hasher h("fis"); h.put(comdig, 32); h.put_u8((uint8_t)rep); h.put_be(chv[rep], 2); h.put(sb, (size_t)nw * 32);
      uint8_t z0; h.get(&z0, 1);
      if (chv[rep] >= (1u << Params::FIS_T) || z0 != 0) throw Abort("receiver: Fischlin hash check failed");
    }
    std::vector<int> fail((size_t)R * nw, 0);
    parallel_for((size_t)R * nw, threads, [&](size_t b, size_t e) {
      for (size_t q = b; q < e; q++) {
        size_t rep = q / nw, i = q % nw;
        Jac l, r; fb_g().mul(l, s[rep][i]); mul(r, Ys[i], sc_u64(chv[rep])); madd(r, r, Rs[q]);
        if (!jac_eq(l, r)) fail[q] = 1;
      }
    }, 16);
    if (std::count(fail.begin(), fail.end(), 1)) throw Abort("receiver: Fischlin equation failed");
  }

  // S10, S11: the edge hash, then the lookups; returns pairs (receiver index, sender point), the
  // sender point with its radius appended when the radii vary
  std::set<std::pair<long, Pt>> finish(const Bytes& m5) {
    const size_t EL = Params::TAU + prm.pl();
    const uint8_t* Lp;
    if (prm.full) {
      Reader rd(m5);
      const uint8_t* h = rd.take(Params::HC);
      Hasher hh("edge"); hh.put(sid.data(), 32);
      for (size_t i = 0; i < prm.classes.size(); i++) {
        uint8_t buf[7 + 2 * PT]; prm.enc_c(buf, prm.classes[i]); encode(buf + 7, Bs[i]); encode_hash(buf + 7 + PT, Xs[i]);
        hh.put(buf, sizeof buf);
      }
      uint8_t ex_[Params::HC]; hh.get(ex_, Params::HC);
      if (memcmp(ex_, h, Params::HC) != 0) throw Abort("receiver: edge check failed");
      Lp = rd.take((size_t)prm.M_prime * EL);
      rd.done();
    } else {
      Lp = L.data();
    }
    // index the tags
    const size_t ntab = (size_t)prm.M_prime;
    std::vector<uint32_t> ord(ntab);
    for (size_t i = 0; i < ntab; i++) ord[i] = (uint32_t)i;
    parallel_sort(ord, [&](uint32_t a, uint32_t b) { return memcmp(Lp + (size_t)a * EL, Lp + (size_t)b * EL, Params::TAU) < 0; }, threads);
    std::vector<std::vector<std::pair<long, Pt>>> found((size_t)threads > 0 ? (size_t)threads * 8 + 1 : 1);
    std::atomic<size_t> slot(0);
    const int nn = prm.n_nodes(), d = prm.d; const size_t PL = prm.enc_P_len();
    Bytes pre = {'M', 'F', 'P', 'S', 'I', '/', 'v', '1', 3, 't', 'a', 'b'}; pre.insert(pre.end(), sid.begin(), sid.end());
    const size_t IL = pre.size() + PL + PT + 4;
    const size_t nr = prm.ranks.size();
    auto probe = [&](const uint8_t* pad) {  // first entry with this tag, or ord.end()
      auto lo = std::lower_bound(ord.begin(), ord.end(), 0, [&](uint32_t a, int) { return memcmp(Lp + (size_t)a * EL, pad, Params::TAU) < 0; });
      if (lo != ord.end() && memcmp(Lp + (size_t)*lo * EL, pad, Params::TAU) != 0) lo = ord.end();
      return lo;
    };
    parallel_for(((size_t)prm.N * nr + 7) / 8, threads, [&](size_t b, size_t e) {
      std::vector<std::pair<long, Pt>> local;
      uint8_t ibuf[8][160], obuf[8][136]; const uint8_t* in[8]; uint8_t* out[8]; size_t len[8];
      for (int l = 0; l < 8; l++) { in[l] = ibuf[l]; out[l] = obuf[l]; len[l] = IL; }
      std::vector<uint64_t> qpt(d);
      const size_t total = (size_t)prm.N * nr;
      for (size_t g = b; g < e; g++) {
        for (int l = 0; l < 8; l++) {  // the cell of rank r of point i, occurrence 1
          size_t idx = std::min(g * 8 + l, total - 1), i = idx / nr, r = idx % nr;
          int lv[8]; uint64_t pf[8];
          for (int j = 0; j < d; j++) { lv[j] = prm.Lam[prm.ranks[r][j]]; pf[j] = W[i][j] >> lv[j]; }
          uint8_t* bp = ibuf[l];
          memcpy(bp, pre.data(), pre.size()); prm.enc_P(bp + pre.size(), lv, pf);
          encode(bp + pre.size() + PL, Y[i * nn + prm.fine_id[r]]);
          uint8_t* ob = bp + pre.size() + PL + PT; ob[0] = ob[1] = ob[2] = 0; ob[3] = 1;
        }
#ifdef ARI_KECCAK8
        shake256_x8(out, EL, in, len);
#else
        for (int l = 0; l < 8; l++) { Shake256 s; s.put(in[l], IL); s.get(out[l], EL); }
#endif
        for (int l = 0; l < 8 && g * 8 + l < total; l++) {
          size_t idx = g * 8 + l, i = idx / nr;
          uint8_t pad[136]; memcpy(pad, obuf[l], EL);
          for (uint32_t o = 1;; o++) {  // o = 1, 2, ... until the first missing tag
            if (o > 1) {
              uint8_t* ob = ibuf[l] + pre.size() + PL + PT; ob[0] = (uint8_t)(o >> 24); ob[1] = (uint8_t)(o >> 16); ob[2] = (uint8_t)(o >> 8); ob[3] = (uint8_t)o;
              Shake256 s; s.put(ibuf[l], IL); s.get(pad, EL);
            }
            auto lo = probe(pad);
            if (lo == ord.end()) break;
            for (auto it = lo; it != ord.end() && memcmp(Lp + (size_t)*it * EL, pad, Params::TAU) == 0; ++it) {
              uint8_t qe[136]; for (int x = 0; x < prm.pl(); x++) qe[x] = Lp[(size_t)*it * EL + Params::TAU + x] ^ pad[Params::TAU + x];
              uint64_t rad;  // a point outside its own radius, or a radius outside R, is no match
              if (!prm.dec_payload(qpt.data(), rad, qe) || (prm.var && !prm.in_R(rad)) || linf(W[i].data(), qpt.data(), d) > rad) continue;
              if (prm.var) { Pt o(qpt); o.push_back(rad); local.push_back({(long)i, o}); } else local.push_back({(long)i, qpt});
            }
          }
        }
      }
      size_t sl = slot.fetch_add(1);
      if (sl >= found.size()) sl = found.size() - 1;
      found[sl].insert(found[sl].end(), local.begin(), local.end());
    });
    std::set<std::pair<long, Pt>> out;
    for (auto& f : found) for (auto& x : f) out.insert(x);
    return out;
  }
};

inline std::set<std::pair<long, Pt>> brute_force(const Params& prm, const std::vector<Pt>& W, const std::vector<Pt>& Q) {
  std::set<std::pair<long, Pt>> out;  // a sender point within its radius, with that radius when the radii vary
  for (size_t i = 0; i < W.size(); i++) for (auto& q : Q) if (linf(W[i].data(), q.data(), prm.d) <= prm.radius_of(q)) out.insert({(long)i, q});
  return out;
}
}  // namespace ari
