// End-to-end benchmark of Ariadne: both parties in this process, every message measured, every
// output checked against the exact answer.
// usage: bench_protocol d u delta N M [threads] [reps] [key=value ...]
//   N, M: set sizes, either counts or "2^k"
//   lam=0,1,2,3   level set (default: every level below the top one, which is free to drop; Section 5)
//   vole=lpn|dealer  the LPN-based F_bVOLE of src/vole.h (default) or the ideal functionality
//   w=16            key-group width (Section 6): w = 1 is one key per position (DDH alone)
//   lpn_t=128       noise weight per key group of the LPN-based VOLE
//   lpn_kb=40       expander weight (terms per output, even) of its expand-accumulate code
//   mode=full|semi  Ariadne, or its semi-honest variant (no proofs, no edge check)
//   dist=uniform|clustered|aligned|misaligned  uniform points with planted matches; every point in a
//                   few tight clusters; or every sender coordinate where its cover has the fewest
//                   (aligned) or the most (misaligned) cells, with the receiver's points as for uniform
//   seed=S        the inputs of session r come from seed S + r (default 1000), so that separate runs can
//                 use different inputs (tools/edge_alternate.sh)
//   edge=fixed|fast the receiver's edge check: a schedule that does not depend on the inputs
//                   (default), or the earlier one that follows the classes (Params::edge_fixed)
//   table=fixed|fast the sender's table: f_max^d slots per point, each with one exponentiation and
//                   one hash (default), or the earlier build that follows the covers (Params::table_fixed)
//   radii=fixed|all|LIST  the allowed radii R of the sender's points: delta only (default), 1..delta, or
//                   a list of radii and ranges with largest delta, e.g. 8,16,32 or 1-4,8,16-32
//   rchoice=uniform|min|max|worst  with several radii, each sender point's radius: drawn uniformly from R
//                   (default), or the same for every point: the smallest, the largest, or the one with the
//                   largest cover (which sets f_max). Matches are counted within each point's own radius
// Times are per step; "compute" sums the steps of both parties, since each waits for the other.
// The network model adds RTT/2 per message flight and bytes/bandwidth: LAN 10 Gbps, 0.02 ms RTT;
// WAN 400 Mbps, 80 ms RTT (the settings of Zhang et al., CCS 2026).
#include <cstdio>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <sys/resource.h>
#include "../src/session.h"
#include "../src/vole.h"
#include "common.h"
using namespace ari;

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);  // line-buffered: an interrupted run keeps its finished lines
  if (argc < 6) { fprintf(stderr, "usage: bench_protocol d u delta N M [threads] [reps] [lam=..] [vole=lpn|dealer] [w=16] [lpn_t=128] [lpn_kb=40] [mode=full|semi] [dist=uniform|clustered|aligned|misaligned] [edge=fixed|fast] [table=fixed|fast] [seed=1000] [radii=fixed|all|LIST] [rchoice=uniform|min|max|worst]\n"); return 2; }
  int d = atoi(argv[1]), u = atoi(argv[2]); uint64_t delta = strtoull(argv[3], 0, 10);
  long N = parse_count(argv[4]), M = parse_count(argv[5]);
  int threads = argc > 6 ? atoi(argv[6]) : 1, reps = argc > 7 ? atoi(argv[7]) : 1;
  uint64_t seed0 = 1000;
  std::vector<int> Lam; std::string vole = "lpn", mode = "full", dist = "uniform", edge = "fixed", table = "fixed", radii = "fixed", rchoice = "uniform"; int wk = 16, edge_ch = 16; LpnCfg cfg;
  for (int i = 8; i < argc; i++) {
    std::string a = argv[i];
    if (a.rfind("lam=", 0) == 0) { size_t p = 4; while (p < a.size()) { size_t q = a.find(',', p); Lam.push_back(atoi(a.substr(p, q - p).c_str())); if (q == std::string::npos) break; p = q + 1; } }
    else if (a.rfind("vole=", 0) == 0) vole = a.substr(5);
    else if (a.rfind("mode=", 0) == 0) mode = a.substr(5);
    else if (a.rfind("dist=", 0) == 0) dist = a.substr(5);
    else if (a.rfind("edge=", 0) == 0) edge = a.substr(5);
    else if (a.rfind("edge_ch=", 0) == 0) edge_ch = atoi(a.c_str() + 8);
    else if (a.rfind("table=", 0) == 0) table = a.substr(6);
    else if (a.rfind("seed=", 0) == 0) seed0 = strtoull(a.c_str() + 5, 0, 10);
    else if (a.rfind("radii=", 0) == 0) radii = a.substr(6);
    else if (a.rfind("rchoice=", 0) == 0) rchoice = a.substr(8);
    else if (a.rfind("w=", 0) == 0) wk = atoi(a.c_str() + 2);
    else if (a.rfind("lpn_t=", 0) == 0) cfg.t = atoi(a.c_str() + 6);
    else if (a.rfind("lpn_kb=", 0) == 0) cfg.kb = atoi(a.c_str() + 7);
  }
  if (Lam.empty()) {  // every level below the top one (dropping L_top keeps f unless delta = 2^k - 1)
    int L_top = 63 - __builtin_clzll(2 * delta + 1);
    bool keep_top = ((delta + 1) & delta) == 0;
    for (int l = 0; l <= (keep_top ? L_top : L_top - 1); l++) Lam.push_back(l);
  }
  if (wk > u) wk = u;
  Params prm(d, u, delta, N, M, Lam, 0, -1, mode == "full", wk, parse_radii(radii, delta));
  prm.edge_fixed = edge != "fast"; prm.edge_ch = edge_ch; prm.table_fixed = table != "fast";
  const std::string radii_note = prm.var ? " radii=" + prm.radii_str() + " rchoice=" + rchoice + " f=" + std::to_string(prm.f_max) : "";  // only when the radii vary
  std::string lams; for (int l : prm.Lam) lams += (lams.empty() ? "" : ",") + std::to_string(l);
  printf("Ariadne %s: d=%d u=%d delta=%llu N=%ld M=%ld Lam={%s} (m=%d, f=%d) beta=%d lam_link=%d w=%d (%d VOLE keys); %d thread(s), %d rep(s), VOLE %s, %s points, %s edge check, %s table\n",
         mode == "full" ? "(malicious)" : "(semi-honest variant)", d, u, (unsigned long long)delta, N, M, lams.c_str(), prm.m, prm.f_max, prm.beta, prm.lam_link, prm.w, prm.n_groups(), threads, reps, vole.c_str(), dist.c_str(), prm.edge_fixed ? "fixed-schedule" : "class-ordered", prm.table_fixed ? "fixed-work" : "cover-ordered");
  if (prm.var) printf("  radii: R={%s} (%zu radii, f=%d over R, %d radius byte(s) per entry), radius per point: %s%s\n", prm.radii_str().c_str(), prm.radii.size(), prm.f_max, prm.rb, rchoice.c_str(),
                      rchoice == "worst" ? (" (" + std::to_string(worst_radius(prm)) + ")").c_str() : "");
  printf("  structure: %d nodes per instance, %zu classes, M' = %ld table entries", prm.n_nodes(), prm.classes.size(), prm.M_prime);
  if (vole == "lpn") { auto G = lpn_shape(prm, cfg); printf("; LPN: noise weight %d per key, expander weight %d, code length %ld, %ld GGM OTs", cfg.t, cfg.kb, G[0].Nc, vole_cots(prm, cfg)); }
  printf("\n");
  const char* step_name[6] = {"keygen (S)", "M1 (S)", "M2 (R)", "M3 (S)", "M4 (R)", "M5 (S)"};
  std::vector<double> tot_compute, tot_lan, tot_wan, s_comp, r_comp, r_edge, s_m5;
  double comm_proto = 0, comm_vole = 0;
  bool all_ok = true;
  for (int rep = 0; rep < reps; rep++) {
    std::vector<Pt> W, Q;
    if (dist == "clustered") clustered_sets(prm, seed0 + rep, W, Q);
    else if (dist == "aligned" || dist == "misaligned") grid_sets(prm, seed0 + rep, dist == "misaligned", W, Q);
    else gen_sets(prm, seed0 + rep, W, Q);
    add_radii(prm, seed0 + rep, Q, rchoice);  // with several allowed radii: one per sender point
    // F_bVOLE
    VoleS vs; VoleR vr; double vt[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, vc[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}; size_t vb[6] = {0, 0, 0, 0, 0, 0};
    Prg rS(77 + rep + (seed0 - 1000)), rR(99 + rep + (seed0 - 1000));  // as before for the default seed
    std::vector<Fpp> X;
    { Receiver tmp(prm, W, rR, threads); X = tmp.vole_inputs(); }
    if (vole == "lpn") {
      LvoleS ss; LvoleR rs; Bytes sidv(16, 0); rS.bytes(sidv.data(), 16);
      Bytes v1, v2, v3, v4, v5, v6;
      auto st = [&](int i, const std::function<void()>& f) { Timer t; double c = cpu_seconds(); f(); vt[i] = t.sec(); vc[i] = cpu_seconds() - c; };
      try {
        st(0, [&] { v1 = lvole_v1(prm, cfg, rS, ss, sidv, threads); });
        st(1, [&] { v2 = lvole_v2(prm, cfg, X, rR, v1, rs, sidv, threads); });
        st(2, [&] { v3 = lvole_v3(prm, v2, rS, ss, vs, threads); });
        st(3, [&] { v4 = lvole_v4(prm, v3, rs, vr, threads); });
        st(4, [&] { lvole_check(prm, v4, ss); });
        st(5, [&] { v5 = lvole_v5(prm, ss); });
        st(6, [&] { lvole_confirm(prm, v5, rs); });
        st(7, [&] { v6 = lvole_v6(prm, rs, threads); });
        st(8, [&] { lvole_derand(prm, v6, vs, threads); });
      } catch (Abort& e) { printf("  VOLE abort: %s\n", e.what()); return 1; }
      vb[0] = v1.size(); vb[1] = v2.size(); vb[2] = v3.size(); vb[3] = v4.size(); vb[4] = v5.size(); vb[5] = v6.size();
    } else {
      Prg rD(5 + rep + (seed0 - 1000)); vole_dealer(prm, X, rD, vs, vr);
    }
    SessionResult res = run_session(prm, W, Q, 4242 + rep, threads, SenderTamper(), ReceiverTamper(), &vs, &vr);
    bool ok = !res.aborted && res.out == exact(prm, W, Q);
    all_ok &= ok;
    double comp_s = res.wall[0] + res.wall[1] + res.wall[3] + res.wall[5] + vt[0] + vt[2] + vt[4] + vt[5] + vt[8];
    double comp_r = res.wall[2] + res.wall[4] + res.fin_wall + vt[1] + vt[3] + vt[6] + vt[7];
    double proto_b = 0; for (int i = 1; i <= 5; i++) proto_b += (double)res.size[i];
    double vole_b = (double)(vb[0] + vb[1] + vb[2] + vb[3] + vb[4] + vb[5]);
    // flights: V1 | V2 | V3 | V4 | V5 | V6 | M1 | M2 | M3 | M4 | M5 (dealer: M1..M5): the VOLE runs before the
    // protocol. The semi-honest variant needs no such order: V1 | V2 | V3+M1 | V4+V6+M2 | V5+M3
    int flights = (prm.full ? 5 : 3) + (vole == "lpn" ? (prm.full ? 6 : 2) : 0);
    auto net = [&](double bw, double rtt) { return comp_s + comp_r + flights * rtt / 2 + (proto_b + vole_b) * 8 / bw; };
    tot_compute.push_back(comp_s + comp_r); s_comp.push_back(comp_s); r_comp.push_back(comp_r); r_edge.push_back(res.r_edge); s_m5.push_back(res.wall[5]);
    tot_lan.push_back(net(10e9, 0.02e-3)); tot_wan.push_back(net(400e6, 80e-3));
    comm_proto = proto_b; comm_vole = vole_b;
    printf("  rep %d: %s (%zu matches)%s\n", rep, ok ? "ok" : "MISMATCH", res.out.size(), res.aborted ? (" abort: " + res.abort_msg).c_str() : "");
    if (vole == "lpn") printf("    VOLE   V1 (S) %6.3f s  V2 (R) %6.3f s  V3 (S) %6.3f s  V4 (R) %6.3f s  check+V5 (S) %6.3f s  confirm+V6 (R) %6.3f s  derand (S) %6.3f s  | %8.3f MB (V1 %.3f, V2 %.3f, V3 %.3f, V4 %.4f, V5 %.4f, V6 %.3f)\n",
                              vt[0], vt[1], vt[2], vt[3], vt[4] + vt[5], vt[6] + vt[7], vt[8], vole_b / 1048576, vb[0] / 1048576.0, vb[1] / 1048576.0, vb[2] / 1048576.0, vb[3] / 1048576.0, vb[4] / 1048576.0, vb[5] / 1048576.0);
    for (int i = 0; i < 6; i++)
      if (i == 0 || res.size[i] || (i == 4 && !prm.full)) printf("    %-11s wall %7.3f s  cpu %7.3f s  %8.3f MB\n", step_name[i], res.wall[i], res.cpu[i], res.size[i] / 1048576.0);
    printf("    finish (R)  wall %7.3f s  cpu %7.3f s\n", res.fin_wall, res.fin_cpu);
    if (prm.full) printf("    M4 phases: proof checks %.3f s, Y values %.3f s, edge check %.3f s\n", res.r_proofs, res.r_Y, res.r_edge);
  }
  struct rusage ru; getrusage(RUSAGE_SELF, &ru);
  const double rss_mb = ru.ru_maxrss / 1024.0;  // KiB on Linux
  std::sort(tot_compute.begin(), tot_compute.end()); std::sort(tot_lan.begin(), tot_lan.end()); std::sort(tot_wan.begin(), tot_wan.end());
  std::sort(s_comp.begin(), s_comp.end()); std::sort(r_comp.begin(), r_comp.end());
  int md = reps / 2;
  printf("  communication: protocol %.3f MB + VOLE %.3f MB = %.3f MB\n", comm_proto / 1048576, comm_vole / 1048576, (comm_proto + comm_vole) / 1048576);
  printf("  compute (median of %d): sender %.3f s, receiver %.3f s, total %.3f s (min %.3f, max %.3f)\n", reps, s_comp[md], r_comp[md], tot_compute[md], tot_compute.front(), tot_compute.back());
  printf("  network model: LAN %.3f s, WAN %.3f s\n", tot_lan[md], tot_wan[md]);
  printf("  peak memory (both parties in one process): %.0f MB\n", rss_mb);
  std::sort(r_edge.begin(), r_edge.end()); std::sort(s_m5.begin(), s_m5.end());
  printf("RESULT d=%d u=%d delta=%llu N=%ld M=%ld lam=%s w=%d keys=%d lpn_t=%d lpn_kb=%d threads=%d vole=%s mode=%s dist=%s edge=%s table=%s%s comm_mb=%.3f proto_mb=%.3f vole_mb=%.3f compute_s=%.3f sender_s=%.3f receiver_s=%.3f edge_s=%.3f m5_s=%.3f lan_s=%.3f wan_s=%.3f rss_mb=%.0f reps=%d check=%s\n",
         d, u, (unsigned long long)delta, N, M, lams.c_str(), prm.w, prm.n_groups(), vole == "lpn" ? cfg.t : 0, vole == "lpn" ? cfg.kb : 0, threads, vole.c_str(), mode.c_str(), dist.c_str(), prm.full ? (prm.edge_fixed ? "fixed" : "fast") : "none", prm.table_fixed ? "fixed" : "fast", radii_note.c_str(), (comm_proto + comm_vole) / 1048576, comm_proto / 1048576, comm_vole / 1048576,
         tot_compute[md], s_comp[md], r_comp[md], r_edge[md], s_m5[md], tot_lan[md], tot_wan[md], rss_mb, reps, all_ok ? "ok" : "MISMATCH");
  return all_ok ? 0 : 1;
}
