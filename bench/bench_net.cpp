// Two-process benchmark of Ariadne over TCP. The sender and the receiver run in separate processes
// and exchange the protocol's flights over one TCP connection, so that a network emulator (tc netem
// on the loopback device, tools/netem.sh) can check the network model of bench_protocol, and so
// that the parties can run on two hosts.
//
// usage: bench_net d u delta N M [threads] [reps] [key=value ...]
//   role=both      fork: the child plays the sender, the parent the receiver, over 127.0.0.1 (default)
//   role=S         the sender only: listen on port=; role=R: the receiver only: connect to host=:port=
//   port=7700 host=127.0.0.1
//   cpus=S:R       role=both: CPU lists of the sender and the receiver, e.g. cpus=0:2 or cpus=0-15:16-31
//   bw=, rtt=      bandwidth (bit/s) and round-trip time (s) for the model printed next to the measurement
//                  (default: the WAN of ZC26, 400e6 and 0.08; the LAN model is always printed too)
//   and the options of bench_protocol: lam=, vole=lpn|dealer, w=, lpn_t=, lpn_kb=, mode=full|semi,
//   dist=uniform|clustered|aligned|misaligned, edge=fixed|fast, table=fixed|fast, radii=, rchoice=
//
// Each rep is a fresh session on the sets of bench_protocol (same seeds). Both parties prepare
// their inputs, then the receiver sends a start signal; the clock starts when the sender receives
// it and stops when the receiver has its output. With role=both, both ends read the same monotonic
// clock, so the time is exact; with two hosts, the receiver's clock starts when it sends the
// signal, which adds half a round trip. Flights (messages that travel together):
//   V1 | V2 | V3 | V4 | V5 | V6 | M1 | M2 | M3 | M4 | M5   (dealer VOLE: M1..M5): the VOLE runs first
//   semi-honest variant: V1 | V2 | V3+M1 | V4+V6+M2 | V5+M3 (it needs no order between the VOLE's checks
//   and the rest; dealer VOLE: M1..M3)
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <sched.h>
#include <string>
#include <sys/resource.h>
#include <sys/wait.h>
#include "../src/net.h"
#include "../src/session.h"
#include "../src/vole.h"
#include "common.h"
using namespace ari;

struct Opts {
  std::vector<int> Lam; std::string vole = "lpn", mode = "full", dist = "uniform", edge = "fixed", table = "fixed", role = "both", host = "127.0.0.1", cpus, radii = "fixed", rchoice = "uniform";
  int wk = 16, port = 7700; double bw = 400e6, rtt = 0.08; LpnCfg cfg;
};

static bool set_cpus(const std::string& spec) {  // "0-3,8" -> affinity mask
  if (spec.empty()) return true;
  cpu_set_t set; CPU_ZERO(&set);
  size_t p = 0;
  while (p < spec.size()) {
    size_t q = spec.find(',', p); std::string part = spec.substr(p, q == std::string::npos ? std::string::npos : q - p);
    size_t dash = part.find('-');
    int a = atoi(part.c_str()), b = dash == std::string::npos ? a : atoi(part.c_str() + dash + 1);
    for (int c = a; c <= b; c++) CPU_SET(c, &set);
    if (q == std::string::npos) break;
    p = q + 1;
  }
  return sched_setaffinity(0, sizeof set, &set) == 0;
}

struct Inputs { std::vector<Pt> W, Q; };
static Inputs make_inputs(const Params& prm, const Opts& o, int rep) {
  Inputs in;
  if (o.dist == "clustered") clustered_sets(prm, 1000 + rep, in.W, in.Q);
  else if (o.dist == "aligned" || o.dist == "misaligned") grid_sets(prm, 1000 + rep, o.dist == "misaligned", in.W, in.Q);
  else gen_sets(prm, 1000 + rep, in.W, in.Q);
  add_radii(prm, 1000 + rep, in.Q, o.rchoice);  // with several allowed radii: one per sender point
  return in;
}
static Bytes session_id(const Params& prm, int rep) {
  Prg rngD(4242 + rep); uint8_t nR[16], nS[16]; rngD.bytes(nR, 16); rngD.bytes(nS, 16);
  return sid_of(prm, nR, nS);
}
static Bytes vole_sid(int rep) { Prg g(555 + rep); Bytes s(16); g.bytes(s.data(), 16); return s; }

// one session as the sender; returns its computation time (the sum of its steps)
static double run_sender(Conn& c, const Params& prm, const Opts& o, int rep, int threads) {
  Inputs in = make_inputs(prm, o, rep);
  Prg rngS((uint64_t)(4242 + rep) * 7 + 1), rS(77 + rep);
  Sender S(prm, in.Q, rngS, threads);
  Bytes sid = session_id(prm, rep), sidv = vole_sid(rep);
  VoleS vs; VoleR vr_dealer;
  if (o.vole != "lpn") {  // the ideal F_bVOLE, simulated in both processes from a shared seed
    Prg rR((uint64_t)(4242 + rep) * 7 + 2); Receiver tmp(prm, in.W, rR, 1);
    Prg rD(5 + rep); vole_dealer(prm, tmp.vole_inputs(), rD, vs, vr_dealer);
  }
  double comp = 0;
  auto step = [&](const std::function<void()>& f) { double t = mono_now(); f(); comp += mono_now() - t; };
  uint8_t go; c.recv_ctl(&go, 1);
  double t0 = mono_now(); c.send_ctl(&t0, 8);
  LvoleS ss;
  if (o.vole == "lpn" && prm.full) {
    Bytes v1, v3, v5, m1, m3;
    step([&] { v1 = lvole_v1(prm, o.cfg, rS, ss, sidv, threads); }); c.send_flight({&v1});
    Bytes v2 = c.recv_msg();
    step([&] { v3 = lvole_v3(prm, v2, rS, ss, vs, threads); }); c.send_flight({&v3});
    Bytes v4 = c.recv_msg();
    step([&] { lvole_check(prm, v4, ss); v5 = lvole_v5(prm, ss); }); c.send_flight({&v5});
    Bytes v6 = c.recv_msg();
    step([&] { lvole_derand(prm, v6, vs, threads); S.keygen(vs); m1 = S.msg1(sid); }); c.send_flight({&m1});
    Bytes m2 = c.recv_msg();
    step([&] { m3 = S.msg3(m2); }); c.send_flight({&m3});
  } else if (o.vole == "lpn") {  // semi-honest variant
    Bytes v1, v3, m1, v5, m3;
    step([&] { v1 = lvole_v1(prm, o.cfg, rS, ss, sidv, threads); }); c.send_flight({&v1});
    Bytes v2 = c.recv_msg();
    step([&] { v3 = lvole_v3(prm, v2, rS, ss, vs, threads); S.keygen(vs); m1 = S.msg1(sid); }); c.send_flight({&v3, &m1});
    Bytes v4 = c.recv_msg(), v6 = c.recv_msg(), m2 = c.recv_msg();
    step([&] { lvole_check(prm, v4, ss); lvole_derand(prm, v6, vs, threads); S.set_keys(vs); v5 = lvole_v5(prm, ss); m3 = S.msg3(m2); }); c.send_flight({&v5, &m3});
  } else {
    Bytes m1, m3;
    step([&] { S.keygen(vs); m1 = S.msg1(sid); }); c.send_flight({&m1});
    Bytes m2 = c.recv_msg();
    step([&] { m3 = S.msg3(m2); }); c.send_flight({&m3});
  }
  if (prm.full) {
    Bytes m4 = c.recv_msg(), m5;
    step([&] { m5 = S.msg5(m4); }); c.send_flight({&m5});
  }
  return comp;
}

struct RecvOut { double e2e, comp; bool ok; size_t matches; };
static RecvOut run_receiver(Conn& c, const Params& prm, const Opts& o, int rep, int threads, bool same_clock) {
  Inputs in = make_inputs(prm, o, rep);
  Prg rngR((uint64_t)(4242 + rep) * 7 + 2);
  Receiver R(prm, in.W, rngR, threads);
  std::vector<Fpp> X = R.vole_inputs();
  Bytes sid = session_id(prm, rep), sidv = vole_sid(rep);
  VoleS vs_dealer; VoleR vr;
  if (o.vole != "lpn") { Prg rD(5 + rep); vole_dealer(prm, X, rD, vs_dealer, vr); }
  double comp = 0;
  auto step = [&](const std::function<void()>& f) { double t = mono_now(); f(); comp += mono_now() - t; };
  uint8_t go = 1; double t_go = mono_now(); c.send_ctl(&go, 1);
  double t0; c.recv_ctl(&t0, 8);
  LvoleR rs;
  std::set<std::pair<long, Pt>> out;
  if (o.vole == "lpn" && prm.full) {
    Prg rR(99 + rep);
    Bytes v1 = c.recv_msg(), v2, v4, v6, m2, m4;
    step([&] { v2 = lvole_v2(prm, o.cfg, X, rR, v1, rs, sidv, threads); }); c.send_flight({&v2});
    Bytes v3 = c.recv_msg();
    step([&] { v4 = lvole_v4(prm, v3, rs, vr, threads); R.X = vr.X; }); c.send_flight({&v4});  // the mask instance keeps x = r
    Bytes v5 = c.recv_msg();
    // the receiver's check comes before anything computed from its MACs, LPN outputs or inputs (V6, M2)
    step([&] { lvole_confirm(prm, v5, rs); v6 = lvole_v6(prm, rs, threads); }); c.send_flight({&v6});
    Bytes m1 = c.recv_msg();
    step([&] { m2 = R.msg2(sid, m1, vr.M); }); c.send_flight({&m2});
    Bytes m3 = c.recv_msg();
    step([&] { m4 = R.msg4(m3); }); c.send_flight({&m4});
    Bytes m5 = c.recv_msg();
    step([&] { out = R.finish(m5); });
  } else if (o.vole == "lpn") {  // semi-honest variant
    Prg rR(99 + rep);
    Bytes v1 = c.recv_msg(), v2, v4, v6, m2;
    step([&] { v2 = lvole_v2(prm, o.cfg, X, rR, v1, rs, sidv, threads); }); c.send_flight({&v2});
    Bytes v3 = c.recv_msg(), m1 = c.recv_msg();
    step([&] { v4 = lvole_v4(prm, v3, rs, vr, threads); R.X = vr.X; v6 = lvole_v6(prm, rs, threads); m2 = R.msg2(sid, m1, vr.M); }); c.send_flight({&v4, &v6, &m2});
    Bytes v5 = c.recv_msg(), m3 = c.recv_msg();
    step([&] { lvole_confirm(prm, v5, rs); R.msg4(m3); out = R.finish(Bytes()); });
  } else {
    Bytes m1 = c.recv_msg(), m2;
    step([&] { m2 = R.msg2(sid, m1, vr.M); }); c.send_flight({&m2});
    Bytes m3 = c.recv_msg();
    if (prm.full) {
      Bytes m4;
      step([&] { m4 = R.msg4(m3); }); c.send_flight({&m4});
      Bytes m5 = c.recv_msg();
      step([&] { out = R.finish(m5); });
    } else {
      step([&] { R.msg4(m3); out = R.finish(Bytes()); });
    }
  }
  double t1 = mono_now();
  RecvOut r; r.e2e = t1 - (same_clock ? t0 : t_go); r.comp = comp;
  r.ok = out == exact(prm, in.W, in.Q); r.matches = out.size();
  return r;
}

int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 6) { fprintf(stderr, "usage: bench_net d u delta N M [threads] [reps] [role=both|S|R] [host=..] [port=..] [cpus=S:R] [bw=..] [rtt=..] [lam=..] [vole=lpn|dealer] [w=16] [lpn_t=128] [lpn_kb=40] [mode=full|semi] [dist=uniform|clustered|aligned|misaligned] [edge=fixed|fast] [table=fixed|fast] [radii=fixed|all|LIST] [rchoice=uniform|min|max|worst]\n"); return 2; }
  int d = atoi(argv[1]), u = atoi(argv[2]); uint64_t delta = strtoull(argv[3], 0, 10);
  long N = parse_count(argv[4]), M = parse_count(argv[5]);
  int threads = argc > 6 ? atoi(argv[6]) : 1, reps = argc > 7 ? atoi(argv[7]) : 1;
  Opts o;
  for (int i = 8; i < argc; i++) {
    std::string a = argv[i];
    auto val = [&](size_t k) { return a.substr(k); };
    if (a.rfind("lam=", 0) == 0) { size_t p = 4; while (p < a.size()) { size_t q = a.find(',', p); o.Lam.push_back(atoi(a.substr(p, q - p).c_str())); if (q == std::string::npos) break; p = q + 1; } }
    else if (a.rfind("vole=", 0) == 0) o.vole = val(5);
    else if (a.rfind("mode=", 0) == 0) o.mode = val(5);
    else if (a.rfind("dist=", 0) == 0) o.dist = val(5);
    else if (a.rfind("edge=", 0) == 0) o.edge = val(5);
    else if (a.rfind("table=", 0) == 0) o.table = val(6);
    else if (a.rfind("radii=", 0) == 0) o.radii = val(6);
    else if (a.rfind("rchoice=", 0) == 0) o.rchoice = val(8);
    else if (a.rfind("role=", 0) == 0) o.role = val(5);
    else if (a.rfind("host=", 0) == 0) o.host = val(5);
    else if (a.rfind("port=", 0) == 0) o.port = atoi(val(5).c_str());
    else if (a.rfind("cpus=", 0) == 0) o.cpus = val(5);
    else if (a.rfind("bw=", 0) == 0) o.bw = atof(val(3).c_str());
    else if (a.rfind("rtt=", 0) == 0) o.rtt = atof(val(4).c_str());
    else if (a.rfind("w=", 0) == 0) o.wk = atoi(val(2).c_str());
    else if (a.rfind("lpn_t=", 0) == 0) o.cfg.t = atoi(val(6).c_str());
    else if (a.rfind("lpn_kb=", 0) == 0) o.cfg.kb = atoi(val(7).c_str());
    else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
  }
  if (o.Lam.empty()) {
    int L_top = 63 - __builtin_clzll(2 * delta + 1);
    bool keep_top = ((delta + 1) & delta) == 0;
    for (int l = 0; l <= (keep_top ? L_top : L_top - 1); l++) o.Lam.push_back(l);
  }
  if (o.wk > u) o.wk = u;
  Params prm(d, u, delta, N, M, o.Lam, 0, -1, o.mode == "full", o.wk, parse_radii(o.radii, delta));
  const std::string radii_note = prm.var ? " radii=" + prm.radii_str() + " rchoice=" + o.rchoice : "";  // only when the radii vary
  prm.edge_fixed = o.edge != "fast"; prm.table_fixed = o.table != "fast";
  std::string lams; for (int l : prm.Lam) lams += (lams.empty() ? "" : ",") + std::to_string(l);
  const int flights = (prm.full ? 5 : 3) + (o.vole == "lpn" ? (prm.full ? 6 : 2) : 0);
  std::string cs, cr;
  { size_t k = o.cpus.find(':'); if (k != std::string::npos) { cs = o.cpus.substr(0, k); cr = o.cpus.substr(k + 1); } }

  try {
    if (o.role == "S") {  // sender only
      if (!set_cpus(o.cpus)) fprintf(stderr, "warning: could not set the CPU affinity\n");
      int ls = tcp_listen("0.0.0.0", o.port, nullptr);
      printf("sender: listening on port %d\n", o.port);
      Conn c; tcp_accept(ls, c); ::close(ls);
      for (int rep = 0; rep < reps; rep++) { double comp = run_sender(c, prm, o, rep, threads); c.send_ctl(&comp, 8); }
      printf("sender: done, %.3f MB sent\n", c.sent / 1048576.0);
      return 0;
    }
    Conn c; pid_t child = -1;
    if (o.role == "R") {
      if (!set_cpus(o.cpus)) fprintf(stderr, "warning: could not set the CPU affinity\n");
      tcp_connect(o.host, o.port, c);
    } else {
      int bound = 0, ls = tcp_listen("127.0.0.1", 0, &bound);
      child = fork();
      if (child == 0) {  // the sender
        ::close(ls);
        if (!set_cpus(cs)) fprintf(stderr, "warning: could not set the sender's CPU affinity\n");
        Conn cc; tcp_connect("127.0.0.1", bound, cc);
        try { for (int rep = 0; rep < reps; rep++) { double comp = run_sender(cc, prm, o, rep, threads); cc.send_ctl(&comp, 8); } }
        catch (Abort& e) { fprintf(stderr, "sender: abort: %s\n", e.what()); _exit(1); }
        catch (std::exception& e) { fprintf(stderr, "sender: %s\n", e.what()); _exit(1); }
        _exit(0);
      }
      if (!set_cpus(cr)) fprintf(stderr, "warning: could not set the receiver's CPU affinity\n");
      tcp_accept(ls, c); ::close(ls);
    }
    printf("Ariadne over TCP (%s): d=%d u=%d delta=%llu N=%ld M=%ld Lam={%s} w=%d (%d VOLE keys); %d thread(s) per party, %d rep(s), VOLE %s, %s, %s points, %s edge check, %s table, %d flights\n",
           o.role == "both" ? "two processes, 127.0.0.1" : ("to " + o.host).c_str(), d, u, (unsigned long long)delta, N, M, lams.c_str(), prm.w, prm.n_groups(), threads, reps,
           o.vole.c_str(), prm.full ? "malicious" : "semi-honest variant", o.dist.c_str(), prm.edge_fixed ? "fixed-schedule" : "class-ordered", prm.table_fixed ? "fixed-work" : "cover-ordered", flights);
    if (prm.var) printf("  radii: R={%s} (f=%d over R), radius per point: %s\n", prm.radii_str().c_str(), prm.f_max, o.rchoice.c_str());
    std::vector<double> e2e, sc, rc, mlan, mnet; bool all_ok = true; size_t bytes = 0;
    for (int rep = 0; rep < reps; rep++) {
      size_t s0 = c.sent, r0 = c.recvd;
      RecvOut r = run_receiver(c, prm, o, rep, threads, o.role == "both");
      double scomp; c.recv_ctl(&scomp, 8);
      bytes = (c.sent - s0) + (c.recvd - r0);
      all_ok &= r.ok;
      double comp = scomp + r.comp;
      e2e.push_back(r.e2e); sc.push_back(scomp); rc.push_back(r.comp);
      mlan.push_back(comp + flights * 0.02e-3 / 2 + bytes * 8 / 10e9);
      mnet.push_back(comp + flights * o.rtt / 2 + bytes * 8 / o.bw);
      printf("  rep %d: %s (%zu matches), measured %.3f s; computation: sender %.3f s, receiver %.3f s; model with this computation: LAN %.3f s, %.0f Mbit/s and %.2f ms RTT %.3f s; %.3f MB\n",
             rep, r.ok ? "ok" : "MISMATCH", r.matches, r.e2e, scomp, r.comp, mlan.back(), o.bw / 1e6, o.rtt * 1e3, mnet.back(), bytes / 1048576.0);
    }
    if (child > 0) { int st = 0; waitpid(child, &st, 0); if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) { printf("  the sender process failed\n"); all_ok = false; } }
    auto med = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; };
    std::sort(e2e.begin(), e2e.end());
    printf("  measured (median of %d): %.3f s (min %.3f, max %.3f)\n", reps, med(e2e), e2e.front(), e2e.back());
    printf("RESULT net=tcp role=%s d=%d u=%d delta=%llu N=%ld M=%ld lam=%s w=%d keys=%d lpn_t=%d lpn_kb=%d threads=%d vole=%s mode=%s dist=%s edge=%s table=%s%s comm_mb=%.3f flights=%d measured_s=%.3f sender_s=%.3f receiver_s=%.3f model_lan_s=%.3f model_s=%.3f model_bw=%.0f model_rtt=%.6f reps=%d check=%s\n",
           o.role.c_str(), d, u, (unsigned long long)delta, N, M, lams.c_str(), prm.w, prm.n_groups(), o.vole == "lpn" ? o.cfg.t : 0, o.vole == "lpn" ? o.cfg.kb : 0, threads,
           o.vole.c_str(), o.mode.c_str(), o.dist.c_str(), prm.full ? (prm.edge_fixed ? "fixed" : "fast") : "none", prm.table_fixed ? "fixed" : "fast", radii_note.c_str(), bytes / 1048576.0, flights, med(e2e), med(sc), med(rc), med(mlan), med(mnet), o.bw, o.rtt, reps, all_ok ? "ok" : "MISMATCH");
    return all_ok ? 0 : 1;
  } catch (Abort& e) { printf("abort: %s\n", e.what()); return 1; }
  catch (std::exception& e) { printf("error: %s\n", e.what()); return 1; }
}
