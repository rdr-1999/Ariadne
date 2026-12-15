// One Ariadne party talking to the reference model over stdin/stdout (tools/interop.py): proves
// that the C++ messages are byte-compatible with spec v1.1. Messages are hex lines. The config's first
// line ends with the allowed radii (their number, then the radii; 0 for one radius, delta).
#include <iostream>
#include <sstream>
#include "../src/session.h"
using namespace ari;

static Bytes unhex(const std::string& s) { Bytes v(s.size() / 2); for (size_t i = 0; i < v.size(); i++) v[i] = (uint8_t)std::stoi(s.substr(2 * i, 2), nullptr, 16); return v; }
static std::string hex(const Bytes& b) { static const char* d = "0123456789abcdef"; std::string s; s.reserve(2 * b.size()); for (auto x : b) { s += d[x >> 4]; s += d[x & 15]; } return s; }
static Fpp fpp_hex(const std::string& s) { Bytes b = unhex(s); Fpp v; if (!from_bytes(v, b.data())) throw std::runtime_error("bad fpp"); return v; }
static Bytes recv() { std::string l; if (!std::getline(std::cin, l)) throw std::runtime_error("eof"); return unhex(l); }
static void send(const Bytes& b) { std::cout << hex(b) << std::endl; }

int main(int argc, char** argv) {

  if (argc < 2) { fprintf(stderr, "usage: party config\n"); return 2; }
  FILE* f = fopen(argv[1], "r"); if (!f) return 2;
  auto tok = [&]() { char b[200]; if (fscanf(f, "%199s", b) != 1) throw std::runtime_error("config"); return std::string(b); };
  int d = std::stoi(tok()), u = std::stoi(tok()); uint64_t delta = std::stoull(tok()); long N = std::stol(tok()), M = std::stol(tok());
  bool full = std::stoi(tok()); int beta = std::stoi(tok()), lam = std::stoi(tok()), nl = std::stoi(tok());
  std::vector<int> Lam; for (int i = 0; i < nl; i++) Lam.push_back(std::stoi(tok()));
  int nr = std::stoi(tok()); std::vector<uint64_t> R; for (int i = 0; i < nr; i++) R.push_back(std::stoull(tok()));  // allowed radii (0: just delta)
  Params prm(d, u, delta, N, M, Lam, beta, lam, full, 1, R);
  Bytes sid = unhex(tok());
  std::string role = tok();
  long np = std::stol(tok()); std::vector<Pt> pts(np, Pt(d + (role == "S" && prm.var ? 1 : 0)));  // a sender point carries its radius when the radii vary
  for (auto& p : pts) for (auto& x : p) x = std::stoull(tok());
  size_t nv = (size_t)prm.n_inst * prm.n_pos;
  Prg rng;
  try {
    if (role == "S") {
      VoleS v; v.Delta.resize(prm.n_pos); for (auto& x : v.Delta) x = fpp_hex(tok());
      v.K.resize(nv); for (auto& x : v.K) x = fpp_hex(tok());
      Sender S(prm, pts, rng, 2); S.keygen(v);
      send(S.msg1(sid)); send(S.msg3(recv()));
      if (prm.full) send(S.msg5(recv()));
    } else {
      Receiver R(prm, pts, rng, 2);
      R.X.resize(nv); for (auto& x : R.X) x = fpp_hex(tok());
      std::vector<Fpp> Mv(nv); for (auto& x : Mv) x = fpp_hex(tok());
      Bytes m1 = recv(); send(R.msg2(sid, m1, Mv));
      Bytes m3 = recv();
      std::set<std::pair<long, Pt>> out;
      if (prm.full) { send(R.msg4(m3)); out = R.finish(recv()); } else { R.msg4(m3); out = R.finish(Bytes()); }
      for (auto& o : out) { std::cout << "OUT " << o.first; for (auto x : o.second) std::cout << " " << x; std::cout << "\n"; }
      std::cout << "END" << std::endl;
    }
  } catch (Abort& e) { std::cout << "ABORT " << e.what() << std::endl; return 0; }
  return 0;
}
