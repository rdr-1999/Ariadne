// Prints the derived structure of Params for comparison with the reference model (tools/check_params.py).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "../src/params.h"
using namespace ari;
int main(int argc, char** argv) {
  // usage: dump_params d u delta N M full beta lam_link Lam... [R=radii]   (beta/lam_link 0/-1 = default,
  // Lam empty = all; R= a radius set as for bench_protocol's radii=, e.g. R=1-32)
  int d = atoi(argv[1]), u = atoi(argv[2]); uint64_t delta = strtoull(argv[3], 0, 10); long N = atol(argv[4]), M = atol(argv[5]);
  bool full = atoi(argv[6]); int beta = atoi(argv[7]), lam = atoi(argv[8]);
  std::vector<int> Lam; std::vector<uint64_t> R;
  for (int i = 9; i < argc; i++) { if (strncmp(argv[i], "R=", 2) == 0) R = parse_radii(argv[i] + 2, delta); else Lam.push_back(atoi(argv[i])); }
  Params P(d, u, delta, N, M, Lam, beta, lam, full, 1, R);
  printf("beta %d lam_link %d n_c %d f_max %d M_prime %ld n_nodes %d classes %zu dleq %zu\n", P.beta, P.lam_link, P.n_c, P.f_max, P.M_prime, P.n_nodes(), P.classes.size(), P.dleq.size());
  printf("segs"); for (auto& s : P.segs) printf(" %d,%d", s.first, s.second); printf("\n");
  for (auto& n : P.nodes) { printf("node"); for (int x : n.plen) printf(" %d", x); printf(" | %d | %d %d\n", n.parent, n.ej, n.ek); }
  printf("fine"); for (size_t i = 0; i < P.ranks.size(); i++) { printf(" ("); for (int x : P.ranks[i]) printf("%d", x); printf(")%d", P.fine_id[i]); } printf("\n");
  auto e = P.enc(); printf("enc "); for (auto b : e) printf("%02x", b); printf("\n");
}
