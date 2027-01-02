// Parameters and the derived public structure of Ariadne (Sections 5-7): covers, segments, the
// instance tree, classes and tree statements. A line-by-line port of the reference model's
// Params class (tools/ref/mfpsi_ref.py), so that the encodings and orderings agree byte for byte.
//
// Radii. Every sender point has a radius from a public set R of allowed radii, with delta = max R.
// R = {delta} (the default) is Ariadne with one radius for every point; there a sender point is
// (q_1, ..., q_d). With more than one radius (Params::var), a sender point is (q_1, ..., q_d, r)
// with r in R, its cover is that of its own ball, its table entries carry r after q, every point
// fills f_max^d slots with f_max the largest cover over all r in R, and the receiver outputs
// (q_1, ..., q_d, r) for every sender point within distance r of one of its points.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace ari {
typedef std::vector<uint64_t> Pt;  // a point of U^d, U = [0, 2^u)

struct Cell { int level; uint64_t prefix; };  // the dyadic interval [prefix 2^level, (prefix+1) 2^level)

// Minimum partition of [a, b] into aligned dyadic blocks with levels in Lam (0 in Lam), in the
// reference model's order (Lemma 5.1 shows it is minimal).
inline std::vector<Cell> min_cover(uint64_t a, uint64_t b, const std::vector<int>& Lam) {
  std::vector<Cell> out;
  if (a == b) { out.push_back({0, a}); return out; }
  int h = 63 - __builtin_clzll(a ^ b);
  uint64_t c = (b >> h) << h;
  int Lmax = Lam.back();
  bool has = std::find(Lam.begin(), Lam.end(), h + 1) != Lam.end();
  if (has && a == c - (1ULL << h) && b == c + (1ULL << h) - 1) { out.push_back({h + 1, a >> (h + 1)}); return out; }
  uint64_t x = c;
  while (x > a) {
    int l = -1;
    for (int v : Lam) if (v < 64 && (1ULL << v) <= x - a) l = std::max(l, v);
    x -= 1ULL << l; out.push_back({l, x >> l});
  }
  uint64_t y = c;
  while (y <= b) {
    int l = -1;
    for (int v : Lam) if (v < 64 && (1ULL << v) <= b - y + 1) l = std::max(l, v);
    out.push_back({l, y >> l});
    y += 1ULL << l;
    if (y == 0) break;  // wrapped past 2^64 - 1
  }
  (void)Lmax;
  return out;
}

inline int f_max_of(uint64_t delta, const std::vector<int>& Lam, int L_top) {
  size_t best = 0;
  for (uint64_t a = 0; a < (1ULL << (L_top + 2)); a++) best = std::max(best, min_cover(a, a + 2 * delta, Lam).size());
  for (uint64_t x = delta; x < 2 * delta; x++) best = std::max(best, min_cover(0, x, Lam).size());
  return (int)best;
}

struct Node { std::vector<int> plen; int parent; int ej, ek; };  // parent -1: the public root (g^z)
struct Class { int j, k; uint32_t pi; };
struct Dleq { int j, k, l, bb; };

struct Params {
  static const int RHO = 16, FIS_B = 8, FIS_T = 13;  // Fischlin: repetitions, zero bits, challenge bits
  static const int TAU = 32, HC = 16;                // tag bytes (256 bits: collision-resistant tags keep the cap M'), edge-hash bytes
  int d, u; uint64_t delta; long N, M; bool full;
  int L_top, m, L_max, n_pos, cw, lam_link, beta, n_c;
  std::vector<uint64_t> radii;  // the allowed radii R, increasing, delta = radii.back()
  bool var = false;              // more than one allowed radius
  int rb = 0;                    // bytes of the radius in a table entry: 0 unless var
  std::vector<int> Lam;
  std::vector<std::pair<int, int>> segs;  // (first bit index t0, width); t0 = 0 is the MSB
  std::vector<Node> nodes;
  std::vector<std::vector<int>> ranks;    // fine nodes, in lookup order
  std::vector<int> fine_id;               // fine_id[rank index] = node id
  std::vector<Class> classes;
  std::vector<Dleq> dleq;
  int f_max; long M_prime; int pay, ub; long n_inst;  // f_max: the largest cover over all r in R

  // w: width of the key groups (Section 6). The positions of one coordinate are cut into groups of w
  // consecutive bits; the group of t has one VOLE key Delta_g, and Delta_t = 2^{e_t} Delta_g with
  // e_t = t0 mod w. w = 1 gives independent keys per position (DDH alone suffices); a larger w needs
  // (2^w - 1)-power DDH but only d * ceil(u / w) VOLE keys.
  int w = 1;
  // The receiver's edge check (Section 7, M4). With edge_fixed, every job of the multi-exponentiation
  // has exactly edge_ch terms and the job list is padded to the largest count that any input can
  // produce, so M4 runs the same vector operations for every input (paper, Section 10.11, "Timing");
  // without it, jobs of up to 64 terms follow the classes, which is slightly faster on spread-out
  // inputs but makes M4's duration depend on how the receiver's points spread over the classes.
  bool edge_fixed = true; int edge_ch = 16;
  // The sender's table (Section 7, M5). With table_fixed, every sender point fills f_max^d slots and
  // every slot costs one fixed-base exponentiation and one hash, so M5 runs the same operations for
  // every input (paper, Section 10.11, "Timing"); without it, the sender computes one exponentiation per
  // distinct cell and one hash per entry of its covers, so M5's duration depends on how the
  // sender's points sit relative to the dyadic grid (9 to 49 cells per point at d = 2, delta = 32).
  bool table_fixed = true;
  int groups_per_coord() const { return (u + w - 1) / w; }
  int n_groups() const { return d * groups_per_coord(); }
  int group_of(int t) const { return (t / u) * groups_per_coord() + (t % u) / w; }
  int expo_of(int t) const { return (t % u) % w; }
  std::vector<int> group_positions(int g) const {  // positions of group g, in increasing order
    int j = g / groups_per_coord(), k = g % groups_per_coord();
    std::vector<int> r;
    for (int t0 = k * w; t0 < std::min(u, (k + 1) * w); t0++) r.push_back(pos(t0, j));
    return r;
  }

  Params(int d_, int u_, uint64_t delta_, long N_, long M_, std::vector<int> Lam_ = {}, int beta_ = 0, int lam_link_ = -1, bool full_ = true, int w_ = 1,
         std::vector<uint64_t> radii_ = {})
      : d(d_), u(u_), delta(delta_), N(N_), M(M_), full(full_) {
    if (!(d >= 1 && u >= 1 && u <= 64 && delta >= 1 && (u == 64 || 2 * delta + 1 < (1ULL << u)) && N >= 1 && M >= 1)) throw std::invalid_argument("bad parameters");
    if (w_ < 1 || w_ > u) throw std::invalid_argument("bad key-group width");
    w = w_;
    std::sort(radii_.begin(), radii_.end()); radii_.erase(std::unique(radii_.begin(), radii_.end()), radii_.end());
    if (radii_.empty()) radii_.push_back(delta);
    if (radii_.back() != delta) throw std::invalid_argument("the largest allowed radius must be delta");
    if (radii_.size() > 65535) throw std::invalid_argument("too many allowed radii");
    radii = radii_; var = radii.size() > 1;
    rb = var ? (64 - __builtin_clzll(delta) + 7) / 8 : 0;
    L_top = 63 - __builtin_clzll(2 * delta + 1);
    if (Lam_.empty()) for (int l = 0; l <= L_top; l++) Lam_.push_back(l);
    std::sort(Lam_.begin(), Lam_.end()); Lam_.erase(std::unique(Lam_.begin(), Lam_.end()), Lam_.end());
    if (Lam_[0] != 0 || Lam_.back() > L_top) throw std::invalid_argument("bad level set");
    Lam = Lam_; m = (int)Lam.size(); L_max = Lam.back();
    n_pos = d * u;
    cw = u - L_max;
    lam_link = lam_link_ >= 0 ? lam_link_ : 40 + (int)std::ceil(std::log2((double)n_pos) - 1e-12);
    if (!full) lam_link = 0;
    if (beta_ <= 0) {
      double bestv = 0; int bestb = 0;
      for (int b = 1; b <= cw; b++) {
        double v = (double)((cw + b - 1) / b) * (1.6 * (double)N + 5.2 * std::ldexp(1.0, b));
        if (bestb == 0 || v < bestv) { bestv = v; bestb = b; }
      }
      beta_ = bestb;
    }
    beta = beta_;
    n_c = (cw + beta - 1) / beta;
    for (int b = 0; b < n_c; b++) segs.push_back({b * beta, std::min(beta, cw - b * beta)});
    for (int kk = m - 2; kk >= 0; kk--) segs.push_back({u - Lam[kk + 1], Lam[kk + 1] - Lam[kk]});
    int top = -1;
    if (full) {
      std::vector<int> plen(d, 0); int prev = -1;
      for (int j = 0; j < d; j++)
        for (int b = 0; b < n_c; b++) {
          plen[j] = segs[b].first + segs[b].second;
          nodes.push_back({plen, prev, j, b});
          prev = (int)nodes.size() - 1;
        }
      top = prev;
    }
    // ranks: all r in [m]^d, sorted by idx(r) = sum (m-1-r_j) m^(d-1-j)
    long cnt = 1; for (int j = 0; j < d; j++) cnt *= m;
    ranks.resize(cnt); fine_id.assign(cnt, -1);
    for (long id = 0; id < cnt; id++) {
      std::vector<int> r(d); long v = id;
      for (int j = d - 1; j >= 0; j--) { r[j] = (m - 1) - (int)(v % m); v /= m; }
      ranks[id] = r;
    }
    for (long id = 0; id < cnt; id++) {
      const std::vector<int>& r = ranks[id];
      if (full && id == 0) { fine_id[id] = top; continue; }
      std::vector<int> plen(d);
      for (int j = 0; j < d; j++) plen[j] = u - Lam[r[j]];
      if (full) {
        int js = -1; for (int j = 0; j < d; j++) if (r[j] < m - 1) js = j;
        std::vector<int> pr = r; pr[js] += 1;
        nodes.push_back({plen, fine_id[rank_index(pr)], js, n_c + (m - 2 - r[js])});
      } else {
        nodes.push_back({plen, -2, -1, -1});
      }
      fine_id[id] = (int)nodes.size() - 1;
    }
    if (full) {
      for (int j = 0; j < d; j++) for (int kk = 0; kk < (int)segs.size(); kk++) for (uint32_t pi = 0; pi < (1u << segs[kk].second); pi++) classes.push_back({j, kk, pi});
      for (int j = 0; j < d; j++) for (int kk = 0; kk < (int)segs.size(); kk++) for (int l = 1; l < segs[kk].second; l++) for (int bb = 0; bb < 2; bb++) dleq.push_back({j, kk, l, bb});
    }
    if ((double)radii.size() * std::ldexp(1.0, L_top + 2) > 1e9) throw std::invalid_argument("radius set too large to bound its covers");
    f_max = 0;
    for (uint64_t r : radii) f_max = std::max(f_max, f_max_of(r, Lam, L_top));
    M_prime = M; for (int j = 0; j < d; j++) M_prime *= f_max;
    pay = (d * u + 7) / 8; ub = (u + 7) / 8;
    if (TAU + pay + rb > 136) throw std::invalid_argument("points too long for a table entry");
    n_inst = N + lam_link + 1;
  }
  long rank_index(const std::vector<int>& r) const {  // inverse of ranks[]
    long id = 0; for (int j = 0; j < d; j++) id = id * m + (m - 1 - r[j]); return id;
  }
  int n_nodes() const { return (int)nodes.size(); }
  int pos(int t0, int j) const { return j * u + t0; }
  uint64_t umax() const { return u == 64 ? ~0ULL : (1ULL << u) - 1; }
  uint32_t seg_pattern(uint64_t x, int kk) const {
    int st = segs[kk].first, w = segs[kk].second;
    return (uint32_t)((x >> (u - st - w)) & ((1ULL << w) - 1));
  }
  uint64_t bit_of(uint64_t x, int t0) const { return (x >> (u - 1 - t0)) & 1; }  // t0 = 0 is the MSB
  int class_index(int j, int kk, uint32_t pi) const {
    long base = 0;
    for (int jj = 0; jj < d; jj++) for (int k2 = 0; k2 < (int)segs.size(); k2++) {
      if (jj == j && k2 == kk) return (int)(base + pi);
      base += 1L << segs[k2].second;
    }
    return -1;
  }
  // encodings
  std::vector<uint8_t> enc() const {
    std::vector<uint8_t> e = {'M', 'F', 'P', 'S', 'I', '-', 'v', '1', (uint8_t)d, (uint8_t)u};
    for (int i = 7; i >= 0; i--) e.push_back((uint8_t)(delta >> (8 * i)));
    for (int i = 3; i >= 0; i--) e.push_back((uint8_t)((uint64_t)N >> (8 * i)));
    for (int i = 3; i >= 0; i--) e.push_back((uint8_t)((uint64_t)M >> (8 * i)));
    e.push_back((uint8_t)m); for (int l : Lam) e.push_back((uint8_t)l);
    e.push_back((uint8_t)beta); e.push_back((uint8_t)lam_link); e.push_back((uint8_t)full);
    if (w != 1) e.push_back((uint8_t)w);  // spec v1.2: the key-group width, when it is not 1
    if (var) {  // spec v1.3: the allowed radii, when there are several: 'R', their number, each in 8 bytes
      e.push_back('R'); e.push_back((uint8_t)(radii.size() >> 8)); e.push_back((uint8_t)radii.size());
      for (uint64_t r : radii) for (int i = 7; i >= 0; i--) e.push_back((uint8_t)(r >> (8 * i)));
    }
    return e;
  }
  int pl() const { return pay + rb; }  // payload bytes of a table entry: the point, then its radius
  bool in_R(uint64_t r) const { return std::binary_search(radii.begin(), radii.end(), r); }
  uint64_t radius_of(const Pt& q) const { return var ? q[d] : delta; }  // of a sender point
  // payload: enc_q, then the radius in rb bytes (big-endian) when var
  void enc_payload(uint8_t* out, const uint64_t* pt, uint64_t r) const {
    enc_q(out, pt);
    for (int i = 0; i < rb; i++) out[pay + i] = (uint8_t)(r >> (8 * (rb - 1 - i)));
  }
  bool dec_payload(uint64_t* pt, uint64_t& r, const uint8_t* in) const {
    if (!dec_q(pt, in)) return false;
    r = delta;
    if (var) { r = 0; for (int i = 0; i < rb; i++) r = (r << 8) | in[pay + i]; }
    return true;
  }
  std::string radii_str() const {  // e.g. "1-32" or "8,16,32"
    std::string s;
    for (size_t i = 0; i < radii.size();) {
      size_t k = i; while (k + 1 < radii.size() && radii[k + 1] == radii[k] + 1) k++;
      if (!s.empty()) s += ",";
      s += std::to_string(radii[i]); if (k > i) s += "-" + std::to_string(radii[k]);
      i = k + 1;
    }
    return s;
  }
  size_t enc_P_len() const { return (size_t)d + (size_t)d * ub; }
  void enc_P(uint8_t* out, const int* levels, const uint64_t* prefs) const {
    for (int j = 0; j < d; j++) out[j] = (uint8_t)levels[j];
    for (int j = 0; j < d; j++) for (int i = 0; i < ub; i++) out[d + j * ub + i] = (uint8_t)(prefs[j] >> (8 * (ub - 1 - i)));
  }
  void enc_q(uint8_t* out, const uint64_t* pt) const {  // the u-bit coordinates concatenated, big-endian, pay bytes
    memset(out, 0, (size_t)pay);
    int bitpos = pay * 8 - d * u;  // leading zero bits
    for (int j = 0; j < d; j++)
      for (int t = u - 1; t >= 0; t--, bitpos++)
        if ((pt[j] >> t) & 1) out[bitpos >> 3] |= (uint8_t)(0x80 >> (bitpos & 7));
  }
  bool dec_q(uint64_t* pt, const uint8_t* in) const {
    int lead = pay * 8 - d * u;
    for (int b = 0; b < lead; b++) if (in[b >> 3] & (0x80 >> (b & 7))) return false;
    int bitpos = lead;
    for (int j = 0; j < d; j++) {
      uint64_t v = 0;
      for (int t = 0; t < u; t++, bitpos++) v = (v << 1) | ((in[bitpos >> 3] >> (7 - (bitpos & 7))) & 1);
      pt[j] = v;
    }
    return true;
  }
  void enc_c(uint8_t* out, const Class& c) const {
    out[0] = (uint8_t)c.j; out[1] = (uint8_t)(c.k >> 8); out[2] = (uint8_t)c.k;
    out[3] = (uint8_t)(c.pi >> 24); out[4] = (uint8_t)(c.pi >> 16); out[5] = (uint8_t)(c.pi >> 8); out[6] = (uint8_t)c.pi;
  }
  // the cover of a sender point with radius r: per coordinate, the minimum cover of its interval
  // clipped to U
  std::vector<std::vector<Cell>> covers(const uint64_t* q, uint64_t r) const {
    std::vector<std::vector<Cell>> cv(d);
    for (int j = 0; j < d; j++) {
      uint64_t lo = q[j] >= r ? q[j] - r : 0;
      uint64_t hi = (umax() - q[j] >= r) ? q[j] + r : umax();
      cv[j] = min_cover(lo, hi, Lam);
    }
    return cv;
  }
  std::vector<std::vector<Cell>> covers(const uint64_t* q) const { return covers(q, delta); }
  std::string describe() const {
    char b[256];
    snprintf(b, sizeof b, "d=%d u=%d delta=%llu N=%ld M=%ld Lam={%d..%d}(m=%d) beta=%d lam_link=%d f=%d M'=%ld nodes=%d classes=%zu w=%d",
             d, u, (unsigned long long)delta, N, M, Lam.front(), Lam.back(), m, beta, lam_link, f_max, M_prime, n_nodes(), classes.size(), w);
    return var ? std::string(b) + " R={" + radii_str() + "}" : std::string(b);
  }
};
// a radius set from the command line: "fixed" (just delta), "all" (1, ..., delta), or a list of radii
// and ranges such as "8,16,32" or "1-4,8,16-32"
inline std::vector<uint64_t> parse_radii(const std::string& spec, uint64_t delta) {
  std::vector<uint64_t> R;
  if (spec.empty() || spec == "fixed") return R;
  if (spec == "all") { for (uint64_t r = 1; r <= delta; r++) R.push_back(r); return R; }
  size_t p = 0;
  while (p < spec.size()) {
    size_t q = spec.find(',', p); std::string part = spec.substr(p, q == std::string::npos ? std::string::npos : q - p);
    size_t dash = part.find('-');
    uint64_t a = std::stoull(part), b = dash == std::string::npos ? a : std::stoull(part.substr(dash + 1));
    if (b < a || b - a > 1000000) throw std::invalid_argument("bad radius range");
    for (uint64_t r = a; r <= b; r++) R.push_back(r);
    if (q == std::string::npos) break;
    p = q + 1;
  }
  return R;
}
inline uint64_t linf(const uint64_t* a, const uint64_t* b, int d) {
  uint64_t m = 0;
  for (int j = 0; j < d; j++) m = std::max(m, a[j] > b[j] ? a[j] - b[j] : b[j] - a[j]);
  return m;
}
}  // namespace ari
