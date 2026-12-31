#ifndef HMATRIX_HPP_INCLUDED
#define HMATRIX_HPP_INCLUDED
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <unistd.h>
#include "elastic.hpp"

// Operators that take long to make can be kept in a directory (key `cache` of planar3d) for the next run with the same geometry: a file per operator, named by a hash of what it is made from
inline std::string &cacheDir() { static std::string d; return d; }
struct Hash { uint64_t a = 14695981039346656037ULL, b = 1099511628211ULL; void add(const void *p, size_t n) { const unsigned char *c = (const unsigned char *)p; for (size_t i = 0; i < n; i++) { a = (a ^ c[i])*1099511628211ULL; b = (b + c[i] + 1)*6364136223846793005ULL; b ^= b >> 29; } } void add(double x) { add(&x, 8); } void add(const vec &v) { add((double)v.size()); add(v.data(), 8*v.size()); }
  std::string file(const char *kind) const { char w[80]; snprintf(w, sizeof w, "/%s_%016llx%016llx.bin", kind, (unsigned long long)a, (unsigned long long)b); return cacheDir() + w; } };
struct Kept                                                 // whole or not at all: written beside it and renamed
{
  static bool read(const std::string &file, const std::function<bool(FILE *)> &get) { if (cacheDir().empty()) return false; FILE *f = fopen(file.c_str(), "rb"); if (!f) return false; const bool ok = get(f) && fgetc(f) == EOF; fclose(f); return ok; }
  static void write(const std::string &file, const std::function<bool(FILE *)> &put) { if (cacheDir().empty()) return; const std::string t = file + "." + std::to_string(getpid()); FILE *f = fopen(t.c_str(), "wb"); if (!f) return; const bool ok = put(f); if (fclose(f) == 0 && ok) rename(t.c_str(), file.c_str()); else remove(t.c_str()); }
};

// Elements in space: centres and radii (km)
struct Cloud { vec p, r; int n() const { return r.size(); } void add(double x, double y, double z, double radius) { p.push_back(x); p.push_back(y); p.push_back(z); r.push_back(radius); } };

/*
 * y += K x between elements at any place and in any direction: K[(i, a), (j, b)] is the value a (of mr) at receiver i from the source j of kind b (of ms). Vectors go kind by
 * kind: x[b*n + j], y[a*m + i]. A hierarchical matrix: both clouds are halved into trees of boxes; two boxes whose smaller size is below eta times their distance make a block
 * that is compressed to A B^T by adaptive cross approximation, and boxes that are too close are halved until they have no more than leaf elements and are kept in full (or, with
 * squeeze, compressed too where that helps: for kernels without a peak at short distance). The
 * error allowed per entry is a fraction tol of the block's root mean square entry, or of the typical one of the whole matrix where that is larger, or floor if that is larger still.
 */
class HMatrix
{
public:
  typedef std::function<void(int, int, double *)> Pair;    // receiver i, source j, k[a*ms + b]

private:
  struct Node { int begin, end, kid; double lo[3], hi[3]; double size() const { return sqrt(pow(hi[0]-lo[0], 2) + pow(hi[1]-lo[1], 2) + pow(hi[2]-lo[2], 2)); } };   // kid: the first of two children, -1: none
  struct Tree { std::vector<int> order; std::vector<Node> node; };
  struct Block { int r, s, rank; fvec A, B; };             // rank -1: A is the full block, column by column
  int _mr, _ms, _m, _n, _leaf; double _eta; Tree _R, _S; std::vector<Block> _b;

  void grow(const Cloud &c, Tree &t) const {
    t.order.resize(c.n()); for (int i = 0; i < c.n(); i++) t.order[i] = i;
    t.node.assign(1, box(c, t, 0, c.n()));
    for (size_t k = 0; k < t.node.size(); k++) { const Node a = t.node[k]; if (a.end - a.begin <= _leaf) continue; int d = 0; for (int e = 1; e < 3; e++) if (a.hi[e] - a.lo[e] > a.hi[d] - a.lo[d]) d = e;
      const int mid = (a.begin + a.end)/2; std::nth_element(t.order.begin() + a.begin, t.order.begin() + mid, t.order.begin() + a.end, [&](int p, int q) { const double u = c.p[3*p + d], v = c.p[3*q + d]; return u < v || (u == v && p < q); });
      std::sort(t.order.begin() + a.begin, t.order.begin() + mid); std::sort(t.order.begin() + mid, t.order.begin() + a.end);
      t.node[k].kid = t.node.size(); t.node.push_back(box(c, t, a.begin, mid)); t.node.push_back(box(c, t, mid, a.end)); } }
  static Node box(const Cloud &c, const Tree &t, int b, int e) { Node k; k.begin = b; k.end = e; k.kid = -1; for (int d = 0; d < 3; d++) { k.lo[d] = 1e99; k.hi[d] = -1e99; for (int i = b; i < e; i++) { const int j = t.order[i]; k.lo[d] = std::min(k.lo[d], c.p[3*j + d] - c.r[j]); k.hi[d] = std::max(k.hi[d], c.p[3*j + d] + c.r[j]); } } return k; }
  static double gap(const Node &a, const Node &b) { double d2 = 0; for (int d = 0; d < 3; d++) d2 += pow(std::max(0., std::max(a.lo[d] - b.hi[d], b.lo[d] - a.hi[d])), 2); return sqrt(d2); }
  void divide(int r, int s) {
    const Node &a = _R.node[r], &b = _S.node[s]; const double d2 = pow(gap(a, b), 2);
    const double la = a.size(), lb = b.size(); if (std::min(la, lb) <= _eta*sqrt(d2) && d2 > 0) { _b.push_back({r, s, 0, {}, {}}); return; }
    const bool ha = a.kid >= 0 && (la >= .7*lb || b.kid < 0), hb = b.kid >= 0 && (lb >= .7*la || a.kid < 0); if (!ha && !hb) { _b.push_back({r, s, -1, {}, {}}); return; }
    const int ka = a.kid, kb = b.kid; for (int i = 0; i < (ha ? 2 : 1); i++) for (int j = 0; j < (hb ? 2 : 1); j++) divide(ha ? ka + i : r, hb ? kb + j : s); }

  void fill(const Pair &f, Block &b) const {
    const Node &R = _R.node[b.r], &S = _S.node[b.s]; const int m = R.end - R.begin, n = S.end - S.begin, M = _mr*m; b.A.resize((size_t)M*_ms*n); vec k(_mr*_ms);
    for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) { f(_R.order[R.begin + i], _S.order[S.begin + j], k.data()); for (int a = 0; a < _mr; a++) for (int c = 0; c < _ms; c++) b.A[(size_t)(c*n + j)*M + a*m + i] = (float)k[a*_ms + c]; } }

  // Adaptive cross approximation with partial pivoting, one scalar row and column at a time; an evaluation gives all kinds at once, so rows and columns of the same elements are kept.
  // It stops when three terms in a row and some rows picked at random are below the error allowed.
  void compress(const Pair &f, Block &b, double allowed) const {
    const Node &R = _R.node[b.r], &S = _S.node[b.s]; const int m = R.end - R.begin, n = S.end - S.begin, M = _mr*m, N = _ms*n; const double small2 = allowed*allowed*M*N; std::map<int, vec> rows, cols; vec k(_mr*_ms), A, B;
    auto row = [&](int r, vec &a) { const int i = r % m; vec &v = rows[i]; if (v.empty()) { v.resize((size_t)_mr*N); for (int j = 0; j < n; j++) { f(_R.order[R.begin + i], _S.order[S.begin + j], k.data()); for (int p = 0; p < _mr; p++) for (int c = 0; c < _ms; c++) v[(size_t)p*N + c*n + j] = k[p*_ms + c]; } }
      std::copy(v.begin() + (size_t)(r/m)*N, v.begin() + (size_t)(r/m + 1)*N, a.begin()); for (int l = 0; l < b.rank; l++) { const double g = A[(size_t)l*M + r], *q = &B[(size_t)l*N]; for (int j = 0; j < N; j++) a[j] -= g*q[j]; } };
    auto col = [&](int s, vec &c) { const int j = s % n; vec &v = cols[j]; if (v.empty()) { v.resize((size_t)_ms*M); for (int i = 0; i < m; i++) { f(_R.order[R.begin + i], _S.order[S.begin + j], k.data()); for (int p = 0; p < _mr; p++) for (int q = 0; q < _ms; q++) v[(size_t)q*M + p*m + i] = k[p*_ms + q]; } }
      std::copy(v.begin() + (size_t)(s/n)*M, v.begin() + (size_t)(s/n + 1)*M, c.begin()); for (int l = 0; l < b.rank; l++) { const double g = B[(size_t)l*N + s], *q = &A[(size_t)l*M]; for (int i = 0; i < M; i++) c[i] -= g*q[i]; } };
    std::vector<char> usedR(M, 0), usedC(N, 0); vec a(N), c(M, 0.); int r = m/2, small = 0; unsigned long long seed = 1;
    while (b.rank < std::min(M, N)) {
      row(r, a); usedR[r] = 1; int s = -1; for (int j = 0; j < N; j++) if (!usedC[j] && (s < 0 || fabs(a[j]) > fabs(a[s]))) s = j;
      if (s < 0) break;
      if (fabs(a[s]) > 1e-300) {
        const double piv = a[s]; for (double &x : a) x /= piv; usedC[s] = 1; col(s, c); double na = 0, nc = 0; for (double x : a) na += x*x; for (double x : c) nc += x*x;
        A.insert(A.end(), c.begin(), c.end()); B.insert(B.end(), a.begin(), a.end()); b.rank++; small = na*nc < small2 ? small + 1 : 0;
        if ((size_t)b.rank*(M + N) > (size_t)M*N) { b.rank = -1; fill(f, b); return; }   // not worth it
        if (small >= 3) { double worst = 0, sum = 0; int at = -1, count = 0; vec e(N);
          for (int t = 0; t < 12; t++) { seed = seed*6364136223846793005ULL + 1442695040888963407ULL; const int i = (int)((seed >> 33) % M); if (usedR[i]) continue; row(i, e); double q = 0; for (double x : e) q += x*x; sum += q; count++; if (q > worst) { worst = q; at = i; } }
          if (count == 0 || sum/count*M < small2) break;
          small = 0; r = at; continue; } }
      r = -1; for (int i = 0; i < M; i++) if (!usedR[i] && (r < 0 || fabs(c[i]) > fabs(c[r]))) r = i;
      if (r < 0) break; }
    b.A.assign(A.begin(), A.end()); b.B.assign(B.begin(), B.end()); }

public:
  HMatrix(const Cloud &R, const Cloud &S, int mr, int ms, const Pair &f, double tol = 1e-3, double eta = 1.5, int leaf = 40, double floor = 0, bool squeeze = false) : _mr(mr), _ms(ms), _m(R.n()), _n(S.n()), _leaf(leaf), _eta(eta) {
    if (!_m || !_n) return;
    grow(R, _R); grow(S, _S); divide(0, 0); auto cost = [&](const Block &b) { const Node &p = _R.node[b.r], &q = _S.node[b.s]; const double m = p.end - p.begin, n = q.end - q.begin; return b.rank < 0 ? m*n : 30*(m + n); };
    std::sort(_b.begin(), _b.end(), [&](const Block &p, const Block &q) { const double u = cost(p), v = cost(q); return u > v || (u == v && (p.r < q.r || (p.r == q.r && p.s < q.s))); });
    std::string file; if (!cacheDir().empty() && (double)_m*_n > 1e4) { Hash h; for (const vec *v : {&R.p, &R.r, &S.p, &S.r}) h.add(*v); for (double x : {(double)mr, (double)ms, tol, eta, (double)leaf, floor, (double)squeeze}) h.add(x); vec k(mr*ms); unsigned long long seed = 7;   // the kernel itself: some of its values
      for (int t = 0; t < 200; t++) { seed = seed*6364136223846793005ULL + 1442695040888963407ULL; f((int)((seed >> 33) % _m), (int)((seed >> 21) % _n), k.data()); h.add(k); } file = h.file("matrix"); }
    if (!file.empty() && Kept::read(file, [&](FILE *q) { for (Block &b : _b) { int z[3]; if (fread(z, 4, 3, q) != 3 || z[1] < 0 || z[2] < 0) return false; b.rank = z[0]; b.A.resize(z[1]); b.B.resize(z[2]); if (fread(b.A.data(), 4, z[1], q) != (size_t)z[1] || fread(b.B.data(), 4, z[2], q) != (size_t)z[2]) return false; } return true; })) return;
    if (!file.empty()) for (Block &b : _b) { const Node &p = _R.node[b.r], &q = _S.node[b.s]; if (b.rank >= 0 || !b.A.empty()) { b.rank = std::min(p.size(), q.size()) <= _eta*gap(p, q) && gap(p, q) > 0 ? 0 : -1; b.A.clear(); b.B.clear(); } }   // a file that broke off: as if there were none
    vec rms(_b.size(), 0.); vec k(mr*ms); for (size_t t = 0; t < _b.size(); t++) { const Node &p = _R.node[_b[t].r], &q = _S.node[_b[t].s]; for (int c = 0; c < 9; c++) { f(_R.order[p.begin + (p.end - p.begin - 1)*(c % 3)/2], _S.order[q.begin + (q.end - q.begin - 1)*(c/3)/2], k.data()); for (double x : k) rms[t] += x*x/9/(mr*ms); } rms[t] = sqrt(rms[t]); }
    std::vector<int> o(_b.size()); for (size_t t = 0; t < o.size(); t++) o[t] = t; std::sort(o.begin(), o.end(), [&](int p, int q) { return rms[p] < rms[q]; }); double typical = 0, sum = 0;   // the median over all entries
    for (int t : o) { const Node &p = _R.node[_b[t].r], &q = _S.node[_b[t].s]; sum += (double)(p.end - p.begin)*(q.end - q.begin); typical = rms[t]; if (sum > .5*_m*_n) break; }
    parfor(nThreads(), [&](int p, int q) { for (int w = p; w < q; w++) for (size_t t = w; t < _b.size(); t += nThreads()) { if (_b[t].rank < 0 && squeeze) _b[t].rank = 0; if (_b[t].rank < 0) fill(f, _b[t]); else compress(f, _b[t], std::max(floor, tol*std::max(typical, rms[t]))); } });
    if (!file.empty()) Kept::write(file, [&](FILE *q) { bool ok = true; for (const Block &b : _b) { const int z[3] = {b.rank, (int)b.A.size(), (int)b.B.size()}; ok = ok && fwrite(z, 4, 3, q) == 3 && fwrite(b.A.data(), 4, b.A.size(), q) == b.A.size() && fwrite(b.B.data(), 4, b.B.size(), q) == b.B.size(); } return ok; }); }
  double megabytes() const { double s = 0; for (const Block &b : _b) s += 4e-6*(b.A.size() + b.B.size()); return s; }
  int blocks() const { return _b.size(); }
  int rank() const { int s = 0; for (const Block &b : _b) s = std::max(s, b.rank); return s; }

  void apply(const double *x, double *y) const { product(false, _R, _S, _mr, _ms, _m, _n, x, y); }
  void applyT(const double *y, double *x) const { product(true, _S, _R, _ms, _mr, _n, _m, y, x); }        // x += K^T y

private:
  void product(bool T, const Tree &R, const Tree &S, int mr, int ms, int m, int n, const double *x, double *y) const {
    if (!m || !n) return;
    fvec in((size_t)ms*n), out((size_t)mr*m, 0.f); for (int b = 0; b < ms; b++) for (int j = 0; j < n; j++) in[(size_t)b*n + j] = (float)x[(size_t)b*n + S.order[j]];
    std::vector<fvec> part(_b.size());                     // blocks into their own results, then added in order: the sum does not depend on the threads
    parfor(nThreads(), [&](int p, int q) { fvec u, c; for (int w = p; w < q; w++) for (size_t t = w; t < _b.size(); t += nThreads()) { const Block &b = _b[t]; if (!b.rank) continue; const Node &r = R.node[T ? b.s : b.r], &s = S.node[T ? b.r : b.s]; const int lr = r.end - r.begin, ls = s.end - s.begin, M = mr*lr, N = ms*ls;
        u.resize(N); for (int a = 0; a < ms; a++) std::copy(&in[(size_t)a*n + s.begin], &in[(size_t)a*n + s.begin] + ls, &u[a*ls]);
        part[t].resize(M); if (b.rank < 0) cblas_sgemv(CblasColMajor, T ? CblasTrans : CblasNoTrans, T ? N : M, T ? M : N, 1.f, b.A.data(), T ? N : M, u.data(), 1, 0.f, part[t].data(), 1);
        else { const fvec &P = T ? b.B : b.A, &Q = T ? b.A : b.B; c.resize(b.rank); cblas_sgemv(CblasColMajor, CblasTrans, N, b.rank, 1.f, Q.data(), N, u.data(), 1, 0.f, c.data(), 1); cblas_sgemv(CblasColMajor, CblasNoTrans, M, b.rank, 1.f, P.data(), M, c.data(), 1, 0.f, part[t].data(), 1); } } });
    for (size_t t = 0; t < _b.size(); t++) { const Block &b = _b[t]; if (!b.rank) continue; const Node &r = R.node[T ? b.s : b.r]; const int lr = r.end - r.begin; for (int a = 0; a < mr; a++) { float *o = &out[(size_t)a*m + r.begin]; const float *v = &part[t][a*lr]; for (int i = 0; i < lr; i++) o[i] += v[i]; } }
    for (int a = 0; a < mr; a++) for (int i = 0; i < m; i++) y[(size_t)a*m + R.order[i]] += out[(size_t)a*m + i]; }
};
#endif
