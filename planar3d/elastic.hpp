#ifndef ELASTIC_HPP_INCLUDED
#define ELASTIC_HPP_INCLUDED
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>
#include "okada.hpp"
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif

/*
 * Stress on flat faults from strike-parallel slip on them, in an elastic half-space.
 *
 * Units: km, m of slip, GPa, so that stress comes out in MPa. Global frame: x along the plate motion,
 * y to its left, z up. Slip > 0 is right-lateral. Shear traction > 0 drives right-lateral slip, and the
 * normal stress is positive in compression.
 *
 * A fault's effect on itself depends on the distance along strike only (a convolution, done by FFT) but on
 * both depths (a dense matrix per wavenumber). Its effect on another fault, kilometres away, is smooth: it is
 * evaluated between a few nodes of the two, in compressed blocks, and interpolated.
 */
typedef std::vector<double> vec;
typedef std::vector<float> fvec;                          // the stored matrices: they act on slip rates, where 1e-7 is far below the other errors
inline int &nThreads() { static int n = 1; return n; }

// f(begin, end) over 0..n-1, on nThreads() threads
template <class F> void parfor(int n, F f)
{
  const int nt = std::min(nThreads(), n);
  if (nt <= 1) { f(0, n); return; }
  std::vector<std::thread> th;
  for (int t = 1; t < nt; t++) th.emplace_back([=] { f((int)((long)n*t/nt), (int)((long)n*(t + 1)/nt)); });
  f(0, (int)((long)n/nt));
  for (auto &t : th) t.join();
}

// Real FFT of length n = 2^m >= 2: spectrum in re, im [0 .. n/2]
class RealFFT
{
  int _n;
#ifdef __APPLE__
  int _lg; FFTSetupD _s;
#else
  vec _c, _si;
#endif
public:
  explicit RealFFT(int n) : _n(n) {
#ifdef __APPLE__
    _lg = (int)std::lround(std::log2(n)); _s = vDSP_create_fftsetupD(_lg, kFFTRadix2);
#else
    _c.resize(n/2); _si.resize(n/2); for (int i = 0; i < n/2; i++) { _c[i] = cos(2*M_PI*i/n); _si[i] = -sin(2*M_PI*i/n); }
#endif
  }
#ifdef __APPLE__
  ~RealFFT() { vDSP_destroy_fftsetupD(_s); }
#endif
  RealFFT(const RealFFT &) = delete; RealFFT &operator=(const RealFFT &) = delete;

#ifndef __APPLE__
  void complexFFT(vec &a, vec &b, int sign) const {
    for (int i = 1, j = 0; i < _n; i++) { int bit = _n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; if (i < j) { std::swap(a[i], a[j]); std::swap(b[i], b[j]); } }
    for (int len = 2; len <= _n; len <<= 1) for (int i = 0; i < _n; i += len) for (int k = 0; k < len/2; k++) {
      const double c = _c[k*(_n/len)], s = sign*_si[k*(_n/len)]; const int u = i + k, v = u + len/2;
      const double x = a[v]*c - b[v]*s, y = a[v]*s + b[v]*c; a[v] = a[u] - x; b[v] = b[u] - y; a[u] += x; b[u] += y; }
  }
#endif
  void forward(const double *in, double *re, double *im) const {
#ifdef __APPLE__
    DSPDoubleSplitComplex z = {re, im};
    vDSP_ctozD((const DSPDoubleComplex *)in, 2, &z, 1, _n/2); vDSP_fft_zripD(_s, &z, 1, _lg, kFFTDirection_Forward);
    re[_n/2] = 0.5*im[0]; im[_n/2] = 0; re[0] *= 0.5; im[0] = 0;
    for (int k = 1; k < _n/2; k++) { re[k] *= 0.5; im[k] *= 0.5; }
#else
    vec a(in, in + _n), b(_n, 0.); complexFFT(a, b, 1); for (int k = 0; k <= _n/2; k++) { re[k] = a[k]; im[k] = b[k]; }
#endif
  }
  void inverse(double *re, double *im, double *out) const {   // overwrites re, im
#ifdef __APPLE__
    im[0] = re[_n/2]; DSPDoubleSplitComplex z = {re, im}; vDSP_fft_zripD(_s, &z, 1, _lg, kFFTDirection_Inverse);
    vDSP_ztocD(&z, 1, (DSPDoubleComplex *)out, 2, _n/2); for (int i = 0; i < _n; i++) out[i] /= _n;
#else
    vec a(_n), b(_n); for (int k = 0; k <= _n/2; k++) { a[k] = re[k]; b[k] = im[k]; if (k && k < _n/2) { a[_n-k] = re[k]; b[_n-k] = -im[k]; } }
    complexFFT(a, b, -1); for (int i = 0; i < _n; i++) out[i] = a[i]/_n;
#endif
  }
};

static const double ENDLESS = 5e4;                        // km from the middle of a fault: where a row that stands for one without end stops
struct Elasticity { double mu, nu; double lambda() const { return 2*mu*nu/(1 - 2*nu); } double alpha() const { return (lambda() + mu)/(lambda() + 2*mu); } };

struct Frame { double x, y, t[2], n[3]; };                 // a point of the top edge (km), the strike and the normal there

struct Fault
{
  std::string name;
  double x0 = 0, y0 = 0, top = 0, strike = 0, dip = 90;   // km, degrees; (x0, y0) is the middle of the top edge, strike counterclockwise from x, dip to the right of strike
  int    nx = 0, nz = 0, first = 0;                       // cells along strike and down dip; index of the first cell in vectors over all faults
  double dx = 0;
  vec    ze, zc;                                          // down-dip distance (km) of the rows' edges (nz + 1) and centres
  double t[3], n[3], sd, cd;
  std::vector<Frame> col;                                 // the middle of every column of cells; a curved fault is a chain of flat strips, one per column
  // A curved fault that dips: its surface runs parallel to the trace, farther to the right of it with depth, so round a bend its cells get longer (a turn to the left) or shorter: by 1 + turn per km x distance to the right.
  // With their own lengths the cells still join, but for wedges a few metres wide where the strikes of two columns differ.
  vec    wide; double w(int i, int r) const { return wide.empty() ? 1 : wide[(size_t)r*nx + i]; }   // length of cell i of row r over dx
  bool   curved = false, joined[2] = {false, false};      // whether another fault takes over at the left (x < 0 along strike), at the right end
  bool   plane() const { return !curved && !joined[0] && !joined[1]; }   // goes on straight on both sides: then slip at one rate on all of its endless plane causes no stress

  // trace: nx times x, y (km), strike (degrees), for a curved fault
  void setup(const vec *trace = NULL) {
    const double s = strike*M_PI/180; sd = sin(dip*M_PI/180); cd = cos(dip*M_PI/180); if (std::fabs(cd) < 1e-9) { cd = 0; sd = 1; }
    t[0] = cos(s); t[1] = sin(s); t[2] = 0; n[0] = -sin(s)*sd; n[1] = cos(s)*sd; n[2] = -cd;
    zc.resize(nz); for (int k = 0; k < nz; k++) zc[k] = 0.5*(ze[k] + ze[k+1]);
    curved = trace != NULL; col.resize(nx); for (int i = 0; i < nx; i++) { Frame &c = col[i]; if (!trace) { c = {x0 + xs(i)*t[0], y0 + xs(i)*t[1], {t[0], t[1]}, {n[0], n[1], n[2]}}; continue; }
      const double a = (*trace)[3*i + 2]*M_PI/180; c = {(*trace)[3*i], (*trace)[3*i + 1], {cos(a), sin(a)}, {-sin(a)*sd, cos(a)*sd, -cd}}; }
    wide.clear(); if (curved && cd != 0) { wide.resize((size_t)nx*nz); for (int i = 0; i < nx; i++) { const int a = std::max(0, i - 1), b = std::min(nx - 1, i + 1); double turn = b > a ? ((*trace)[3*b + 2] - (*trace)[3*a + 2])*M_PI/180/((b - a)*dx) : 0; if (std::fabs(turn*(b - a)*dx) > M_PI) turn = 0; for (int r = 0; r < nz; r++) wide[(size_t)r*nx + i] = std::max(.05, 1 + turn*zc[r]*cd); } }
  }
  int    cells() const { return nx*nz; }
  double xs(int i) const { return (i + 0.5 - 0.5*nx)*dx; }                // along strike, 0 in the middle
  void   point(double s, double d, double P[3]) const {
    if (curved) { const int i = std::max(0, std::min(nx - 1, (int)std::floor(s/dx + .5*nx))); const Frame &c = col[i]; const double u = s - xs(i); P[0] = c.x + u*c.t[0] + d*cd*c.t[1]; P[1] = c.y + u*c.t[1] - d*cd*c.t[0]; P[2] = -(top + d*sd); return; }
    P[0] = x0 + s*t[0] + d*cd*t[1]; P[1] = y0 + s*t[1] - d*cd*t[0]; P[2] = -(top + d*sd); }
};

// shear traction and normal stress on fault r at P from unit slip on the rectangle s1..s2 x d1..d2 of fault f
inline void traction(const Elasticity &el, const Fault &r, const double P[3], const Fault &f, double s1, double s2, double d1, double d2, double &tau, double &sig)
{
  const double dx = P[0] - f.x0, dy = P[1] - f.y0; double u[12], s[6];
  okadaRectangle(el.alpha(), f.sd, f.cd, f.top, s1, s2, d1, d2, dx*f.t[0] + dy*f.t[1], -dx*f.t[1] + dy*f.t[0], P[2], u); stressOf(u, el.lambda(), el.mu, s);
  const double a[3] = {r.t[0]*f.t[0] + r.t[1]*f.t[1], -r.t[0]*f.t[1] + r.t[1]*f.t[0], 0}, n[3] = {r.n[0]*f.t[0] + r.n[1]*f.t[1], -r.n[0]*f.t[1] + r.n[1]*f.t[0], r.n[2]};
  const double v[3] = {s[0]*n[0] + s[3]*n[1] + s[4]*n[2], s[3]*n[0] + s[1]*n[1] + s[5]*n[2], s[4]*n[0] + s[5]*n[1] + s[2]*n[2]};
  tau = a[0]*v[0] + a[1]*v[1]; sig = -(n[0]*v[0] + n[1]*v[1] + n[2]*v[2]);
}

// shear traction along r's strike and normal stress at P on a plane with r's strike and normal, from unit slip on s1..s2 x d1..d2 of the strip c of a fault (s from the strip's middle)
inline void stripTraction(const Elasticity &el, const Frame &r, const double P[3], const Frame &c, double sd, double cd, double top, double s1, double s2, double d1, double d2, double &tau, double &sig)
{
  const double dx = P[0] - c.x, dy = P[1] - c.y; double u[12], s[6]; okadaRectangle(el.alpha(), sd, cd, top, s1, s2, d1, d2, dx*c.t[0] + dy*c.t[1], -dx*c.t[1] + dy*c.t[0], P[2], u); stressOf(u, el.lambda(), el.mu, s);
  const double a[2] = {r.t[0]*c.t[0] + r.t[1]*c.t[1], -r.t[0]*c.t[1] + r.t[1]*c.t[0]}, n[3] = {r.n[0]*c.t[0] + r.n[1]*c.t[1], -r.n[0]*c.t[1] + r.n[1]*c.t[0], r.n[2]};
  const double v[3] = {s[0]*n[0] + s[3]*n[1] + s[4]*n[2], s[3]*n[0] + s[1]*n[1] + s[5]*n[2], s[4]*n[0] + s[5]*n[1] + s[2]*n[2]}; tau = a[0]*v[0] + a[1]*v[1]; sig = -(n[0]*v[0] + n[1]*v[1] + n[2]*v[2]);
}

class SelfOperator
{
  const Fault &_f; int _nf, _nk; bool _normal; fvec _K, _N; RealFFT *_fft = NULL;
public:
  SelfOperator(const Elasticity &el, const Fault &f) : _f(f), _nf(1), _nk(1), _normal(f.cd != 0) {
    const int nx = f.nx, nz = f.nz; if (nx > 1) { while (_nf < 2*nx) _nf *= 2; _nk = _nf/2 + 1; _fft = new RealFFT(_nf); }
    _K.resize((size_t)_nk*nz*nz); if (_normal) _N.resize((size_t)_nk*nz*nz);
    parfor(nz, [&](int r0, int r1) {
      vec F((size_t)(nx + 1)*(nz + 1)), G(F.size()), k(_nf), g(_nf), re(_nk), im(_nk);
      for (int r = r0; r < r1; r++) {
        const double y = -f.zc[r]*f.cd, z = -(f.top + f.zc[r]*f.sd);
        for (int e = 0; e <= nz; e++) for (int m = 0; m <= nx; m++) {
          double c[12], s[6]; okadaCorner(el.alpha(), f.sd, f.cd, f.top, (m - 0.5)*f.dx, y, z, f.ze[e], c); stressOf(c, el.lambda(), el.mu, s);
          F[(size_t)e*(nx + 1) + m] = s[3]*f.sd - s[4]*f.cd; G[(size_t)e*(nx + 1) + m] = -(s[1]*f.sd*f.sd - 2*s[5]*f.sd*f.cd + s[2]*f.cd*f.cd); }
        for (int s = 0; s < nz; s++) {
          const double *a = &F[(size_t)s*(nx + 1)], *b = &F[(size_t)(s + 1)*(nx + 1)], *c = &G[(size_t)s*(nx + 1)], *d = &G[(size_t)(s + 1)*(nx + 1)];
          std::fill(k.begin(), k.end(), 0.); std::fill(g.begin(), g.end(), 0.);
          for (int m = 0; m < nx; m++) { k[m] = b[m+1] - a[m+1] - b[m] + a[m]; g[m] = d[m+1] - c[m+1] - d[m] + c[m]; if (m) { k[_nf-m] = k[m]; g[_nf-m] = -g[m]; } }
          if (nx == 1) { _K[(size_t)s*nz + r] = (float)k[0]; if (_normal) _N[(size_t)s*nz + r] = 0; continue; }
          _fft->forward(k.data(), re.data(), im.data()); for (int q = 0; q < _nk; q++) _K[((size_t)q*nz + s)*nz + r] = (float)re[q];           // even: real spectrum
          if (_normal) { g[0] = 0; _fft->forward(g.data(), re.data(), im.data()); for (int q = 0; q < _nk; q++) _N[((size_t)q*nz + s)*nz + r] = (float)im[q]; }  // odd: imaginary
        }
      }
    });
  }
  ~SelfOperator() { delete _fft; }
  SelfOperator(const SelfOperator &) = delete; SelfOperator &operator=(const SelfOperator &) = delete;
  double megabytes() const { return (_K.size() + _N.size())*4e-6; }

  bool same(const Fault &g) const {                       // a fault with this geometry relative to the surface has the same operator
    return g.nx == _f.nx && g.nz == _f.nz && g.dx == _f.dx && g.dip == _f.dip && g.top == _f.top && g.ze == _f.ze; }

  // tau += K v, sig += N v (v: slip or slip rate, row by row from the top)
  void apply(const double *v, double *tau, double *sig) const {
    const int nx = _f.nx, nz = _f.nz;
    if (nx == 1) { fvec x(v, v + nz), o(nz); cblas_sgemv(CblasColMajor, CblasNoTrans, nz, nz, 1.f, _K.data(), nz, x.data(), 1, 0.f, o.data(), 1); for (int r = 0; r < nz; r++) tau[r] += o[r]; return; }
    static thread_local fvec S, T, N; S.resize((size_t)_nk*2*nz); T.resize(S.size()); if (_normal) N.resize(S.size());
    float *pS = S.data(), *pT = T.data(), *pN = N.data();
    parfor(nz, [=](int a, int b) { vec x(_nf), re(_nk), im(_nk);
      for (int r = a; r < b; r++) { std::copy(v + (size_t)r*nx, v + (size_t)(r + 1)*nx, x.begin()); std::fill(x.begin() + nx, x.end(), 0.); _fft->forward(x.data(), re.data(), im.data());
        for (int q = 0; q < _nk; q++) { pS[(size_t)q*2*nz + r] = (float)re[q]; pS[((size_t)q*2 + 1)*nz + r] = (float)im[q]; } } });
    parfor(_nk, [=](int a, int b) { for (int q = a; q < b; q++) {
        cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, nz, 2, nz, 1.f, &_K[(size_t)q*nz*nz], nz, pS + (size_t)q*2*nz, nz, 0.f, pT + (size_t)q*2*nz, nz);
        if (_normal) cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, nz, 2, nz, 1.f, &_N[(size_t)q*nz*nz], nz, pS + (size_t)q*2*nz, nz, 0.f, pN + (size_t)q*2*nz, nz); } });
    parfor(nz, [=](int a, int b) { vec x(_nf), re(_nk), im(_nk);
      for (int r = a; r < b; r++) {
        for (int q = 0; q < _nk; q++) { re[q] = pT[(size_t)q*2*nz + r]; im[q] = pT[((size_t)q*2 + 1)*nz + r]; }
        _fft->inverse(re.data(), im.data(), x.data()); for (int i = 0; i < nx; i++) tau[(size_t)r*nx + i] += x[i];
        if (_normal && sig) { for (int q = 0; q < _nk; q++) { re[q] = -pN[((size_t)q*2 + 1)*nz + r]; im[q] = pN[(size_t)q*2*nz + r]; }   // times i
          _fft->inverse(re.data(), im.data(), x.data()); for (int i = 0; i < nx; i++) sig[(size_t)r*nx + i] += x[i]; } } });
  }
};

/*
 * Slip beyond the ends of a fault -> stress on the fault. Every row of cells goes on without end on both sides, each side with its own slip. Kept for the
 * sides beyond -L/2; the others are their mirror image: along strike the shear stress is even, the normal stress of a dipping fault odd.
 */
class EndsOperator
{
  const Fault &_f; bool _normal; fvec _K, _N;             // a column per row of cells
public:
  EndsOperator(const Elasticity &el, const Fault &f) : _f(f), _normal(f.cd != 0), _K((size_t)f.cells()*f.nz) {
    const int n = f.cells(); if (_normal) _N.resize(_K.size());
    parfor(f.nz, [&](int a, int b) { for (int k = a; k < b; k++) for (int i = 0; i < n; i++) { double P[3], t, s; f.point(f.xs(i % f.nx), f.zc[i/f.nx], P);
          traction(el, f, P, f, -ENDLESS, -.5*f.nx*f.dx, f.ze[k], f.ze[k+1], t, s); _K[(size_t)k*n + i] = (float)t; if (_normal) _N[(size_t)k*n + i] = (float)s; } });
  }
  double megabytes() const { return (_K.size() + _N.size())*4e-6; }

  // ends: slip or slip rate of the rows beyond -L/2, then of those beyond L/2
  void apply(const double *ends, double *tau, double *sig) const {
    const int n = _f.cells(), nx = _f.nx, nz = _f.nz; const fvec x(ends, ends + 2*nz); fvec o((size_t)2*n);
    cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, 2, nz, 1.f, _K.data(), n, x.data(), nz, 0.f, o.data(), n);
    for (int r = 0; r < n; r += nx) for (int i = 0; i < nx; i++) tau[r + i] += o[r + i] + o[n + r + nx - 1 - i];
    if (!_normal || !sig) return;
    cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, 2, nz, 1.f, _N.data(), n, x.data(), nz, 0.f, o.data(), n);
    for (int r = 0; r < n; r += nx) for (int i = 0; i < nx; i++) sig[r + i] += o[r + i] - o[n + r + nx - 1 - i];
  }
};

// Four-point interpolation from nodes to points (both increasing; exact for cubics)
struct Interp
{
  std::vector<int> at; vec w; int k;
  void setup(const vec &node, const vec &x) {
    const int n = node.size(); k = std::min(4, n); at.resize(x.size()); w.resize(k*x.size());
    for (size_t i = 0; i < x.size(); i++) {
      int j = (int)(std::upper_bound(node.begin(), node.end(), x[i]) - node.begin()) - k/2; at[i] = j = std::max(0, std::min(n - k, j));
      for (int a = 0; a < k; a++) { double p = 1; for (int b = 0; b < k; b++) if (b != a) p *= (x[i] - node[j+b])/(node[j+a] - node[j+b]); w[k*i + a] = p; }
    }
  }
};

/*
 * Slip on fault f -> stress on fault r. K = I_r H I_f^T: the kernel is evaluated between nodes of the two faults only and interpolated with cubics on
 * both sides, in the receiver's position and in the source's. Rows of cells larger than the node spacing are nodes themselves. H is a hierarchical
 * matrix: patches of the two faults are halved until they are no larger than twice their distance, and each pair is compressed to A B^T by
 * adaptive cross approximation. The error allowed per entry is a fraction tol of the block's root mean square entry, or of the typical one of all of H
 * where that is larger, so that patches far apart, which hardly matter, keep few terms.
 */
class CrossOperator
{
  int column(double s, const Fault &f) const { return std::max(0, std::min(f.nx - 1, (int)std::lround(s/f.dx + .5*f.nx - .5))); }   // of a node
  static double far(const double *a, const double *b) { return sqrt(pow(a[0]-b[0], 2) + pow(a[1]-b[1], 2) + pow(a[2]-b[2], 2)); }
  struct Side {                                            // nodes of one fault
    vec x, z; std::vector<int> row; Interp ix, iz;
    double setup(const Fault &f, const Fault &g, double spacing) {   // along strike a fifth of the distance to the other fault there, in depth of the smallest; at most 2.5 km. Returns the smallest distance
      vec c(f.nx), hx(f.nx), hz(f.nz); double least = 1e99;
      for (int i = 0; i < f.nx; i++) { c[i] = f.xs(i); double d = 1e99, P[3], O[3]; for (int a = 0; a <= 8; a++) { f.point(c[i], a/8.*f.ze[f.nz], P); for (int b = 0; b <= 60; b++) for (int e = 0; e <= 8; e++) { g.point((b/60. - .5)*g.nx*g.dx, e/8.*g.ze[g.nz], O); d = std::min(d, far(P, O)); } } least = std::min(least, d); hx[i] = spacing > 0 ? spacing : std::min(2.5, d/5); }
      std::fill(hz.begin(), hz.end(), spacing > 0 ? spacing : std::min(2.5, least/5)); std::vector<int> all; x = pick(c, hx, all); z = pick(f.zc, hz, row); ix.setup(x, c); iz.setup(z, f.zc); return least; }
    static vec pick(const vec &c, const vec &h, std::vector<int> &at) {   // from the first to the last centre, no farther apart than h unless the cells are
      vec v(1, c[0]); at.assign(1, 0); for (size_t i = 1; i < c.size(); i++) if (i + 1 == c.size() || c[i+1] - v.back() > std::min(h[at.back()], h[i+1])*(1 + 1e-9)) { v.push_back(c[i]); at.push_back(i); } return v; }
  };
  struct Patch { int x0, x1, z0, z1; int n() const { return (x1 - x0)*(z1 - z0); } };   // of nodes
  struct Block { Patch r, s; int rank; fvec A, B; };
  const Fault &_r, &_f; Side _R, _S; std::vector<Block> _b; fvec _L;   // _L: stress at the nodes of r from slip on the rows of f beyond its ends, a column per row and side

  static void corners(const Fault &f, const Side &n, const Patch &p, double P[4][3]) { for (int k = 0; k < 4; k++) f.point(n.x[k % 2 ? p.x1 - 1 : p.x0], n.z[k/2 ? p.z1 - 1 : p.z0], P[k]); }
  double apart(const Patch &r, const Patch &s) const {     // smallest distance of the two patches, on a 7 x 7 sample of each
    double d = 1e99; for (int a = 0; a < 49; a++) for (int b = 0; b < 49; b++) { double P[3], Q[3]; auto at = [](const vec &x, int i, int j, double w) { return x[i] + w*(x[j-1] - x[i]); };
      _r.point(at(_R.x, r.x0, r.x1, a % 7/6.), at(_R.z, r.z0, r.z1, a/7/6.), P); _f.point(at(_S.x, s.x0, s.x1, b % 7/6.), at(_S.z, s.z0, s.z1, b/7/6.), Q); d = std::min(d, far(P, Q)); } return d; }
  static bool halve(const Side &n, const Patch &p, Patch out[2]) {   // across the longer side
    const double lx = n.x[p.x1-1] - n.x[p.x0], lz = n.z[p.z1-1] - n.z[p.z0]; out[0] = out[1] = p; const bool cx = p.x1 - p.x0 >= 8, cz = p.z1 - p.z0 >= 8;
    if (cx && (lx >= lz || !cz)) out[0].x1 = out[1].x0 = (p.x0 + p.x1)/2; else if (cz) out[0].z1 = out[1].z0 = (p.z0 + p.z1)/2; else return false; return true; }
  void divide(const Patch &r, const Patch &s) {
    double P[4][3]; corners(_r, _R, r, P); const double dr = far(P[0], P[3]); corners(_f, _S, s, P); const double ds = far(P[0], P[3]); Patch a[2], b[2]; bool ha = false, hb = false;
    if (std::max(dr, ds) > 2*apart(r, s)) { ha = dr >= .7*ds && halve(_R, r, a); hb = ds >= .7*dr && halve(_S, s, b); if (!ha && !hb) { ha = halve(_R, r, a); if (!ha) hb = halve(_S, s, b); } }
    if (!ha && !hb) { Block k; k.r = r; k.s = s; k.rank = 0; _b.push_back(k); return; }
    for (int i = 0; i < (ha ? 2 : 1); i++) for (int j = 0; j < (hb ? 2 : 1); j++) divide(ha ? a[i] : r, hb ? b[j] : s);
  }

public:
  double distance;                                         // km, at the closest
  CrossOperator(const Elasticity &el, const Fault &r, const Fault &f, double tol = 1e-3, double spacing = 0) : _r(r), _f(f) {
    distance = std::min(_R.setup(r, f, spacing), _S.setup(f, r, spacing));
    const Patch a = {0, (int)_R.x.size(), 0, (int)_R.z.size()}, b = {0, (int)_S.x.size(), 0, (int)_S.z.size()}; divide(a, b);
    std::sort(_b.begin(), _b.end(), [](const Block &p, const Block &q) { return p.r.n()*p.s.n() > q.r.n()*q.s.n(); });
    vec rms; double count = 0;                             // root mean square entry of each block, from nine of them, and the median over all entries
    for (const Block &k : _b) { double m = 0; for (int c = 0; c < 9; c++) { double t, g; entry(el, k, (k.r.n() - 1)*(c % 3)/2, (k.s.n() - 1)*(c/3)/2, t, g); m += (t*t + g*g)/18; } rms.push_back(sqrt(m)); count += (double)k.r.n()*k.s.n(); }
    std::vector<int> order(_b.size()); for (size_t k = 0; k < order.size(); k++) order[k] = k; std::sort(order.begin(), order.end(), [&](int p, int q) { return rms[p] < rms[q]; });
    double typical = 0, sum = 0; for (int k : order) { sum += (double)_b[k].r.n()*_b[k].s.n(); typical = rms[k]; if (sum > count/2) break; }
    parfor(nThreads(), [&](int p, int q) { for (int w = p; w < q; w++) for (size_t k = w; k < _b.size(); k += nThreads()) compress(el, _b[k], tol*std::max(typical, rms[k])); });
    const int px = _R.x.size(), pz = _R.z.size(), nz = f.nz; const double end = .5*f.nx*f.dx; if (!f.plane()) return; _L.resize((size_t)2*pz*px*2*nz);   // otherwise SurfaceOperator has the rows beyond the ends
    parfor(2*nz, [&](int p, int q) { for (int k = p; k < q; k++) for (int j = 0; j < pz; j++) for (int i = 0; i < px; i++) { double P[3], t, s; _r.point(_R.x[i], _R.z[j], P); if (_r.curved) { const double h = .5*_f.dx; stripTraction(el, _r.col[column(_R.x[i], _r)], P, k < nz ? _f.col.front() : _f.col.back(), _f.sd, _f.cd, _f.top, k < nz ? -ENDLESS : h, k < nz ? -h : ENDLESS, _f.ze[k % nz], _f.ze[k % nz + 1], t, s); }
          else traction(el, _r, P, _f, k < nz ? -ENDLESS : end, k < nz ? -end : ENDLESS, _f.ze[k % nz], _f.ze[k % nz + 1], t, s);
          float *at = &_L[(size_t)2*pz*px*k + (size_t)j*px + i]; at[0] = (float)t; at[(size_t)pz*px] = (float)s; } });
  }
  int rank() const { int s = 0; for (auto &b : _b) s = std::max(s, b.rank); return s; }
  int blocks() const { return _b.size(); }
  double megabytes() const { double s = 0; for (auto &b : _b) s += 4e-6*(b.A.size() + b.B.size()); return s; }

  // v: slip or slip rate of f's cells; ends: that of its rows beyond -L/2, then of those beyond L/2, added where given
  void apply(const double *v, double *tau, double *sig, const double *ends = NULL) const {
    const int nx = _f.nx, mx = _S.x.size(), mz = _S.z.size(), px = _R.x.size(), pz = _R.z.size(), kx = _S.ix.k, kz = _S.iz.k; vec w((size_t)mz*nx); fvec q((size_t)mz*mx), o((size_t)2*pz*px);
    for (int r = 0; r < _f.nz; r++) for (int a = 0; a < kz; a++) { const double g = _S.iz.w[kz*r + a]*(_f.ze[r+1] - _f.ze[r]), *x = v + (size_t)r*nx; if (g == 0) continue; double *y = &w[(size_t)(_S.iz.at[r] + a)*nx]; if (_f.wide.empty()) for (int i = 0; i < nx; i++) y[i] += g*x[i]; else for (int i = 0; i < nx; i++) y[i] += g*_f.w(i, r)*x[i]; }
    for (int j = 0; j < mz; j++) { vec g(mx, 0.); for (int i = 0; i < nx; i++) for (int a = 0; a < kx; a++) g[_S.ix.at[i] + a] += _S.ix.w[kx*i + a]*w[(size_t)j*nx + i]; for (int i = 0; i < mx; i++) q[(size_t)j*mx + i] = (float)g[i]; }
    std::vector<fvec> part(_b.size());                     // blocks into their own results, then added in order, so that the sum does not depend on the threads
    parfor(nThreads(), [&](int p, int e) { for (int t = p; t < e; t++) for (size_t k = t; k < _b.size(); k += nThreads()) { const Block &b = _b[k]; if (!b.rank) continue; const int ns = b.s.n(), M = 2*b.r.n(), n = b.s.x1 - b.s.x0; fvec s(ns), c(b.rank); part[k].resize(M);
        for (int j = b.s.z0; j < b.s.z1; j++) std::copy(&q[(size_t)j*mx + b.s.x0], &q[(size_t)j*mx] + b.s.x1, &s[(size_t)(j - b.s.z0)*n]);
        cblas_sgemv(CblasColMajor, CblasTrans, ns, b.rank, 1.f, b.B.data(), ns, s.data(), 1, 0.f, c.data(), 1); cblas_sgemv(CblasColMajor, CblasNoTrans, M, b.rank, 1.f, b.A.data(), M, c.data(), 1, 0.f, part[k].data(), 1); } });
    for (size_t k = 0; k < _b.size(); k++) { const Block &b = _b[k]; if (!b.rank) continue; const int n = b.r.x1 - b.r.x0, m = b.r.z1 - b.r.z0; for (int c = 0; c < 2; c++) for (int j = 0; j < m; j++) { float *y = &o[((size_t)c*pz + b.r.z0 + j)*px + b.r.x0]; const float *x = &part[k][((size_t)c*m + j)*n]; for (int i = 0; i < n; i++) y[i] += x[i]; } }
    if (ends) { fvec x(ends, ends + 2*_f.nz); cblas_sgemv(CblasColMajor, CblasNoTrans, 2*pz*px, 2*_f.nz, 1.f, _L.data(), 2*pz*px, x.data(), 1, 1.f, o.data(), 1); }
    const int nr = _r.nx, lx = _R.ix.k, lz = _R.iz.k;
    for (int comp = 0; comp < 2; comp++) { double *out = comp ? sig : tau; if (!out) continue; const float *in = &o[(size_t)comp*pz*px]; vec u((size_t)pz*nr);
      for (int j = 0; j < pz; j++) for (int i = 0; i < nr; i++) { double s = 0; for (int a = 0; a < lx; a++) s += _R.ix.w[lx*i + a]*in[(size_t)j*px + _R.ix.at[i] + a]; u[(size_t)j*nr + i] = s; }
      for (int r = 0; r < _r.nz; r++) for (int a = 0; a < lz; a++) { const double g = _R.iz.w[lz*r + a], *x = &u[(size_t)(_R.iz.at[r] + a)*nr]; if (g == 0) continue; double *y = out + (size_t)r*nr; for (int i = 0; i < nr; i++) y[i] += g*x[i]; } }
  }

private:
  // stress at node i of the receiving patch from slip at node j of the other, per km of down-dip size: shear and normal
  void entry(const Elasticity &el, const Block &b, int i, int j, double &t, double &s) const {
    const int nr = b.r.x1 - b.r.x0, ns = b.s.x1 - b.s.x0; double P[3]; _r.point(_R.x[b.r.x0 + i % nr], _R.z[b.r.z0 + i/nr], P); const double x = _S.x[b.s.x0 + j % ns]; const int k = _S.row[b.s.z0 + j/ns];
    if (_r.curved || _f.curved) stripTraction(el, _r.col[column(_R.x[b.r.x0 + i % nr], _r)], P, _f.col[column(x, _f)], _f.sd, _f.cd, _f.top, -.5*_f.dx, .5*_f.dx, _f.ze[k], _f.ze[k+1], t, s);
    else traction(el, _r, P, _f, x - .5*_f.dx, x + .5*_f.dx, _f.ze[k], _f.ze[k+1], t, s); const double H = _f.ze[k+1] - _f.ze[k]; t /= H; s /= H; }

  // adaptive cross approximation with partial pivoting; rows: shear at the nodes, then normal stress; stops when the terms and some rows picked at random are below the error allowed
  void compress(const Elasticity &el, Block &b, double allowed) const {
    const int half = b.r.n(), M = 2*half, N = b.s.n(); const double small2 = allowed*allowed*M*N; vec A, B;
    std::vector<char> usedR(M, 0), usedC(N, 0); vec a(N), c(M); int row = half/2, small = 0; unsigned long long seed = 1;
    for (int k = 0; k < std::min(M, N); k++) {
      for (int j = 0; j < N; j++) { double t, s; entry(el, b, row % half, j, t, s); a[j] = row < half ? t : s; }
      for (int l = 0; l < b.rank; l++) { const double g = A[(size_t)l*M + row]; for (int j = 0; j < N; j++) a[j] -= g*B[(size_t)l*N + j]; }
      usedR[row] = 1; int col = -1; for (int j = 0; j < N; j++) if (!usedC[j] && (col < 0 || fabs(a[j]) > fabs(a[col]))) col = j;
      if (col < 0) break;
      if (fabs(a[col]) > 1e-300) {
        const double piv = a[col]; for (double &x : a) x /= piv; usedC[col] = 1;
        for (int i = 0; i < half; i++) entry(el, b, i, col, c[i], c[i + half]);
        for (int l = 0; l < b.rank; l++) { const double g = B[(size_t)l*N + col]; for (int i = 0; i < M; i++) c[i] -= g*A[(size_t)l*M + i]; }
        double na = 0, nc = 0; for (double x : a) na += x*x; for (double x : c) nc += x*x;
        A.insert(A.end(), c.begin(), c.end()); B.insert(B.end(), a.begin(), a.end()); b.rank++;
        small = na*nc < small2 ? small + 1 : 0;
        if (small >= 3) {                                  // converged? Symmetric pairs of faults can hide whole families of rows: look at some at random
          double worst = 0, sum = 0; int at = -1, n = 0; vec e(N);
          for (int k2 = 0; k2 < 16; k2++) { seed = seed*6364136223846793005ULL + 1442695040888963407ULL; const int i = (int)((seed >> 33) % M); if (usedR[i]) continue;
            for (int j = 0; j < N; j++) { double t, s; entry(el, b, i % half, j, t, s); e[j] = i < half ? t : s; }
            for (int l = 0; l < b.rank; l++) { const double g = A[(size_t)l*M + i]; for (int j = 0; j < N; j++) e[j] -= g*B[(size_t)l*N + j]; }
            double q = 0; for (double x : e) q += x*x; sum += q; n++; if (q > worst) { worst = q; at = i; } }
          if (n == 0 || sum/n*M < small2) break;
          small = 0; row = at; continue;
        }
      }
      row = -1; for (int i = 0; i < M; i++) if (!usedR[i] && (row < 0 || fabs(c[i]) > fabs(c[row]))) row = i;
      if (row < 0) break;
    }
    b.A.assign(A.begin(), A.end()); b.B.assign(B.begin(), B.end());
  }
};
#endif
