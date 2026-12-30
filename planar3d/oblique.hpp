#ifndef OBLIQUE_HPP_INCLUDED
#define OBLIQUE_HPP_INCLUDED
#include "hmatrix.hpp"

/*
 * Faults that slip along strike and up or down dip. Slip b: 0 right-lateral, 1 up dip (thrust), both as the motion of the side below the plane against the one above:
 * along the strike t, and down dip, d = n x t. Stress a: 0 the shear traction along t, 1 along d, each driving its slip, 2 the normal stress (compression > 0).
 */
inline void slipTraction(const Elasticity &el, const Frame &r, const double P[3], const Frame &c, double sd, double cd, double top, double s1, double s2, double d1, double d2, double k[3][2])
{
  const double dx = P[0] - c.x, dy = P[1] - c.y; double u[3][12], s[6]; okadaRectangle3(el.alpha(), sd, cd, top, s1, s2, d1, d2, dx*c.t[0] + dy*c.t[1], -dx*c.t[1] + dy*c.t[0], P[2], u);
  const double t[3] = {r.t[0]*c.t[0] + r.t[1]*c.t[1], -r.t[0]*c.t[1] + r.t[1]*c.t[0], 0}, n[3] = {r.n[0]*c.t[0] + r.n[1]*c.t[1], -r.n[0]*c.t[1] + r.n[1]*c.t[0], r.n[2]}, d[3] = {n[1]*t[2] - n[2]*t[1], n[2]*t[0] - n[0]*t[2], n[0]*t[1] - n[1]*t[0]};
  for (int b = 0; b < 2; b++) { stressOf(u[b], el.lambda(), el.mu, s); const double v[3] = {s[0]*n[0] + s[3]*n[1] + s[4]*n[2], s[3]*n[0] + s[1]*n[1] + s[5]*n[2], s[4]*n[0] + s[5]*n[1] + s[2]*n[2]};
    k[0][b] = t[0]*v[0] + t[1]*v[1]; k[1][b] = d[0]*v[0] + d[1]*v[1] + d[2]*v[2]; k[2][b] = -(n[0]*v[0] + n[1]*v[1] + n[2]*v[2]); }
}

// A flat fault on itself, by FFT along strike, with what its rows do beyond its ends
class ObliqueSelf
{
  const Fault &_f; int _nf = 1, _nk = 1; fvec _K, _E; RealFFT *_fft = NULL;   // _K: a real matrix 3 nz x 2 nz per wave number; _E: the rows beyond the left end, [2 nz kinds of slip][3 cells]
  static int odd(int a) { return a == 0; }                 // reversing the direction along strike changes the sign of what goes with strike: slip 0 and stress 0; the spectra between the odd and the others are imaginary
public:
  ObliqueSelf(const Elasticity &el, const Fault &f, bool ends) : _f(f) {
    const int nx = f.nx, nz = f.nz; if (nx > 1) { while (_nf < 2*nx) _nf *= 2; _nk = _nf/2 + 1; _fft = new RealFFT(_nf); } _K.resize((size_t)_nk*6*nz*nz); const Frame o = {0, 0, {1, 0}, {0, f.sd, -f.cd}};
    parfor(nz, [&](int r0, int r1) { std::vector<double> C((size_t)(nx + 1)*(nz + 1)*6); vec k(_nf), re(_nk), im(_nk);
      for (int r = r0; r < r1; r++) { const double y = -f.zc[r]*f.cd, z = -(f.top + f.zc[r]*f.sd), n[3] = {0, f.sd, -f.cd}, d[3] = {0, -f.cd, -f.sd};
        for (int e = 0; e <= nz; e++) for (int m = 0; m <= nx; m++) { double u[3][12], s[6], *c = &C[((size_t)e*(nx + 1) + m)*6]; okadaCorner3(el.alpha(), f.sd, f.cd, f.top, (m - .5)*f.dx, y, z, f.ze[e], u);
            for (int b = 0; b < 2; b++) { stressOf(u[b], el.lambda(), el.mu, s); const double v[3] = {s[3]*n[1] + s[4]*n[2], s[1]*n[1] + s[5]*n[2], s[5]*n[1] + s[2]*n[2]}; c[b] = v[0]; c[2 + b] = d[1]*v[1] + d[2]*v[2]; c[4 + b] = -(n[1]*v[1] + n[2]*v[2]); } }
        for (int s = 0; s < nz; s++) for (int q = 0; q < 6; q++) { const int a = q/2, b = q % 2, p = odd(a) != odd(b) ? -1 : 1; const double *A = &C[(size_t)s*(nx + 1)*6 + q], *B = &C[(size_t)(s + 1)*(nx + 1)*6 + q]; std::fill(k.begin(), k.end(), 0.);
            for (int m = 0; m < nx; m++) { k[m] = B[6*(m+1)] - A[6*(m+1)] - B[6*m] + A[6*m]; if (m) k[_nf - m] = p*k[m]; } if (p < 0) k[0] = 0;
            auto put = [&](int w, double x) { _K[(((size_t)w*2 + b)*nz + s)*3*nz + (size_t)a*nz + r] = (float)x; }; if (nx == 1) { put(0, k[0]); continue; }
            _fft->forward(k.data(), re.data(), im.data()); for (int w = 0; w < _nk; w++) put(w, p < 0 ? im[w] : odd(a) ? -re[w] : re[w]); } } });
    if (ends) { const int n = f.cells(); _E.resize((size_t)2*nz*3*n); parfor(nz, [&](int p, int q) { double k[3][2]; for (int s = p; s < q; s++) for (int i = 0; i < n; i++) { const double d = f.zc[i/nx], P[3] = {f.xs(i % nx), -d*f.cd, -(f.top + d*f.sd)}; slipTraction(el, o, P, o, f.sd, f.cd, f.top, -ENDLESS, -.5*nx*f.dx, f.ze[s], f.ze[s+1], k); for (int b = 0; b < 2; b++) for (int a = 0; a < 3; a++) _E[((size_t)(b*nz + s)*3 + a)*n + i] = (float)k[a][b]; } }); } }
  ~ObliqueSelf() { delete _fft; }
  ObliqueSelf(const ObliqueSelf &) = delete; ObliqueSelf &operator=(const ObliqueSelf &) = delete;
  double megabytes() const { return 4e-6*(_K.size() + _E.size()); }

  // out[a] += K v[b]; ends[b]: slip of the rows beyond the left, then the right end
  void apply(const double *const v[2], const double *const ends[2], double *const out[3]) const {
    const int nx = _f.nx, nz = _f.nz, n = nx*nz; if (nx == 1) { fvec x(2*nz), o(3*nz); for (int b = 0; b < 2; b++) for (int r = 0; r < nz; r++) x[b*nz + r] = (float)v[b][r]; cblas_sgemv(CblasColMajor, CblasNoTrans, 3*nz, 2*nz, 1.f, _K.data(), 3*nz, x.data(), 1, 0.f, o.data(), 1); for (int a = 0; a < 3; a++) for (int r = 0; r < nz; r++) out[a][r] += o[a*nz + r]; return; }
    fvec S((size_t)_nk*4*nz), T((size_t)_nk*6*nz); float *pS = S.data(), *pT = T.data();
    // K_ab is i k between an odd and an even kind: with the odd slip times i, and the odd stress times -i, all is real (and -k between two odd ones, whose own k is even and real)
    parfor(2*nz, [&](int p, int q) { vec x(_nf), re(_nk), im(_nk); for (int j = p; j < q; j++) { const int b = j/nz, r = j % nz; std::copy(v[b] + (size_t)r*nx, v[b] + (size_t)(r + 1)*nx, x.begin()); std::fill(x.begin() + nx, x.end(), 0.); _fft->forward(x.data(), re.data(), im.data()); for (int w = 0; w < _nk; w++) { pS[((size_t)w*2)*2*nz + j] = (float)(odd(b) ? -im[w] : re[w]); pS[((size_t)w*2 + 1)*2*nz + j] = (float)(odd(b) ? re[w] : im[w]); } } });
    parfor(_nk, [&](int p, int q) { for (int w = p; w < q; w++) { cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, 3*nz, 2, 2*nz, 1.f, &_K[(size_t)w*6*nz*nz], 3*nz, pS + (size_t)w*4*nz, 2*nz, 0.f, pT + (size_t)w*6*nz, 3*nz); } });
    parfor(3*nz, [&](int p, int q) { vec x(_nf), re(_nk), im(_nk); for (int j = p; j < q; j++) { const int a = j/nz, r = j % nz; for (int w = 0; w < _nk; w++) { const float u = pT[((size_t)w*2)*3*nz + j], y = pT[((size_t)w*2 + 1)*3*nz + j]; re[w] = odd(a) ? -y : u; im[w] = odd(a) ? u : y; } _fft->inverse(re.data(), im.data(), x.data()); for (int i = 0; i < nx; i++) out[a][(size_t)r*nx + i] += x[i]; } });
    if (!ends || _E.empty()) return; fvec x((size_t)2*2*nz), o((size_t)2*3*n); for (int e = 0; e < 2; e++) for (int b = 0; b < 2; b++) for (int r = 0; r < nz; r++) x[(e*2 + b)*nz + r] = (float)(ends[b][e*nz + r]*(e && odd(b) ? -1 : 1));   // the right side is the mirror image of the left
    cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, 3*n, 2, 2*nz, 1.f, _E.data(), 3*n, x.data(), 2*nz, 0.f, o.data(), 3*n); for (int a = 0; a < 3; a++) for (int r = 0; r < nz; r++) for (int i = 0; i < nx; i++) out[a][(size_t)r*nx + i] += o[((size_t)a*nz + r)*nx + i] + (odd(a) ? -1 : 1)*o[(size_t)3*n + ((size_t)a*nz + r)*nx + nx - 1 - i]; }
};

/*
 * One fault on another, of any shape. Apart: between nodes of both, with cubics as CrossOperator does; touching (closer than 4 km): between all cells (in tall rows, groups of
 * cells). plane: the source goes on straight at both ends, and its slip is given against what goes on below it, as for ObliqueSelf; otherwise with all of its slip, and what
 * goes on below apart.
 */
class ObliquePair
{
  const Fault &_r, &_f; std::unique_ptr<HMatrix> _H; bool _nodes; vec _x[2], _z[2]; std::vector<int> _row[2], _col[2]; Interp _ix[2], _iz[2]; fvec _E[2]; vec _below[2];   // 0: receiver, 1: source
  static void pick(const vec &c, double h, vec &v, std::vector<int> &at) { v.assign(1, c[0]); at.assign(1, 0); for (size_t i = 1; i < c.size(); i++) if (i + 1 == c.size() || c[i+1] - v.back() > h*(1 + 1e-9)) { v.push_back(c[i]); at.push_back(i); } }
  static void place(const Fault &f, int i, double d, double P[3]) { const Frame &m = f.col[i]; P[0] = m.x + d*f.cd*m.t[1]; P[1] = m.y - d*f.cd*m.t[0]; P[2] = -(f.top + d*f.sd); }
public:
  double distance = 1e99;
  ObliquePair(const Elasticity &el, const Fault &r, const Fault &f, double tol = .003) : _r(r), _f(f) {
    for (int a = 0; a <= 16; a++) for (int b = 0; b <= 16; b++) for (int i = 0; i < r.nx; i += std::max(1, r.nx/60)) for (int j = 0; j < f.nx; j += std::max(1, f.nx/60)) { double P[3], Q[3]; place(r, i, r.ze[r.nz]*a/16, P); place(f, j, f.ze[f.nz]*b/16, Q); distance = std::min(distance, sqrt(pow(P[0]-Q[0], 2) + pow(P[1]-Q[1], 2) + pow(P[2]-Q[2], 2))); }
    _nodes = distance > 4 && &r != &f; const Fault *g[2] = {&r, &f}; const double h = _nodes ? std::min(2.5, distance/5) : 0; Cloud C[2];
    for (int k = 0; k < 2; k++) { vec c(g[k]->nx); for (int i = 0; i < g[k]->nx; i++) c[i] = g[k]->xs(i); pick(c, h, _x[k], _col[k]); pick(g[k]->zc, h, _z[k], _row[k]); _ix[k].setup(_x[k], c); _iz[k].setup(_z[k], g[k]->zc);
      for (size_t j = 0; j < _z[k].size(); j++) for (size_t i = 0; i < _x[k].size(); i++) { double P[3]; place(*g[k], _col[k][i], _z[k][j], P); const int q = _row[k][j]; C[k].add(P[0], P[1], P[2], .5*hypot(g[k]->dx, g[k]->ze[q+1] - g[k]->ze[q])); } }
    const int mr = _x[0].size(), mf = _x[1].size(); // per km of down-dip size
    _H.reset(new HMatrix(C[0], C[1], 3, 2, [&](int i, int j, double *k) { const double *P = &C[0].p[3*i]; const int q = _row[1][j/mf], c = _col[1][j % mf]; const double e = .5*f.dx*f.w(c, q); slipTraction(el, r.col[_col[0][i % mr]], P, f.col[c], f.sd, f.cd, f.top, -e, e, f.ze[q], f.ze[q+1], (double (*)[2])k); for (int a = 0; a < 6; a++) k[a] /= f.ze[q+1] - f.ze[q]; }, tol, 2, 40));
    const int n = r.cells(), nz = f.nz; const double e = .5*f.dx, deep = f.ze[nz]; const int last = nz - 1; const Frame &A = f.col.front(), &B = f.col.back();
    if (!f.plane()) for (int b = 0; b < 2; b++) _below[b].assign(3*n, 0.);
    if (!f.plane()) parfor(n, [&](int p, int q) { double k[3][2]; for (int c = p; c < q; c++) { double P[3]; place(r, c % r.nx, r.zc[c/r.nx], P); const Frame &m = r.col[c % r.nx]; auto add = [&](const Frame &o, double s1, double s2) { slipTraction(el, m, P, o, f.sd, f.cd, f.top, s1, s2, deep, ENDLESS, k); for (int b = 0; b < 2; b++) for (int a = 0; a < 3; a++) _below[b][(size_t)a*n + c] += k[a][b]; }; for (int i = 0; i < f.nx; i++) add(f.col[i], -e*f.w(i, last), e*f.w(i, last)); if (!f.joined[0]) add(A, -ENDLESS, -e*f.w(0, last)); if (!f.joined[1]) add(B, e*f.w(f.nx - 1, last), ENDLESS); } });
    if (f.nx*f.dx < 1e4) for (int s = 0; s < 2; s++) if (!f.joined[s]) { _E[s].resize((size_t)2*nz*3*n); parfor(nz, [&](int p, int q) { double k[3][2]; for (int j = p; j < q; j++) for (int c = 0; c < n; c++) { double P[3]; place(r, c % r.nx, r.zc[c/r.nx], P); slipTraction(el, r.col[c % r.nx], P, s ? B : A, f.sd, f.cd, f.top, s ? e*f.w(f.nx - 1, j) : -ENDLESS, s ? ENDLESS : -e*f.w(0, j), f.ze[j], f.ze[j+1], k); for (int b = 0; b < 2; b++) for (int a = 0; a < 3; a++) _E[s][((size_t)(b*nz + j)*3 + a)*n + c] = (float)k[a][b]; } }); } }
  double megabytes() const { return _H->megabytes() + 4e-6*(_E[0].size() + _E[1].size()); }

  void apply(const double *const v[2], const double below[2], const double *const ends[2], double *const out[3]) const {
    const int nx = _f.nx, mf = _x[1].size(), qf = _z[1].size(), mr = _x[0].size(), qr = _z[0].size(), n = _r.cells(); vec x((size_t)2*mf*qf, 0.), y((size_t)3*mr*qr, 0.);
    for (int b = 0; b < 2; b++) if (v[b]) for (int r = 0; r < _f.nz; r++) for (int p = 0; p < _iz[1].k; p++) { const double g = _iz[1].w[_iz[1].k*r + p]*(_f.ze[r+1] - _f.ze[r]); if (g == 0) continue; double *o = &x[((size_t)b*qf + _iz[1].at[r] + p)*mf]; const double *s = v[b] + (size_t)r*nx; for (int i = 0; i < nx; i++) for (int q = 0; q < _ix[1].k; q++) o[_ix[1].at[i] + q] += g*_ix[1].w[_ix[1].k*i + q]*s[i]; }
    _H->apply(x.data(), y.data());
    for (int a = 0; a < 3; a++) if (out[a]) for (int r = 0; r < _r.nz; r++) for (int p = 0; p < _iz[0].k; p++) { const double g = _iz[0].w[_iz[0].k*r + p]; if (g == 0) continue; const double *s = &y[((size_t)a*qr + _iz[0].at[r] + p)*mr]; double *o = out[a] + (size_t)r*_r.nx; for (int i = 0; i < _r.nx; i++) { double t = 0; for (int q = 0; q < _ix[0].k; q++) t += _ix[0].w[_ix[0].k*i + q]*s[_ix[0].at[i] + q]; o[i] += g*t; } }
    if (below) for (int b = 0; b < 2; b++) if (!_below[b].empty() && below[b] != 0) for (int a = 0; a < 3; a++) if (out[a]) for (int c = 0; c < n; c++) out[a][c] += below[b]*_below[b][(size_t)a*n + c];
    if (ends) for (int s = 0; s < 2; s++) if (!_E[s].empty()) { fvec q((size_t)2*_f.nz), o((size_t)3*n); for (int b = 0; b < 2; b++) for (int r = 0; r < _f.nz; r++) q[b*_f.nz + r] = (float)ends[b][s*_f.nz + r]; cblas_sgemv(CblasColMajor, CblasNoTrans, 3*n, 2*_f.nz, 1.f, _E[s].data(), 3*n, q.data(), 1, 0.f, o.data(), 1); for (int a = 0; a < 3; a++) if (out[a]) for (int c = 0; c < n; c++) out[a][c] += o[(size_t)a*n + c]; } }
};
#endif
