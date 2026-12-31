#ifndef SURFACE_HPP_INCLUDED
#define SURFACE_HPP_INCLUDED
#include "hmatrix.hpp"

/*
 * Slip on a fault of any shape, or one that ends at another fault -> stress on a fault of any shape, also where the two touch. A hierarchical matrix over the cells (in tall
 * rows over the groups of cells that move as one). For a bent fault on itself it holds only what the bends change: the rest is the operator of the straight fault, by FFT. The
 * fault goes on below its cells and, at the ends that are not joined to another, straight on: at one rate below, row by row beyond the ends. No sum of these is free of
 * stress here, so the cells go in with all of their slip. The strips of a bent fault that dips change their length with depth, so that they join (Fault::wide).
 */
class SurfaceOperator
{
  const Fault &_r, &_f; const SelfOperator *_flat; std::unique_ptr<HMatrix> _H; std::unique_ptr<CrossOperator> _X; std::vector<int> _gr, _gf; fvec _ends[2]; vec _below;   // _g: the group of each cell; _below: from unit slip below all cells, and beyond open ends below the last row
  struct Element { int row, first, n; };
  static std::vector<Element> elements(const Fault &f, std::vector<int> &of) {   // as Model::groups in planar3d.cpp: cells of a row much taller than they are long move in groups
    std::vector<Element> e; of.resize(f.cells()); for (int r = 0; r < f.nz; r++) { const int n = (int)((f.ze[r+1] - f.ze[r])/f.dx + 1e-9), k = n > 1 ? std::max(1, (int)std::lround((double)f.nx/n)) : f.nx; for (int j = 0; j < k; j++) { const int a = (int)((long)f.nx*j/k), b = (int)((long)f.nx*(j + 1)/k); for (int i = a; i < b; i++) of[(size_t)r*f.nx + i] = e.size(); e.push_back({r, a, b - a}); } } return e; }
  static Cloud cloud(const Fault &f, const std::vector<Element> &e) { Cloud c; for (const Element &q : e) { double P[3]; const Frame &m = f.col[q.first + q.n/2]; const double d = f.zc[q.row], u = q.n % 2 ? 0 : -.5*f.dx; P[0] = m.x + u*m.t[0] + d*f.cd*m.t[1]; P[1] = m.y + u*m.t[1] - d*f.cd*m.t[0]; P[2] = -(f.top + d*f.sd); c.add(P[0], P[1], P[2], .5*hypot(q.n*f.dx, f.ze[q.row+1] - f.ze[q.row])); } return c; }

public:
  // flat: the operator of the straight fault with the same cells if r and f are the same bent fault, otherwise NULL; beyond: also what lies below the cells and beyond the open ends
  SurfaceOperator(const Elasticity &el, const Fault &r, const Fault &f, const SelfOperator *flat, bool beyond = true, double tol = .002, double eta = 2, int leaf = 0, double floor = 3e-8) : _r(r), _f(f), _flat(flat) {
    if (&r != &f) { double d = 1e99; for (const Frame &a : r.col) for (const Frame &b : f.col) d = std::min(d, hypot(a.x - b.x, a.y - b.y)); if (d > 4) _X.reset(new CrossOperator(el, r, f)); }   // apart: a few nodes on both are enough
    const std::vector<Element> er = elements(r, _gr), ef = elements(f, _gf); const Cloud R = cloud(r, er), F = cloud(f, ef); const bool self = &r == &f;
    if (!_X && (!self || f.curved)) {
      const int nx = f.nx, nz = f.nz; fvec table[2]; if (self) for (int c = 0; c < (f.cd != 0 ? 2 : 1); c++) table[c].resize((size_t)nz*nz*2*nx);   // the straight fault: [row of the receiver][row of the source][distance along strike in half cells]
      if (self) parfor(nz, [&](int p, int q) { const Frame o = {0, 0, {1, 0}, {0, f.sd, -f.cd}}; for (int a = p; a < q; a++) for (int b = 0; b < nz; b++) for (int k = 0; k < 2*nx; k++) { const double d = f.zc[a], P[3] = {.5*k*f.dx, -d*f.cd, -(f.top + d*f.sd)}; double t, g; stripTraction(el, o, P, o, f.sd, f.cd, f.top, -.5*f.dx, .5*f.dx, f.ze[b], f.ze[b+1], t, g);
            const size_t at = ((size_t)a*nz + b)*2*nx + k; table[0][at] = (float)t; if (!table[1].empty()) table[1][at] = (float)g; } });
      // groups of cells that are close: from every strip, to the middle of every cell; far apart: as one rectangle to its middle. The error allowed is a share of what a cell does to itself
      _H.reset(new HMatrix(R, F, 2, 1, [&](int i, int j, double *k) { const Element &a = er[i], &b = ef[j]; k[0] = k[1] = 0; double d2 = 0; for (int q = 0; q < 3; q++) d2 += pow(R.p[3*i + q] - F.p[3*j + q], 2); const bool close = (a.n > 1 || b.n > 1) && sqrt(d2) < 3*(R.r[i] + F.r[j]); double t, g;
          for (int u = close ? 0 : a.n/2; u < (close ? a.n : a.n/2 + 1); u++) { const Frame &m = r.col[a.first + u]; const double d = r.zc[a.row], x = close || a.n % 2 ? 0 : -.5*r.dx*r.w(a.first + u, a.row), P[3] = {m.x + x*m.t[0] + d*r.cd*m.t[1], m.y + x*m.t[1] - d*r.cd*m.t[0], -(r.top + d*r.sd)}, w = close ? 1./a.n : 1;
            for (int v = close ? 0 : b.n/2; v < (close ? b.n : b.n/2 + 1); v++) { const double long_ = f.dx*f.w(b.first + v, b.row), c = close || b.n % 2 ? 0 : -.5*long_, half = close ? .5*long_ : .5*b.n*long_; stripTraction(el, m, P, f.col[b.first + v], f.sd, f.cd, f.top, c - half, c + half, f.ze[b.row], f.ze[b.row+1], t, g); k[0] += w*t; k[1] += w*g; }
            if (self) for (int q = 0; q < b.n; q++) { const int h = close ? 2*(a.first + u - b.first - q) : 2*a.first + a.n - (2*(b.first + q) + 1); const size_t at = ((size_t)a.row*nz + b.row)*2*nx + abs(h); k[0] -= w*table[0][at]; if (!table[1].empty()) k[1] -= w*(h < 0 ? -table[1][at] : table[1][at]); } } }, tol, eta, leaf ? leaf : self ? 200 : 48, floor*el.mu/f.dx, self)); }
    if (!beyond) return; const int n = r.cells(), nz = f.nz; auto place = [&](int c, double P[3]) { const Frame &m = r.col[c % r.nx]; const double d = r.zc[c/r.nx]; P[0] = m.x + d*r.cd*m.t[1]; P[1] = m.y - d*r.cd*m.t[0]; P[2] = -(r.top + d*r.sd); };
    _below.assign(2*n, 0.); const Frame &A = f.col.front(), &B = f.col.back(); const double h = .5*f.dx, deep = f.ze[nz]; const int last = nz - 1;
    parfor(n, [&](int p, int q) { for (int c = p; c < q; c++) { double P[3], t, s; place(c, P); const Frame &m = r.col[c % r.nx]; auto add = [&](const Frame &o, double s1, double s2) { stripTraction(el, m, P, o, f.sd, f.cd, f.top, s1, s2, deep, ENDLESS, t, s); _below[c] += t; _below[n + c] += s; }; if (f.curved) for (int k = 0; k < f.nx; k++) add(f.col[k], -h*f.w(k, last), h*f.w(k, last)); else add(f.col[f.nx/2], -h - (f.nx/2)*f.dx, h + (f.nx - 1 - f.nx/2)*f.dx); if (!f.joined[0]) add(A, -ENDLESS, -h*f.w(0, last)); if (!f.joined[1]) add(B, h*f.w(f.nx - 1, last), ENDLESS); } });
    for (int side = 0; side < 2; side++) if (!f.joined[side]) { _ends[side].resize((size_t)2*n*nz); parfor(nz, [&](int p, int q) { for (int k = p; k < q; k++) for (int c = 0; c < n; c++) { double P[3], t, s; place(c, P); stripTraction(el, r.col[c % r.nx], P, side ? B : A, f.sd, f.cd, f.top, side ? h*f.w(f.nx - 1, k) : -ENDLESS, side ? ENDLESS : -h*f.w(0, k), f.ze[k], f.ze[k+1], t, s); _ends[side][(size_t)k*2*n + c] = (float)t; _ends[side][(size_t)k*2*n + n + c] = (float)s; } }); } }
  double megabytes() const { return (_H ? _H->megabytes() : 0) + (_X ? _X->megabytes() : 0) + 4e-6*(_ends[0].size() + _ends[1].size()); }
  int blocks() const { return _H ? _H->blocks() : 0; }

  // tau, sig on r += from the slip (or slip rate) v of f's cells, of all below them, and of its rows beyond the left and then the right end
  void apply(const double *v, double below, const double *ends, double *tau, double *sig) const {
    const int n = _r.cells(); if (_flat) _flat->apply(v, tau, sig); if (_X) _X->apply(v, tau, sig);
    if (_H) { int mr = 0, mf = 0; for (int g : _gr) mr = std::max(mr, g + 1); for (int g : _gf) mf = std::max(mf, g + 1); vec x(mf, 0.), y(2*mr, 0.); std::vector<int> c(mf, 0); for (size_t i = 0; i < _gf.size(); i++) { x[_gf[i]] += v[i]; c[_gf[i]]++; } for (int g = 0; g < mf; g++) x[g] /= c[g]; _H->apply(x.data(), y.data()); for (int i = 0; i < n; i++) { tau[i] += y[_gr[i]]; if (sig) sig[i] += y[mr + _gr[i]]; } }
    if (below != 0) for (int i = 0; i < n; i++) { tau[i] += below*_below[i]; if (sig) sig[i] += below*_below[n + i]; }
    if (ends) for (int side = 0; side < 2; side++) if (!_ends[side].empty()) { const fvec x(ends + side*_f.nz, ends + (side + 1)*_f.nz); fvec o(2*n); cblas_sgemv(CblasColMajor, CblasNoTrans, 2*n, _f.nz, 1.f, _ends[side].data(), 2*n, x.data(), 1, 0.f, o.data(), 1); for (int i = 0; i < n; i++) { tau[i] += o[i]; if (sig) sig[i] += o[n + i]; } } }
};
#endif
