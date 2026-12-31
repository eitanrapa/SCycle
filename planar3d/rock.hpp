#ifndef ROCK_HPP_INCLUDED
#define ROCK_HPP_INCLUDED
#include "hmatrix.hpp"

/*
 * Rock that flows: a grid of blocks, uniform along x (the plate motion) and y, with rows of any height, each with one stress and one plastic strain rate.
 *
 * Six components in the order xx, yy, zz, xy, xz, yz (z up); the shear strains are the engineering ones, twice the tensor's, so that stress times strain rate is work.
 * A uniform plastic strain in a block is a stack of dislocation planes: opening ones across x, y and z for the normal strains, slipping ones across y for xy and across z for
 * xz and yz. A few Gauss points across the block stand for the stack, and the stress on a block is its mean over a few more: the closer, the more.
 */
static const char *const COMPONENT[6] = {"xx", "yy", "zz", "xy", "xz", "yz"};

struct Gauss { vec x, w; };                               // on -1/2 .. 1/2, weights that add up to one
inline const Gauss &gauss(int n)
{
  static const std::vector<Gauss> rule = [] { std::vector<Gauss> g(17); for (int n = 1; n <= 16; n++) for (int k = 0; k < n; k++) { double x = cos(M_PI*(k + .75)/(n + .5)), d = 1; for (int it = 0; it < 50; it++) { double p = 1, q = 0; for (int j = 0; j < n; j++) { const double r = q; q = p; p = ((2*j + 1)*x*q - j*r)/(j + 1); } d = n*(x*p - q)/(x*x - 1); const double h = p/d; x -= h; if (fabs(h) < 1e-15) break; }
        g[n].x.push_back(.5*x); g[n].w.push_back(1/((1 - x*x)*d*d)); } return g; }();
  return rule[n];
}

// stress s[6][b] at P (relative to the middle of the block's column at the surface) from unit strain b in a block of dx x dy between the depths z1 and z2; m planes per stack
inline void blockStress(const Elasticity &el, const double P[3], double dx, double dy, double z1, double z2, int m, double s[6][6])
{
  const double *X = gauss(m).x.data(), *W = gauss(m).w.data(), al = el.alpha(), la = el.lambda(), h = z2 - z1; double u[3][12], t[6]; for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) s[a][b] = 0;
  auto add = [&](int b, double w, const double *q) { for (int a = 0; a < 6; a++) s[a][b] += w*q[a]; };
  for (int k = 0; k < m; k++) {
    // across y: strike along x
    okadaRectangle3(al, 1, 0, z1, -.5*dx, .5*dx, 0, h, P[0], P[1] - X[k]*dy, P[2], u); stressOf(u[0], la, el.mu, t); add(3, W[k]*dy, t); stressOf(u[2], la, el.mu, t); add(1, W[k]*dy, t);
    // across x: strike along y, so x' = y and y' = -x
    if (dx < 1e3) { okadaRectangle3(al, 1, 0, z1, -.5*dy, .5*dy, 0, h, P[1], -(P[0] - X[k]*dx), P[2], u); stressOf(u[2], la, el.mu, t); const double r[6] = {t[1], t[0], t[2], -t[3], -t[5], t[4]}; add(0, W[k]*dx, r); }
    // across z: a plane of dip 0 lies at y = -d, its positive side is below it
    okadaRectangle3(al, 0, 1, z1 + (X[k] + .5)*h, -.5*dx, .5*dx, -.5*dy, .5*dy, P[0], P[1], P[2], u); stressOf(u[0], la, el.mu, t); add(4, -W[k]*h, t); stressOf(u[1], la, el.mu, t); add(5, W[k]*h, t); stressOf(u[2], la, el.mu, t); add(2, W[k]*h, t); }
  if (dx >= 1e3) for (int a = 0; a < 6; a++) s[a][0] = s[a][1] = s[a][2] = s[a][5] = 0;   // blocks without end along x stand for the 2D problem, in which the rock only shears along x
}

/*
 * The steady flow under one fault that slips at unit rate down to the depth bottom: antiplane, power law, free surface and base. v(d, z) is the velocity of the side d > 0,
 * +1/2 on the fault and far away, 0 on the symmetry plane below the fault. The pattern is the same for every rate. Linear elements with the viscosity of their middle; Picard iteration.
 */
struct SteadyFlow
{
  vec y, z, v; int ny = 0, nz = 0;                         // nodes (km), v[i*ny + j] at depth z[i]
  double at(int i, int j) const { return v[(size_t)i*ny + j]; }
  template <class Prefactor> void solve(double bottom, double base, double n, Prefactor A, double far = 100, double h = .5) {   // A(z): strain rate = A tau^n
    y.clear(); z.clear(); v.clear(); for (double q = 0; q < 20 - 1e-9; q += h) y.push_back(q); for (double q = 20; q < far + 1e-9; q += 4*h) y.push_back(q); const int m = std::max(8, (int)std::lround(base/h)); for (int i = 0; i <= m; i++) z.push_back(base*i/m);
    ny = y.size(); nz = z.size(); const double dz = base/m; int k0 = 0; while (k0 + 1 < nz && z[k0 + 1] <= bottom + .5*dz) k0++;   // the fault's last node
    std::string file; if (!cacheDir().empty()) { Hash q; for (double x : {bottom, base, n, far, h}) q.add(x); for (int i = 0; i + 1 < nz; i++) q.add((double)A(.5*(z[i] + z[i+1]))); file = q.file("flow"); }
    if (!file.empty() && Kept::read(file, [&](FILE *q) { v.resize((size_t)nz*ny); return fread(v.data(), 8, v.size(), q) == v.size(); })) return;
    v.assign((size_t)nz*ny, .5); for (int i = k0 + 1; i < nz; i++) for (int j = 0; j < ny; j++) v[(size_t)i*ny + j] = std::min(.5, .025*y[j]);
    const int N = nz*ny, w = nz; vec K((size_t)N*(w + 2)), f(N);                              // band matrix, unknowns column by column of equal distance: half-bandwidth nz + 1
    for (int it = 0; it < 80; it++) { std::fill(K.begin(), K.end(), 0.); std::fill(f.begin(), f.end(), 0.); vec e((size_t)(nz - 1)*(ny - 1)); double least = 1e99;
      for (int i = 0; i + 1 < nz; i++) for (int j = 0; j + 1 < ny; j++) { const double b = y[j+1] - y[j], gy = (at(i,j+1) - at(i,j) + at(i+1,j+1) - at(i+1,j))/2/b, gz = (at(i+1,j) - at(i,j) + at(i+1,j+1) - at(i,j+1))/2/dz, g = sqrt(gy*gy + gz*gz) + 1e-12; const double q = pow(A(.5*(z[i] + z[i+1])), -1/n)*pow(g, 1/n - 1); e[(size_t)i*(ny-1) + j] = q; least = std::min(least, q); }
      auto id = [&](int i, int j) { return j*nz + i; }; auto fixed = [&](int, int j) { return j == 0 || j == ny - 1; }; auto put = [&](int a, int b, double q) { if (a >= b) K[(size_t)a*(w + 2) + (a - b)] += q; };   // lower half
      static const double KY[4][4] = {{2,-2,1,-1},{-2,2,-1,1},{1,-1,2,-2},{-1,1,-2,2}}, KZ[4][4] = {{2,1,-2,-1},{1,2,-1,-2},{-2,-1,2,1},{-1,-2,1,2}};
      for (int i = 0; i + 1 < nz; i++) for (int j = 0; j + 1 < ny; j++) { const double q = std::min(e[(size_t)i*(ny-1) + j], 1e9*least), b = y[j+1] - y[j], ky = q*dz/b/6, kz = q*b/dz/6; const int I[4] = {i, i, i+1, i+1}, J[4] = {j, j+1, j, j+1};
        for (int a = 0; a < 4; a++) { if (fixed(I[a], J[a])) continue; for (int c = 0; c < 4; c++) { const double s = KY[a][c]*ky + KZ[a][c]*kz; if (fixed(I[c], J[c])) f[id(I[a], J[a])] -= s*(J[c] == 0 ? (I[c] <= k0 ? .5 : 0.) : .5); else put(id(I[a], J[a]), id(I[c], J[c]), s); } } }
      for (int i = 0; i < nz; i++) for (int j : {0, ny - 1}) { K[(size_t)id(i, j)*(w + 2)] = 1; f[id(i, j)] = j == 0 ? (i <= k0 ? .5 : 0.) : .5; }
      for (int a = 0; a < N; a++) { double *ra = &K[(size_t)a*(w + 2)]; const int lo = std::max(0, a - w - 1); for (int b = lo; b < a; b++) { const double *rb = &K[(size_t)b*(w + 2)]; const int m = b - std::max(lo, b - w - 1); ra[a - b] = (ra[a - b] - cblas_ddot(m, ra + a - b + 1, 1, rb + 1, 1))/rb[0]; }   // Cholesky
        double s = ra[0]; for (int c = lo; c < a; c++) s -= ra[a - c]*ra[a - c]; ra[0] = sqrt(s); double g = f[a]; for (int c = lo; c < a; c++) g -= ra[a - c]*f[c]; f[a] = g/ra[0]; }
      for (int a = N - 1; a >= 0; a--) { f[a] /= K[(size_t)a*(w + 2)]; for (int c = std::max(0, a - w - 1); c < a; c++) f[c] -= K[(size_t)a*(w + 2) + (a - c)]*f[a]; }
      double change = 0; for (int i = 0; i < nz; i++) for (int j = 0; j < ny; j++) { double &q = v[(size_t)i*ny + j]; const double x = f[id(i, j)]; change = std::max(change, fabs(x - q)); q = .5*q + .5*x; } if (change < 1e-5) break; }
    if (!file.empty()) Kept::write(file, [&](FILE *q) { return fwrite(v.data(), 8, v.size(), q) == v.size(); }); }
  // strain rates (1/km per unit of slip rate) at distance d >= 0 from the fault and depth q: dv/dd, dv/dz (z down)
  void rates(double d, double q, double &gd, double &gz) const {
    gd = gz = 0; if (d >= y.back() || q >= z.back()) return; const int j = (int)(std::upper_bound(y.begin(), y.end(), d) - y.begin()) - 1, i = std::min(nz - 2, (int)(std::upper_bound(z.begin(), z.end(), q) - z.begin()) - 1); const double a = (d - y[j])/(y[j+1] - y[j]), b = (q - z[i])/(z[i+1] - z[i]);
    gd = ((1 - b)*(at(i,j+1) - at(i,j)) + b*(at(i+1,j+1) - at(i+1,j)))/(y[j+1] - y[j]); gz = ((1 - a)*(at(i+1,j) - at(i,j)) + a*(at(i+1,j+1) - at(i,j+1)))/(z[i+1] - z[i]); }
};

// Real fields on an nx x ny grid, zero-padded to Nx x Ny, to and from their spectrum on 0 <= kx < Nx, 0 <= ky <= Ny/2
class PaddedFFT
{
public:
  int nx, ny, Nx, Ny, Ky; std::unique_ptr<RealFFT> fx, fy;
  static int power(int n) { int p = 1; while (p < n) p *= 2; return p; }
  PaddedFFT(int nx_, int ny_) : nx(nx_), ny(ny_), Nx(nx_ > 1 ? power(2*nx_) : 1), Ny(std::max(2, power(2*ny_))), Ky(Ny/2 + 1) { if (Nx > 1) fx.reset(new RealFFT(Nx)); fy.reset(new RealFFT(Ny)); }
  // in: rows of ny along y, for each of the first mx x positions (at[i] their place in the padded grid); re, im: Nx x Ky
  void forward(const double *in, int mx, const int *at, int my, double *re, double *im) const {
    vec a(Ny), R((size_t)Nx*Ky, 0.), I((size_t)Nx*Ky, 0.); for (int i = 0; i < mx; i++) { std::fill(a.begin(), a.end(), 0.); std::copy(in + (size_t)i*my, in + (size_t)(i + 1)*my, a.begin()); fy->forward(a.data(), &R[(size_t)at[i]*Ky], &I[(size_t)at[i]*Ky]); }
    if (Nx == 1) { std::copy(R.begin(), R.end(), re); std::copy(I.begin(), I.end(), im); return; }
    vec c(Nx), r1(Nx/2 + 1), i1(Nx/2 + 1), r2(Nx/2 + 1), i2(Nx/2 + 1);                        // a complex transform along x from two real ones
    for (int k = 0; k < Ky; k++) { for (int i = 0; i < Nx; i++) c[i] = R[(size_t)i*Ky + k]; fx->forward(c.data(), r1.data(), i1.data()); for (int i = 0; i < Nx; i++) c[i] = I[(size_t)i*Ky + k]; fx->forward(c.data(), r2.data(), i2.data());
      for (int i = 0; i < Nx; i++) { const int j = i <= Nx/2 ? i : Nx - i; const double s = i <= Nx/2 ? 1 : -1; re[(size_t)i*Ky + k] = r1[j] - s*i2[j]; im[(size_t)i*Ky + k] = s*i1[j] + r2[j]; } } }
  void inverse(const double *re, const double *im, double *out) const {   // the first nx x ny values, scaled
    vec R((size_t)Nx*Ky), I((size_t)Nx*Ky), a(Ny);
    if (Nx == 1) { std::copy(re, re + Ky, R.begin()); std::copy(im, im + Ky, I.begin()); }
    else { vec c(Nx), d(Nx), r(Nx/2 + 1), q(Nx/2 + 1);                                        // conjugate, forward, conjugate
      for (int k = 0; k < Ky; k++) { vec r1(Nx/2 + 1), i1(Nx/2 + 1), r2(Nx/2 + 1), i2(Nx/2 + 1); for (int i = 0; i < Nx; i++) { c[i] = re[(size_t)i*Ky + k]; d[i] = -im[(size_t)i*Ky + k]; } fx->forward(c.data(), r1.data(), i1.data()); fx->forward(d.data(), r2.data(), i2.data());
        for (int i = 0; i < nx; i++) { const int j = i <= Nx/2 ? i : Nx - i; const double s = i <= Nx/2 ? 1 : -1; R[(size_t)i*Ky + k] = (r1[j] - s*i2[j])/Nx; I[(size_t)i*Ky + k] = -(s*i1[j] + r2[j])/Nx; } } }
    for (int i = 0; i < nx; i++) { fy->inverse(&R[(size_t)i*Ky], &I[(size_t)i*Ky], a.data()); std::copy(a.begin(), a.begin() + ny, out + (size_t)i*ny); } }
};

struct BlockGrid
{
  int nx = 0, ny = 0, nz = 0; double dx = 0, dy = 0, x0 = 0, y0 = 0; vec ze;   // km; (x0, y0): the middle; ze: depths of the rows' edges
  int n() const { return nx*ny*nz; }
  int at(int r, int i, int j) const { return (r*nx + i)*ny + j; }              // row, place along x, place along y
  double x(int i) const { return x0 + (i + .5 - .5*nx)*dx; } double y(int j) const { return y0 + (j + .5 - .5*ny)*dy; } double mid(int r) const { return .5*(ze[r] + ze[r+1]); } double h(int r) const { return ze[r+1] - ze[r]; }
  double volume(int r) const { return dx*dy*h(r); }
};

// Stress (MPa) of all blocks from the plastic strain of all of them, by FFT along x and y; fields as [component][block]
class BlockOperator
{
  const BlockGrid _g; PaddedFFT _f; int _m, _Kx; fvec _K;  // _m = 6 nz; a real matrix _m x _m for every 0 <= kx <= Nx/2 and ky, see below
  static int oddX(int a) { return a == 3 || a == 4; } static int oddY(int a) { return a == 3 || a == 5; }   // which components change sign with x, with y
  static int turned(int a) { return oddX(a) != oddY(a); }  // xz and yz: their spectra are i times those of real, even functions; multiplied by i or -i, all matrices are real
public:
  // k[a][b]: mean stress a on the block (i, j) places away in row r from unit strain b of a block in row s
  static void pair(const Elasticity &el, const BlockGrid &g, int i, int j, int r, int s, double k[6][6]) {
    const double far = std::max(std::max(abs(i), abs(j))*1., fabs(g.mid(r) - g.mid(s))/std::max(g.h(r), g.h(s))); const int m = far < 1.6 ? 12 : far < 3.1 ? 4 : 2, n = far < 1.6 ? 4 : 2; const Gauss &G = gauss(n); double t[6][6]; for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) k[a][b] = 0;
    for (int u = 0; u < n; u++) for (int v = 0; v < n; v++) for (int w = 0; w < n; w++) { const double P[3] = {(i + G.x[u])*g.dx, (j + G.x[v])*g.dy, -(g.mid(r) + G.x[w]*g.h(r))}, q = 1e3*G.w[u]*G.w[v]*G.w[w]; blockStress(el, P, g.dx, g.dy, g.ze[s], g.ze[s+1], m, t); for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) k[a][b] += q*t[a][b]; } }   // 1e3 MPa per GPa
  BlockOperator(const Elasticity &el, const BlockGrid &g) : _g(g), _f(g.nx, g.ny), _m(6*g.nz), _Kx(_f.Nx/2 + 1) {
    std::string file; if (!cacheDir().empty()) { Hash h; for (double x : {(double)g.nx, (double)g.ny, (double)g.nz, g.dx, g.dy, el.mu, el.nu}) h.add(x); h.add(g.ze); file = h.file("blocks"); }
    const size_t all_ = (size_t)_Kx*_f.Ky*_m*_m; if (!file.empty() && Kept::read(file, [&](FILE *q) { _K.resize(all_); return fread(_K.data(), 4, all_, q) == all_; })) return;
    const int nx = g.nx, ny = g.ny, nz = g.nz, Nx = _f.Nx, Ny = _f.Ny, Ky = _f.Ky; std::vector<double> R((size_t)nz*nz*nx*ny*36); auto el6 = [&](int r, int s, int i, int j) { return &R[((((size_t)r*nz + s)*nx + i)*ny + j)*36]; };
    parfor(nThreads(), [&](int p, int e) { for (int w = p; w < e; w++) for (int t = w; t < nz*nx; t += nThreads()) { const int s = t/nx, i = t % nx; for (int r = 0; r <= s; r++) for (int j = 0; j < ny; j++) pair(el, g, i, j, r, s, (double (*)[6])el6(r, s, i, j)); } });
    // the work is the same both ways: V_r K_rs(d)[a][b] = V_s K_sr(-d)[b][a]
    for (int r = 0; r < nz; r++) for (int s = r; s < nz; s++) for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) { double *k = el6(r, s, i, j), *q = el6(s, r, i, j), t[36]; const double v = g.h(r)/g.h(s); for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) t[6*b + a] = v*k[6*a + b]*((oddX(a) != oddX(b)) != (oddY(a) != oddY(b)) ? -1 : 1);
          if (r == s) for (int c = 0; c < 36; c++) k[c] = .5*(k[c] + t[c]); else std::copy(t, t + 36, q); }
    _K.resize((size_t)_Kx*Ky*_m*_m); std::vector<int> all(Nx); for (int i = 0; i < Nx; i++) all[i] = i;
    parfor(nThreads(), [&](int p, int e) { vec c((size_t)Nx*Ny), re((size_t)Nx*Ky), im((size_t)Nx*Ky); for (int w = p; w < e; w++) for (int t = w; t < _m*_m; t += nThreads()) { const int A = t/_m, B = t % _m, a = A/nz, r = A % nz, b = B/nz, s = B % nz; std::fill(c.begin(), c.end(), 0.);
        const double px = oddX(a) != oddX(b) ? -1 : 1, py = oddY(a) != oddY(b) ? -1 : 1;
        for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) { const double k = el6(r, s, i, j)[6*a + b]; c[(size_t)i*Ny + j] = k; if (i) c[(size_t)(Nx - i)*Ny + j] = px*k; if (j) c[(size_t)i*Ny + Ny - j] = py*k; if (i && j) c[(size_t)(Nx - i)*Ny + Ny - j] = px*py*k; }
        _f.forward(c.data(), Nx, all.data(), Ny, re.data(), im.data()); const double f = turned(a) && turned(b) ? -1 : 1; const vec &z = turned(a) == turned(b) ? re : im;
        for (int kx = 0; kx < _Kx; kx++) for (int ky = 0; ky < Ky; ky++) _K[(((size_t)kx*Ky + ky)*_m + B)*_m + A] = (float)(f*z[(size_t)kx*Ky + ky]); } });
    if (!file.empty()) Kept::write(file, [&](FILE *q) { return fwrite(_K.data(), 4, all_, q) == all_; }); }
  double megabytes() const { return 4e-6*_K.size(); }
  void apply(const double *e, double *out) const {         // out += K e
    const int nb = _g.nx*_g.ny, Nx = _f.Nx, Ky = _f.Ky; const size_t F = (size_t)Nx*Ky; vec re(F*_m), im(F*_m); std::vector<int> at(_g.nx); for (int i = 0; i < _g.nx; i++) at[i] = i;
    parfor(_m, [&](int p, int q) { for (int B = p; B < q; B++) _f.forward(e + (size_t)B*nb, _g.nx, at.data(), _g.ny, &re[F*B], &im[F*B]); });
    parfor(_Kx, [&](int p, int q) { fvec x(4*_m), y(4*_m); for (int kx = p; kx < q; kx++) for (int ky = 0; ky < Ky; ky++) { const int mirror = (Nx - kx) % Nx, cols = mirror != kx ? 4 : 2; const size_t o[2] = {(size_t)kx*Ky + ky, (size_t)mirror*Ky + ky};
        for (int c = 0; c < cols; c += 2) for (int B = 0; B < _m; B++) { const int b = B/_g.nz; const float s = c && oddX(b) ? -1 : 1; const float u = s*(float)re[F*B + o[c/2]], v = s*(float)im[F*B + o[c/2]]; if (turned(b)) { x[c*_m + B] = -v; x[(c+1)*_m + B] = u; } else { x[c*_m + B] = u; x[(c+1)*_m + B] = v; } }   // times i
        cblas_sgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, _m, cols, _m, 1.f, &_K[(((size_t)kx*Ky + ky)*_m)*_m], _m, x.data(), _m, 0.f, y.data(), _m);
        for (int c = 0; c < cols; c += 2) for (int A = 0; A < _m; A++) { const int a = A/_g.nz; const float s = c && oddX(a) ? -1 : 1, u = s*y[c*_m + A], v = s*y[(c+1)*_m + A]; if (turned(a)) { re[F*A + o[c/2]] = -v; im[F*A + o[c/2]] = u; } else { re[F*A + o[c/2]] = u; im[F*A + o[c/2]] = v; } } } });   // and by i again: -i s = y
    parfor(_m, [&](int p, int q) { vec t(nb); for (int A = p; A < q; A++) { _f.inverse(&re[F*A], &im[F*A], t.data()); double *o = out + (size_t)A*nb; for (int i = 0; i < nb; i++) o[i] += t[i]; } }); }
};

/*
 * A fault and the rock. The slip of its cells is gathered on patches (linear functions that add up to one), and the stress that the rock puts on it is interpolated
 * from the patches with the same functions, so that the work is the same both ways. The sources on a patch are right-lateral slip, up-dip slip and opening; the stress on
 * the fault from a strained block follows by reciprocity: from opening comes the normal stress.
 */
class RockLink
{
  const Fault &_f; const BlockGrid &_g; int _px, _pz; std::vector<int> _ix, _iz; vec _wx, _wz, _area, _volume; std::unique_ptr<HMatrix> _H; fvec _E;   // for each column and row of cells: the first of two patches and its weight
  double wide(double s, double d) const { if (_f.wide.empty()) return 1; const int i = std::max(0, std::min(_f.nx - 1, (int)std::floor(s/_f.dx + .5*_f.nx))); int r = 0; while (r + 1 < _f.nz && _f.ze[r + 1] < d) r++; return _f.w(i, r); }   // of the cell at s, d
  static void hats(const vec &edge, const vec &c, std::vector<int> &at, vec &w) { const int m = edge.size() - 1; vec mid(m); for (int k = 0; k < m; k++) mid[k] = .5*(edge[k] + edge[k+1]); at.resize(c.size()); w.resize(c.size());
    for (size_t i = 0; i < c.size(); i++) { int k = 0; while (k + 2 < m && c[i] > mid[k+1]) k++; if (m == 1) { at[i] = 0; w[i] = 1; continue; } at[i] = k; w[i] = (mid[k+1] - c[i])/(mid[k+1] - mid[k]); } }
  // stress[a][kind] (MPa) at P from unit slip (m) or opening on a rectangle of the fault, s1..s2 from the point o of its trace; not closer to its plane than near (km)
  static void source(const Elasticity &el, const Fault &f, const Frame &o, const double P[3], double s1, double s2, double d1, double d2, double near, double k[6][3]) {
    double X = P[0] - o.x, Y = P[1] - o.y, x = X*o.t[0] + Y*o.t[1], y = -X*o.t[1] + Y*o.t[0], z = P[2]; const double q = y*f.sd - (z + f.top)*f.cd; if (fabs(q) < near) { const double g = (q < 0 ? -near : near) - q; y += g*f.sd; z = std::min(0., z - g*f.cd); }
    double u[3][12], t[6]; okadaRectangle3(el.alpha(), f.sd, f.cd, f.top, s1, s2, d1, d2, x, y, z, u); const double c = o.t[0], s = o.t[1];
    for (int b = 0; b < 3; b++) { stressOf(u[b], el.lambda(), el.mu, t); k[0][b] = c*c*t[0] - 2*c*s*t[3] + s*s*t[1]; k[1][b] = s*s*t[0] + 2*c*s*t[3] + c*c*t[1]; k[2][b] = t[2]; k[3][b] = c*s*(t[0] - t[1]) + (c*c - s*s)*t[3]; k[4][b] = c*t[4] - s*t[5]; k[5][b] = s*t[4] + c*t[5]; } }   // from the fault's axes to x and y
  static void mean(const Elasticity &el, const Fault &f, const Frame &o, const BlockGrid &g, int b, double s1, double s2, double d1, double d2, double near, int points, double k[6][3]) {   // over a block, points along each side
    const int j = b % g.ny, i = b/g.ny % g.nx, r = b/g.ny/g.nx; const Gauss &X = gauss(g.dx < 1e3 ? points : 2), &Y = gauss(points), &Z = gauss(points); double t[6][3]; for (int a = 0; a < 6; a++) for (int c = 0; c < 3; c++) k[a][c] = 0;
    for (size_t u = 0; u < X.x.size(); u++) for (size_t v = 0; v < Y.x.size(); v++) for (size_t w = 0; w < Z.x.size(); w++) { const double P[3] = {g.x(i) + X.x[u]*g.dx, g.y(j) + Y.x[v]*g.dy, -(g.mid(r) + Z.x[w]*g.h(r))}, q = X.w[u]*Y.w[v]*Z.w[w]; source(el, f, o, P, s1, s2, d1, d2, near, t); for (int a = 0; a < 6; a++) for (int c = 0; c < 3; c++) k[a][c] += q*t[a][c]; } }

public:
  std::vector<double> pattern;                             // the plastic strain of the blocks in the steady flow under this fault, per m of its slip: [component][block]
  RockLink(const Elasticity &el, const Fault &f, const BlockGrid &g, double patch, double tol, bool ends, double eta = 2, int leaf = 24) : _f(f), _g(g) {
    const double L = f.nx*f.dx; _px = std::max(1, std::min(f.nx, (int)std::lround(L/patch))); vec ex(_px + 1), ez(1, f.ze[0]), cx(f.nx); for (int k = 0; k <= _px; k++) ex[k] = L*k/_px - .5*L; for (int i = 0; i < f.nx; i++) cx[i] = f.xs(i);
    for (int r = 1; r <= f.nz; r++) if (r == f.nz || f.ze[r] - ez.back() > .8*patch) ez.push_back(f.ze[r]);
    if (ez.size() > 2 && ez.back() - ez[ez.size()-2] < .4*patch) ez.erase(ez.end() - 2);
    _pz = ez.size() - 1; hats(ex, cx, _ix, _wx); hats(ez, f.zc, _iz, _wz);
    for (int r = 0; r < g.nz; r++) _volume.push_back(g.volume(r)); const int np = _px*_pz; _area.resize(np); Cloud B, S; const double near = .1*patch;
    for (int b = 0; b < g.n(); b++) { const int j = b % g.ny, i = b/g.ny % g.nx, r = b/g.ny/g.nx; B.add(g.x(i), g.y(j), -g.mid(r), .5*sqrt(g.dx*g.dx + g.dy*g.dy + g.h(r)*g.h(r))); }
    for (int r = 0; r < _pz; r++) for (int i = 0; i < _px; i++) { double P[3]; f.point(.5*(ex[i] + ex[i+1]), .5*(ez[r] + ez[r+1]), P); S.add(P[0], P[1], P[2], .5*hypot(ex[i+1] - ex[i], ez[r+1] - ez[r])); _area[r*_px + i] = (ex[i+1] - ex[i])*(ez[r+1] - ez[r])*wide(.5*(ex[i] + ex[i+1]), .5*(ez[r] + ez[r+1])); }
    // each patch has the direction of the middle of its stretch; per unit of potency (m km^2)
    std::vector<Frame> mid(_px); for (int i = 0; i < _px; i++) { const double s = .5*(ex[i] + ex[i+1]); double P[3]; const int c = std::max(0, std::min(f.nx - 1, (int)std::floor(s/f.dx + .5*f.nx))); f.point(s, 0, P); mid[i] = f.col[c]; mid[i].x = P[0]; mid[i].y = P[1]; }
    _H.reset(new HMatrix(B, S, 6, 3, [&](int b, int c, double *k) { const int i = c % _px, r = c/_px; double d2 = 0; for (int q = 0; q < 3; q++) d2 += pow(B.p[3*b + q] - S.p[3*c + q], 2); const double long_ = (ex[i+1] - ex[i])*wide(.5*(ex[i] + ex[i+1]), .5*(ez[r] + ez[r+1])); mean(el, f, mid[i], g, b, -.5*long_, .5*long_, ez[r], ez[r+1], near, sqrt(d2) < B.r[b] + S.r[c] ? 6 : sqrt(d2) < 2*(B.r[b] + S.r[c]) ? 3 : 2, (double (*)[3])k); for (int q = 0; q < 18; q++) k[q] /= _area[c]; }, tol, eta, leaf));
    if (ends) { _E.resize((size_t)6*g.n()*2*f.nz); parfor(2*f.nz, [&](int p, int e) { double k[6][3]; for (int c = p; c < e; c++) for (int b = 0; b < g.n(); b++) { const int r = c % f.nz; if (f.joined[c >= f.nz]) continue; const double h = .5*f.dx*f.w(c < f.nz ? 0 : f.nx - 1, r); mean(el, f, c < f.nz ? f.col.front() : f.col.back(), g, b, c < f.nz ? -ENDLESS : h, c < f.nz ? -h : ENDLESS, f.ze[r], f.ze[r+1], near, 2, k); for (int a = 0; a < 6; a++) _E[((size_t)c*6 + a)*g.n() + b] = (float)k[a][0]; } }); } }
  double megabytes() const { return _H->megabytes() + 4e-6*_E.size(); }
  int patches() const { return _px*_pz; }

  // stress of the blocks += from the slip (or its rate) of the cells, along strike and, where given, up dip; and of the rows beyond the two ends
  void toRock(const double *slip, const double *upDip, const double *ends, double *stress) const {
    vec q((size_t)3*patches(), 0.); for (int k = 0; k < (upDip ? 2 : 1); k++) { const double *v = k ? upDip : slip; double *o = &q[(size_t)k*patches()]; for (int r = 0; r < _f.nz; r++) { const double A = _f.dx*(_f.ze[r+1] - _f.ze[r]); for (int c = 0; c < (_pz > 1 ? 2 : 1); c++) { const double w = A*(c ? 1 - _wz[r] : _wz[r]); if (w == 0) continue; double *row = o + (size_t)(_iz[r] + c)*_px; const double *x = v + (size_t)r*_f.nx;
            if (_px == 1) for (int i = 0; i < _f.nx; i++) row[0] += w*x[i]; else for (int i = 0; i < _f.nx; i++) { const double q = w*_f.w(i, r)*x[i]; row[_ix[i]] += _wx[i]*q; row[_ix[i] + 1] += (1 - _wx[i])*q; } } } }
    _H->apply(q.data(), stress); if (ends && !_E.empty()) { fvec x(ends, ends + 2*_f.nz), o((size_t)6*_g.n()); cblas_sgemv(CblasColMajor, CblasNoTrans, 6*_g.n(), 2*_f.nz, 1.f, _E.data(), 6*_g.n(), x.data(), 1, 0.f, o.data(), 1); for (size_t i = 0; i < o.size(); i++) stress[i] += o[i]; } }
  // stress on the cells += from the strain (or its rate) of the blocks: along strike, up dip (where wanted), and normal (compression > 0)
  void toFault(const double *strain, double *tau, double *up, double *sig) const {
    const int nb = _g.n(), np = patches(); vec e(strain, strain + 6*nb), q((size_t)3*np, 0.); for (int a = 0; a < 6; a++) for (int b = 0; b < nb; b++) e[(size_t)a*nb + b] *= 1e3*_volume[b/(_g.nx*_g.ny)]; _H->applyT(e.data(), q.data());
    double *out[3] = {tau, up, sig}; for (int k = 0; k < 3; k++) { if (!out[k]) continue; const double *v = &q[(size_t)k*np], s = k == 2 ? -1 : 1; for (int r = 0; r < _f.nz; r++) for (int c = 0; c < (_pz > 1 ? 2 : 1); c++) { const double w = s*(c ? 1 - _wz[r] : _wz[r]); if (w == 0) continue; const double *row = v + (size_t)(_iz[r] + c)*_px; double *o = out[k] + (size_t)r*_f.nx;
          if (_px == 1) for (int i = 0; i < _f.nx; i++) o[i] += w*row[0]; else for (int i = 0; i < _f.nx; i++) o[i] += w*(_wx[i]*row[_ix[i]] + (1 - _wx[i])*row[_ix[i] + 1]); } } }

  // the steady flow at the blocks: means over 4 x 12 x 4 points. v is the velocity along strike of the side to the left of strike, so the strain rates are n t and t z. For a bent fault: by the
  // distance from the nearest point of its trace, which goes on straight beyond an open end; what lies beyond a joined end belongs to the other fault
  // left, right: what the flow on each side of the fault is multiplied by (see sides() in planar3d.cpp)
  // rate: of each column, where the fault does not slide at one rate everywhere (loading = rates): the pattern is then that of these rates, and fades within 50 km beyond an open end
  void setPattern(const SteadyFlow &s, double left = 1, double right = 1, const double *rate = NULL) {
    const int nb = _g.n(), m = _g.nx > 1 ? 4 : 1, row = _g.nx*_g.ny; pattern.assign((size_t)6*nb, 0.); parfor(row, [&](int from, int to) { for (int c0 = from; c0 < to; c0++) { const int j = c0 % _g.ny, i = c0/_g.ny;
      for (int p = 0; p < m; p++) for (int q = 0; q < 12; q++) { const double x = _g.x(i) + ((p + .5)/m - .5)*_g.dx, y = _g.y(j) + ((q + .5)/12 - .5)*_g.dy; const Frame *o = &_f.col[0]; double d, at = 0, size = 1;
        if (rate || _f.curved || _f.joined[0] || _f.joined[1]) { double best = 1e99; for (const Frame &c : _f.col) { const double g = pow(x - c.x, 2) + pow(y - c.y, 2); if (g < best) { best = g; o = &c; } } at = (x - o->x)*o->t[0] + (y - o->y)*o->t[1]; if ((o == &_f.col.front() && _f.joined[0] && at < -.5*_f.dx) || (o == &_f.col.back() && _f.joined[1] && at > .5*_f.dx)) continue; }
        if (rate) { const double over = (o == &_f.col.front() ? -at : o == &_f.col.back() ? at : 0) - .5*_f.dx; size = rate[o - &_f.col[0]]*(over <= 0 ? 1 : over < 50 ? .5*(1 + cos(M_PI*over/50)) : 0); }
        d = -(x - o->x)*o->t[1] + (y - o->y)*o->t[0] + _f.ze[_f.nz]*_f.cd; const double c = o->t[0], w = o->t[1];
        for (int r = 0; r < _g.nz; r++) { double n = 0, v = 0; for (int k = 0; k < 4; k++) { double gd, gz; s.rates(fabs(d), _g.ze[r] + (k + .5)/4*_g.h(r), gd, gz); n += gd; v += d < 0 ? -gz : gz; }
          n *= size*1e-3/(48*m)*(d < 0 ? right : left); v *= -size*1e-3/(48*m)*(d < 0 ? right : left); double *e = &pattern[(size_t)r*row + c0]; e[0] -= c*w*n; e[nb] += c*w*n; e[3*(size_t)nb] += (c*c - w*w)*n; e[4*(size_t)nb] += c*v; e[5*(size_t)nb] += w*v; } } } }); }   // u = t v(n.x, z), per m; z up
};
#endif
