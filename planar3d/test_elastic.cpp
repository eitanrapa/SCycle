// The fast stress operators against direct sums over all cells, and the time they take.
#include <chrono>
#include <cstdlib>
#include "elastic.hpp"
static vec rows(double fine, double h, double grow, double bottom) { vec z(1, 0.); while (z.back() < fine - 1e-9) z.push_back(z.back() + h); double s = h; while (z.back() < bottom - 1e-9) { s *= grow; z.push_back(z.back() + 1.6*s > bottom ? bottom : z.back() + s); } return z; }
int main()
{
  int bad = 0; Elasticity el = {30, .25}; srand48(3); auto check = [&](const char *w, double e, double tol) { printf("  %-66s %.1e  %s\n", w, e, e < tol ? "ok" : "FAILED"); if (!(e < tol)) bad++; };
  auto make = [&](double L, double dx, double fine, double bottom, double y0, double strike, double dip) { Fault f; f.nx = (int)lround(L/dx); f.dx = dx; f.y0 = y0; f.strike = strike; f.dip = dip; f.ze = rows(fine, dx, 1.15, bottom); f.nz = f.ze.size() - 1; f.setup(); return f; };
  for (double dip : {90., 60.}) {
    Fault f = make(30, 1, 8, 25, 0, 0, dip); SelfOperator K(el, f); int n = f.cells(); vec v(n), t(n, 0.), s(n, 0.), t2(n, 0.), s2(n, 0.); for (double &x : v) x = drand48(); K.apply(v.data(), t.data(), s.data());
    for (int i = 0; i < n; i++) { double P[3]; f.point(f.xs(i % f.nx), f.zc[i/f.nx], P); for (int j = 0; j < n; j++) { double a, b, x = f.xs(j % f.nx); int r = j/f.nx; traction(el, f, P, f, x - .5*f.dx, x + .5*f.dx, f.ze[r], f.ze[r+1], a, b); t2[i] += a*v[j]; s2[i] += b*v[j]; } }
    double e = 0, g = 0, m = 0; for (int i = 0; i < n; i++) { e = std::max(e, fabs(t[i] - t2[i])); g = std::max(g, fabs(s[i] - s2[i])); m = std::max(m, fabs(t2[i])); }
    printf("a fault on itself, dip %g (%d x %d cells)\n", dip, f.nx, f.nz); check("shear stress, FFT against direct sum, random slip", e/m, 1e-6); check("normal stress", g/m, 1e-6);
  }
  for (double ang : {0., 15., 40.}) {
    Fault f = make(40, 1, 10, 30, -8, -ang/2, 90), r = make(40, 1, 10, 30, 8, ang/2, ang == 40 ? 70 : 90); CrossOperator X(el, r, f); int n = f.cells(), m = r.cells(); vec v(n), t(m, 0.), s(m, 0.), t2(m, 0.), s2(m, 0.);
    for (int j = 0; j < n; j++) v[j] = exp(-pow((f.xs(j % f.nx) - 6)/9, 2) - pow(f.zc[j/f.nx]/12, 2))*(1 + .5*drand48())*(f.zc[j/f.nx] < 12 && fabs(f.xs(j % f.nx) - 6) < 11);   // with sharp edges, like a rupture
    X.apply(v.data(), t.data(), s.data());
    for (int i = 0; i < m; i++) { double P[3]; r.point(r.xs(i % r.nx), r.zc[i/r.nx], P); for (int j = 0; j < n; j++) { double a, b, x = f.xs(j % f.nx); int k = j/f.nx; traction(el, r, P, f, x - .5, x + .5, f.ze[k], f.ze[k+1], a, b); t2[i] += a*v[j]; s2[i] += b*v[j]; } }
    double e = 0, g = 0, a = 0; for (int i = 0; i < m; i++) { e = std::max(e, fabs(t[i] - t2[i])); g = std::max(g, fabs(s[i] - s2[i])); a = std::max(a, std::max(fabs(t2[i]), fabs(s2[i]))); }
    printf("one fault on another, strikes %g deg apart, %.1f km at the closest (%d blocks, rank up to %d)\n", ang, X.distance, X.blocks(), X.rank()); check("shear stress against direct sum", e/a, 3e-3); check("normal stress", g/a, 3e-3);
  }
  // Two faults that go on beyond their rectangles: each row at its own rate beyond each end, all below at one rate. As planar3d.cpp puts it together (the whole plane at the rate below:
  // no stress; the cells and the rows beyond the ends at what they slide faster), against the sum of all the pieces
  for (double ang : {0., 15., 30.}) { const double dip = ang == 30 ? 60 : 90;
    Fault f = make(40, 1, 10, 30, -8, -ang/2, dip), r = make(40, 1, 10, 30, 8, ang/2, 90); SelfOperator K(el, f); EndsOperator E(el, f); CrossOperator X(el, r, f); const int n = f.cells(), nz = f.nz; const double below = .7; vec v(n), u(n), w(2*nz), d(2*nz), t(n, 0.), s(n, 0.), t2(n, 0.), s2(n, 0.);
    for (int k = 0; k < 2*nz; k++) { w[k] = k < nz ? 1.5*exp(-pow((f.zc[k] - 20)/9, 2)) : 3*exp(-f.zc[k - nz]/12); d[k] = w[k] - below; }   // the left side creeps at depth, the right side has just broken
    for (int j = 0; j < n; j++) { const double x = f.xs(j % f.nx), g = .5 + x/40; v[j] = (1 - g)*w[j/f.nx] + g*w[nz + j/f.nx] + exp(-pow((x - 6)/9, 2) - pow(f.zc[j/f.nx]/8, 2)); u[j] = v[j] - below; }
    auto direct = [&](const Fault &g, vec &a, vec &b) { std::fill(a.begin(), a.end(), 0.); std::fill(b.begin(), b.end(), 0.); for (int i = 0; i < n; i++) { double P[3], p, q; g.point(g.xs(i % g.nx), g.zc[i/g.nx], P); auto add = [&](double x1, double x2, double z1, double z2, double slip) { traction(el, g, P, f, x1, x2, z1, z2, p, q); a[i] += p*slip; b[i] += q*slip; };
        for (int j = 0; j < n; j++) add(f.xs(j % f.nx) - .5, f.xs(j % f.nx) + .5, f.ze[j/f.nx], f.ze[j/f.nx + 1], v[j]); for (int k = 0; k < nz; k++) { add(20, ENDLESS, f.ze[k], f.ze[k+1], w[nz + k]); add(-ENDLESS, -20, f.ze[k], f.ze[k+1], w[k]); } add(-ENDLESS, ENDLESS, f.ze[nz], ENDLESS, below); } };
    auto worst = [&](const vec &a, const vec &b, double m) { double e = 0; for (int i = 0; i < n; i++) e = std::max(e, fabs(a[i] - b[i])); return e/m; }; auto top = [](const vec &a) { double m = 0; for (double x : a) m = std::max(m, fabs(x)); return m; };
    printf("faults that go on beyond their ends and below, strikes %g deg apart, dip %g\n", ang, dip); K.apply(u.data(), t.data(), s.data()); E.apply(d.data(), t.data(), s.data()); direct(f, t2, s2); check("shear stress on the fault itself against the sum of all pieces", worst(t, t2, top(t2)), 1e-4); check("normal stress", worst(s, s2, top(t2)), 1e-4);   // ends at ENDLESS: 3e-5
    std::fill(t.begin(), t.end(), 0.); std::fill(s.begin(), s.end(), 0.); X.apply(u.data(), t.data(), s.data(), d.data()); direct(r, t2, s2); const double m = std::max(top(t2), top(s2)); check("shear stress on the other fault", worst(t, t2, m), 3e-3); check("normal stress on the other fault", worst(s, s2, m), 3e-3);
  }
  Fault A = make(120, .4, 24, 60, -10, -7.5, 90), B = make(120, .4, 24, 60, 10, 7.5, 90); auto now = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
  double t0 = now(); SelfOperator K(el, A); double t1 = now(); CrossOperator X(el, B, A); double t2 = now(); EndsOperator E(el, A); double t6 = now(); vec w(2*A.nz, 1.); vec v(A.cells(), 1.), t(A.cells()), s(A.cells()); K.apply(v.data(), t.data(), s.data()); double t3 = now(); for (int i = 0; i < 20; i++) K.apply(v.data(), t.data(), s.data()); double t4 = now(); for (int i = 0; i < 20; i++) X.apply(v.data(), t.data(), s.data()); double t5 = now(); for (int i = 0; i < 20; i++) E.apply(w.data(), t.data(), s.data()); double t7 = now();
  printf("%d x %d cells of 0.4 km per fault: built in %.1f + %.1f + %.1f s; self %.1f ms (%.0f MB), other fault %.1f ms (%.0f MB, %d blocks, rank up to %d, %.1f km apart), beyond the ends %.1f ms (%.0f MB), one core\n", A.nx, A.nz, t1 - t0, t2 - t1, t6 - t2, 50*(t4 - t3), K.megabytes(), 50*(t5 - t4), X.megabytes(), X.blocks(), X.rank(), X.distance, 50*(t7 - t5), E.megabytes());
  printf(bad ? "%d checks FAILED\n" : "all checks passed\n", bad); return bad != 0;
}
