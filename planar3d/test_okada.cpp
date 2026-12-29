// Is okada.hpp the field of a rectangle that slips sideways, slips up dip or opens under a free surface? By uniqueness it is if (1) the gradients are those of the displacement, (2) the stress is in
// equilibrium, (3) the surface carries no traction, (4) the displacement jumps by the slip across the rectangle and by nothing elsewhere on its plane, and (5) it dies out
// far away. (6) A very long strip must give the 2-D antiplane solution.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include "okada.hpp"
int main()
{
  const double mu = 30e3, nu = 0.25, la = 2*mu*nu/(1 - 2*nu), al = (la + mu)/(la + 2*mu); int bad = 0;
  auto check = [&](const char *what, double err, double tol) { printf("  %-62s %.1e  %s\n", what, err, err < tol ? "ok" : "FAILED"); if (!(err < tol)) bad++; };
  srand48(7);
  const char *kind[3] = {"right-lateral slip", "up-dip slip", "opening"}; double same = 0;
  for (int type = 0; type < 3; type++) for (double dip : {90., 60., 25., 0.}) {
    double sd = sin(dip*M_PI/180), cd = cos(dip*M_PI/180); if (dip == 90) { sd = 1; cd = 0; }
    const double J[3][3] = {{1, 0, 0}, {0, -cd, -sd}, {0, sd, -cd}};   // jump from the side above the plane to the side below
    const double top = 2, x1 = -5, x2 = 5, d1 = 0, d2 = 8, h = 1e-3; double e1 = 0, e2 = 0, e3 = 0, e4 = 0, e5 = 0, big = 0;
    auto f = [&](double x, double y, double z, double u[12]) { double v[3][12]; okadaRectangle3(al, sd, cd, top, x1, x2, d1, d2, x, y, z, v); for (int i = 0; i < 12; i++) u[i] = v[type][i];
      if (type == 0) { double w[12]; okadaRectangle(al, sd, cd, top, x1, x2, d1, d2, x, y, z, w); for (int i = 0; i < 12; i++) same = std::max(same, fabs(w[i] - u[i])); } };
    for (int n = 0; n < 400; n++) {
      double P[3] = {24*(drand48() - .5), 24*(drand48() - .5), -1 - 14*drand48()}, u[12], p[12], m[12], s[6], S[3][2][6], div[3] = {0, 0, 0}; f(P[0], P[1], P[2], u); stressOf(u, la, mu, s);
      double d = 1e9; for (double q = d1; q <= d2; q += .1) d = std::min(d, hypot(P[1] + q*cd, P[2] + top + q*sd)); if (d < 1 && fabs(P[0]) < 6.5) continue;
      double g = 0; for (int i = 3; i < 12; i++) g = std::max(g, fabs(u[i]));
      for (int j = 0; j < 3; j++) { double A[3] = {P[0], P[1], P[2]}, B[3] = {P[0], P[1], P[2]}; A[j] += h; B[j] -= h; f(A[0], A[1], A[2], p); f(B[0], B[1], B[2], m);
        for (int i = 0; i < 3; i++) e1 = std::max(e1, fabs((p[i] - m[i])/(2*h) - u[3 + 3*j + i])/g); stressOf(p, la, mu, S[j][0]); stressOf(m, la, mu, S[j][1]); }
      const int id[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}}; double sm = 0; for (int i = 0; i < 6; i++) sm = std::max(sm, fabs(s[i]));
      for (int i = 0; i < 3; i++) { for (int j = 0; j < 3; j++) div[i] += (S[j][0][id[i][j]] - S[j][1][id[i][j]])/(2*h); e2 = std::max(e2, fabs(div[i])/sm); }
    }
    for (int n = 0; n < 200; n++) { double u[12], s[6]; f(30*(drand48() - .5), 30*(drand48() - .5), 0, u); stressOf(u, la, mu, s); e3 = std::max(e3, std::max(fabs(s[2]), std::max(fabs(s[4]), fabs(s[5])))); for (int i : {0, 1, 3}) big = std::max(big, fabs(s[i])); }
    for (int n = 0; n < 200; n++) { double x = 16*(drand48() - .5), d = 12*drand48() - 1.5, a[12], b[12], q = 1e-7; if (fabs(fabs(x) - 5) < .2 || fabs(d) < .2 || fabs(d - 8) < .2) continue;   // n = (0, sin dip, -cos dip)
      f(x, -d*cd + q*sd, -(top + d*sd) - q*cd, a); f(x, -d*cd - q*sd, -(top + d*sd) + q*cd, b); double in = (fabs(x) < 5 && d > 0 && d < 8) ? 1 : 0; for (int i = 0; i < 3; i++) e4 = std::max(e4, fabs(a[i] - b[i] - in*J[type][i])); }
    double u[12]; f(3e4, 2e4, -1e4, u); e5 = std::max(fabs(u[0]), std::max(fabs(u[1]), fabs(u[2])));
    printf("%s, dip %g\n", kind[type], dip); check("gradients against differences of the displacement", e1, 1e-5); check("equilibrium: divergence of the stress / stress (1/km)", e2, 1e-4); check("traction at the surface / stress there", e3/big, 1e-11);
    check("jump across the plane: the slip inside, nothing outside", e4, 1e-5); check("displacement 36,000 km away", e5, 1e-6);
  }
  // on and near the lines that carry the edges on: the field is smooth there, the terms of the formula are not
  double e7 = 0; for (double dip : {90., 60.}) { const double sd = dip == 90 ? 1 : sin(dip*M_PI/180), cd = dip == 90 ? 0 : cos(dip*M_PI/180), top = 1; for (int line = 0; line < 8; line++) for (double L : {.4, 3., 40.}) {   // 0 to 3: below or above the left or right edge; 4 to 7: beyond the left or right end of the upper or lower edge
      if ((line == 2 || line == 3) && L*sd > .9) continue; const double x0 = line < 4 ? (line % 2 ? 5 : -5) : (line % 2 ? 5 + L : -5 - L), d0 = line < 2 ? 8 + L : line < 4 ? -L : line < 6 ? 0 : 8;
      auto at = [&](double u, double q, double s[3][6]) { const double x = line < 4 ? x0 + u : x0, d = line < 4 ? d0 : d0 + u; double g[3][12]; okadaRectangle3(al, sd, cd, top, -5, 5, 0, 8, x, -d*cd + q*sd, -(top + d*sd) - q*cd, g); for (int k = 0; k < 3; k++) stressOf(g[k], la, mu, s[k]); };
      double want[3][6] = {}, big = 0; for (int k = 0; k < 4; k++) { double t[3][6]; at(k < 2 ? (k ? 1e-3 : -1e-3) : 0, k < 2 ? 0 : k == 2 ? 1e-3 : -1e-3, t); for (int a = 0; a < 3; a++) for (int b = 0; b < 6; b++) want[a][b] += t[a][b]/4; } for (auto &r : want) for (double v : r) big = std::max(big, fabs(v));
      for (double off = 1e-15; off < 2e-5; off *= 1.7) for (int k = 0; k < 6; k++) { double t[3][6]; at(off*cos(k + .3), off*sin(k + .3), t); for (int a = 0; a < 3; a++) for (int b = 0; b < 6; b++) e7 = std::max(e7, fabs(t[a][b] - want[a][b])/big); } } }
  printf("near the lines beyond the edges\n"); check("stress against that a metre away on all sides", e7, 1e-3);
  printf("both functions for right-lateral slip\n"); check("largest difference", same, 1e-30);
  double e6 = 0; for (double z : {.3, 3., 9., 20.}) for (double y : {0., .5, 20.}) { double u[12], s[6]; okadaRectangle(al, 1, 0, 0, -1e5, 1e5, 4, 6, 0, y, -z, u); stressOf(u, la, mu, s); auto k = [&](double c) { return (z - c)/((z - c)*(z - c) + y*y); };
    double want = mu/(2*M_PI)*(k(6) - k(4) + k(-4) - k(-6)); e6 = std::max(e6, fabs(s[3] - want)/fabs(want)); }
  printf("long strip\n"); check("shear stress against the 2-D antiplane solution", e6, 1e-6); printf(bad ? "%d checks FAILED\n" : "all checks passed\n", bad); return bad != 0;
}
