#include <cstdio>
#include "okada.hpp"
// Motion of the surface over slip on rectangles, for test_surface_motion.py. Input: "R x y strike length top bottom slip" (km, middle of the top edge; vertical; right-lateral m), "D x y strike dip length top bottom slip" (dips to
// the right of strike; x, y: where its plane comes to the surface; top and bottom down dip from there) and "P x y"; output: x, y, up (m)
#include <vector>
int main() { char c; std::vector<std::vector<double>> R, P; while (scanf(" %c", &c) == 1) { std::vector<double> v(c == 'R' ? 7 : c == 'D' ? 8 : 2); for (double &x : v) if (scanf("%lf", &x) != 1) return 1; if (c == 'R') v.insert(v.begin() + 3, 90.); (c == 'P' ? P : R).push_back(v); }
  for (auto &p : P) { double s[3] = {0, 0, 0}; for (auto &r : R) { const double a = r[2]*M_PI/180, C = cos(a), S = sin(a), X = p[0] - r[0], Y = p[1] - r[1]; const bool up = r[3] == 90; double u[12]; okadaRectangle(2/3., up ? 1 : sin(r[3]*M_PI/180), up ? 0 : cos(r[3]*M_PI/180), 0, -.5*r[4], .5*r[4], r[5], r[6], X*C + Y*S, -X*S + Y*C, 0, u); s[0] += r[7]*(u[0]*C - u[1]*S); s[1] += r[7]*(u[0]*S + u[1]*C); s[2] += r[7]*u[2]; } printf("%.9g %.9g %.9g\n", s[0], s[1], s[2]); } }
