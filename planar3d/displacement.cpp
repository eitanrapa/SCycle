#include <cstdio>
#include "okada.hpp"
// Motion of the surface over slip on rectangles, for test_surface_motion.py. Input: "R x y strike length top bottom slip" (km, middle of the top edge; vertical; right-lateral m) and "P x y"; output: x, y, up (m)
#include <vector>
int main() { char c; std::vector<std::vector<double>> R, P; while (scanf(" %c", &c) == 1) { std::vector<double> v(c == 'R' ? 7 : 2); for (double &x : v) if (scanf("%lf", &x) != 1) return 1; (c == 'R' ? R : P).push_back(v); }
  for (auto &p : P) { double s[3] = {0, 0, 0}; for (auto &r : R) { const double a = r[2]*M_PI/180, C = cos(a), S = sin(a), X = p[0] - r[0], Y = p[1] - r[1]; double u[12]; okadaRectangle(2/3., 1, 0, 0, -.5*r[3], .5*r[3], r[4], r[5], X*C + Y*S, -X*S + Y*C, 0, u); s[0] += r[6]*(u[0]*C - u[1]*S); s[1] += r[6]*(u[0]*S + u[1]*C); s[2] += r[6]*u[2]; } printf("%.9g %.9g %.9g\n", s[0], s[1], s[2]); } }
