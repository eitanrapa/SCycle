// An independent solution of the problem in 2D (two or more parallel vertical faults, nothing varies along strike), to test planar3d with make_input.py --two-d.
// Other formulas than planar3d throughout: stress from slip by the closed form of a screw dislocation in a half-space instead of from slip rates by Okada's; friction
// solved for the slip rate by Newton's method at every stage instead of integrated. It reads the same fields and input (the faults may differ in psi only). Usage: test_2d DIR [tolerance]  -> DIR/events_2d.csv
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
using namespace std; typedef vector<double> vec;
int main(int argc, char **argv)
{
  const string d = argv[1]; const double tol = argc > 2 ? atof(argv[2]) : 1e-4, YR = 3.15576e7, PI = M_PI; map<string, string> in; { ifstream f(d + "/run.in"); string l; while (getline(f, l)) { size_t e = l.find(" = "); if (l[0] != '#' && e != string::npos) in[l.substr(0, e)] = l.substr(e + 3); } }
  auto num = [&](const char *k, double def) { return in.count(k) ? atof(in[k].c_str()) : def; }; const int n = (int)num("nz", 0); auto rd = [&](const char *k, int m) { vec v(m, 0.); FILE *f = fopen((d + "/fields/" + k + ".f64").c_str(), "rb"); if (f) { if (fread(v.data(), 8, m, f) != (size_t)m) exit(1); fclose(f); } return v; };
  const double mu = 30e3, eta = .5*sqrt(30.*3.), f0 = .6, v0 = 1e-6, Vp = 1e-9, Ly = num("plateWidth", 200)*1e3, Tx = num("exteriorTime", 100)*YR, tmax = num("maxTime", 0)*YR, beta = num("fabric_beta", 0), gF = num("fabric_gammaF", 1), tC = num("fabric_tauC", 1), heal = num("cohesion_tauHeal", 0), Dh = num("cohesion_Dheal", 1); const bool fab = beta > 0, coh = heal > 0; vector<string> name; { istringstream q(in["faults"]); string f; while (q >> f) name.push_back(f); } const int F = name.size();
  vec ze = rd("A_ze", n + 1), a = rd("A_a", n), b = rd("A_b", n), Dc = rd("A_Dc", n), sN = rd("A_sN", n), tau0 = rd("A_tau", n), G = rd("A_creep", n), Ar = rd("A_creepA", n), band = rd("A_band", n), Cm = rd("A_Cmax", n), z(n); for (double &x : ze) x *= 1e3; for (int i = 0; i < n; i++) z[i] = .5*(ze[i] + ze[i+1]);
  vector<vec> K(F*F, vec(n*n)); for (int f = 0; f < F; f++) for (int g = 0; g < F; g++) { const double dist = f == g ? 0 : (num((name[g] + "_y0").c_str(), 0) - num((name[f] + "_y0").c_str(), 0))*1e3;   // stress on fault f from slip on fault g
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { auto k = [&](double c, double y) { return (z[i] - c)/((z[i] - c)*(z[i] - c) + y*y); }; K[f*F + g][i*n + j] = mu/(2*PI)*(k(ze[j+1], dist) - k(ze[j], dist) + k(-ze[j], dist) - k(-ze[j+1], dist)); } }
  const int NB = 30, M = F*n, W = fab ? M*NB : 0, S = 2*M + F + (coh ? M : 0) + W, oX = 2*M, oC = 2*M + F, oP = oC + (coh ? M : 0); vec Gb(n*NB), w(17); double sw = 0; auto ramp = [&](double x) { x = min(1., max(0., x)); return .5*(1 - cos(PI*x)); };
  for (int i = 0; i < n; i++) for (int j = 0; j < NB; j++) Gb[i*NB + j] = band[i] > 0 ? 100*Ar[i]*pow(1000., band[i]*ramp((1.5 - (j + .5)*.05)/.5)) : 0; for (int k = -8; k <= 8; k++) sw += w[k+8] = exp(-.5*k*k/4.); for (double &x : w) x /= sw;
  vec V(M); long ne = 0;
  auto rhs = [&](double t, const vec &y, vec &r) { ne++; double all = Vp*t; for (int f = 0; f < F; f++) all -= y[oX + f]; const double far = mu/Ly*all;
    for (int f = 0; f < F; f++) { double m = 0; for (int i = 0; i < n; i++) m += y[f*n + i]*(ze[i+1] - ze[i]); r[oX + f] = (m/ze[n] - y[oX + f])/Tx;
      for (int i = 0; i < n; i++) { const int q = f*n + i; double te = tau0[i] + far; for (int j = 0; j < n; j++) { double s = 0; for (int g = 0; g < F; g++) s += K[f*F + g][i*n + j]*(y[g*n + j] - y[oX + g]); te += s; }
        const double C = coh ? y[oC + q] : 0, A = a[i]*sN[i], E = 2*v0*exp(-y[M + q]/a[i]), P = te - C; double tf = P, v = 0;
        if (P > 0) { double lo = 0, hi = P; if (eta*E*sinh(min(P/A, 600.)) > .1*P) tf = min(P, A*asinh(P/eta/E)); for (int k = 0; k < 80; k++) { const double e = min(tf/A, 600.), g = tf + eta*E*sinh(e) - P; if (g > 0) hi = tf; else lo = tf; if (fabs(g) < 1e-12*P) break; const double x = tf - g/(1 + eta*E*cosh(e)/A); tf = x > lo && x < hi ? x : .5*(lo + hi); } v = E*sinh(tf/A); }
        V[q] = v; const double ts = te - eta*v, t3 = ts*ts*ts; double c = G[i]*t3; double g[NB];
        for (int j = 0; j < NB; j++) { const double F = fab ? 1 + beta*y[oP + q*NB + j] : 1; g[j] = Gb[i*NB + j]*t3*F*F*F; c += g[j]; }
        if (fab) for (int j = 0; j < NB; j++) { double e = 0; for (int k = -8; k <= 8; k++) { int l = j + k; if (l < 0) l = -l - 1; if (l < NB) e += w[k+8]*g[l]; } r[oP + q*NB + j] = e/100/gF*(1 - y[oP + q*NB + j]) - y[oP + q*NB + j]/tC; if (band[i] <= 0) r[oP + q*NB + j] = 0; }
        r[q] = v + c; r[M + q] = b[i]*v0/Dc[i]*(exp((f0 - y[M + q])/b[i]) - v/v0); if (coh) r[oC + q] = (Cm[i] - C)/heal - C*v/Dh; } } };
  vec y(S, 0.), y1(S), k1(S, 0.), k2(S, 0.), k3(S, 0.), k4(S, 0.); for (int f = 0; f < F; f++) { const vec p = rd((name[f] + "_psi").c_str(), n); copy(p.begin(), p.end(), y.begin() + M + f*n); } double t = 0, h = 1e-2, old = 1; long st = 0; FILE *fe = fopen((d + "/events_2d.csv").c_str(), "w"); fprintf(fe, "fault,onset_yr,duration_s,peakV_m_per_s,potency_m2\n"); vector<bool> on(F, false); vec t0(F), pk(F), p0(F); rhs(t, y, k1);
  while (t < tmax) { if (t + h > tmax) h = tmax - t; for (int i = 0; i < S; i++) y1[i] = y[i] + .5*h*k1[i]; rhs(t + .5*h, y1, k2); for (int i = 0; i < S; i++) y1[i] = y[i] + .75*h*k2[i]; rhs(t + .75*h, y1, k3); for (int i = 0; i < S; i++) y1[i] = y[i] + h*(2*k1[i] + 3*k2[i] + 4*k3[i])/9; rhs(t + h, y1, k4);
    double e = 0; for (int i = 0; i < 2*M; i++) e = max(e, fabs(h*(-5*k1[i]/72 + k2[i]/12 + k3[i]/9 - k4[i]/8))); for (int i = oP; i < S; i++) e = max(e, .1*fabs(h*(-5*k1[i]/72 + k2[i]/12 + k3[i]/9 - k4[i]/8))); e /= tol; if (!(e == e)) e = 1e6; if (e > 1) { h *= max(.2, .9*pow(e, -1/3.)); continue; }
    t += h; y.swap(y1); k1.swap(k4); st++; h *= min(3., max(.3, .9*pow(max(e, 1e-8), -.7/3)*pow(old, .4/3))); old = max(e, 1e-4);
    for (int f = 0; f < F; f++) { double v = 0, p = 0; for (int i = 0; i < n; i++) { v = max(v, V[f*n + i]); p += y[f*n + i]*(ze[i+1] - ze[i]); } if (!on[f] && v > 1e-2) { on[f] = true; t0[f] = t; pk[f] = 0; p0[f] = p; } if (on[f]) { pk[f] = max(pk[f], v); if (v < 1e-3) { on[f] = false; fprintf(fe, "%s,%.6f,%.2f,%.4f,%.1f\n", name[f].c_str(), t0[f]/YR, t - t0[f], pk[f], p - p0[f]); fflush(fe); } } } }
  fclose(fe); printf("test_2d: %ld steps, %ld evaluations\n", st, ne); return 0;
}
