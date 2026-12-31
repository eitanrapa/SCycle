/*
 * Earthquake cycles on two or more flat faults of any strike and dip in an elastic half-space (quasi-dynamic).
 *
 * Each cell slides by rate-and-state friction (aging law) and creeps at the same shear stress by the power law of its root, so that a fault surface
 * reaches down through the ductile crust. Slip is along strike. Unknowns per cell: state psi, shear stress tau, normal stress sig, slip; with the
 * stage 5 laws of SCycle also cohesion C and, at points across each root, the fabric Phi.
 *
 *   V = 2 v0 exp(-psi/a) sinh((tau - C)/(a sig)),   dpsi/dt = (b v0/Dc) (exp((f0 - psi)/b) - |V|/v0)
 *   Vc = (G + root sum) tau^n                       creep of the rock outside the band, and of the band's points: A w (1 + beta Phi)^n tau^n
 *   dtau/dt = K (V + Vc - Ve) + load - eta dV/dt    eta = mu/(2 cs); K from elastic.hpp, all faults on all faults
 *   dsig/dt = N (V + Vc - Ve) + load - (sig - sig0)/T
 *
 * Beyond its ends and below, each fault goes on at the rate Ve of its exterior. loading = backslip: Ve = plateRate (one fault). loading = plates:
 * the exterior slips after the fault itself with the time constant exteriorTime, so nothing fixes how the faults share the motion: beyond each end every depth after the
 * mean slip at that depth of the nearer half (exteriorBySide = 0: of the whole length, which moves the ground beyond one half when the other breaks; exteriorByDepth = 0: all
 * of it after the mean of the whole fault, which pushes at the locked ends of a fault whose root creeps), below after the mean of the whole fault. Two plates, plateWidth across together, move past each other at plateRate and are strained by what the exteriors do not take up. Faults
 * at an angle to the plates also move them together or apart. The stress P across the plates that this builds up squeezes or opens the faults and, on a fault at an angle, also
 * drives it or holds it back. The crust yields: P, and the normal stress on the faults, relax with the time constant relaxNormal (0: never).
 * loading = rates: every fault has its own long-term rate (<fault>_rate.f64, one per column; left-lateral < 0), as in a block model. Slip at these rates strains nothing, around bends and junctions either, and the rock below flows with
 * it; only what slip and flow depart from it (the back-slip of the locked parts) puts stress on anything. So the network shares the motion in the long run as given, and nothing goes on beyond ends or below. The motion of the ground is then
 * the given steady one plus what these departures add. Earthquakes can be put in at their dates (imposed = FILE, with loading = rates): lines of "year slip PATH [factor]", PATH with the slip of every cell (m, as for stress below), or
 * "year stress PATH [factor]" for one on a fault that is not among these: its change of the shear stress and then of the normal stress of every cell, and of the stress of the blocks (six components in turn), in MPa.
 *
 * A straight fault that has slipped everywhere alike strains nothing. A bent one does: even slip builds up shear stress that holds it back, a little more with every metre, and without end in elastic rock.
 * Real crust deforms around a bend instead. So the shear stress from the even slip of each bent fault relaxes with the time constant relaxBends (0: never, and then a bent fault cannot keep up with the
 * plates). Where a fault is joined to one that carries its slip on (<fault>_goesOn), the even slip is that of both; what the slip of the faults at a junction does not add up to is not relaxed.
 *
 * Usage: planar3d run.in transfer [friction]     what every earthquake so far did to the stress on the other faults (see transfer())
 *        planar3d run.in stress SLIP            what a given slip of all cells does to the stress on them: SLIP has right-lateral slip (m) as doubles, faults in order, row by row from the top, along strike in
 *                                 each row; stress.f64 in outputDir gets the change of the shear stress (MPa, > 0: drives right-lateral slip) and then of the normal stress. For a start from a slip model
 *        planar3d run.in steady                 with loading = rates: the state late in a cycle, when the stress below the locked parts changes no more. Cells whose friction weakens with slip rate (a < b) hold; steady.f64 in outputDir gets
 *                                 the slip rate of every cell at which that is so (m/s), what then loads each (shear and normal stress, MPa/s: 0 but on those that hold), and the flow of the blocks (1/s, six components in turn)
 *        planar3d run.in          keys: README.md; per-cell fields are written by make_input.py. SIGTERM or Ctrl-C: finish the step, write a checkpoint, stop;
 * starting again goes on from it.
 */
#include <csignal>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <sys/stat.h>
#include "rock.hpp"
#include "surface.hpp"
#include "oblique.hpp"
static const double YEAR = 3.15576e7;
static volatile sig_atomic_t stopSignal = 0;
static void onSignal(int s) { stopSignal = s; }
static void die(const std::string &m) { fprintf(stderr, "Error: %s\n", m.c_str()); exit(1); }

class Input
{
  std::map<std::string, std::string> _k; mutable std::map<std::string, bool> _read;
public:
  explicit Input(const char *file) { std::ifstream f(file); if (!f) die(std::string("cannot open ") + file); std::string l;
    while (std::getline(f, l)) { l = l.substr(0, l.find('#')); const size_t e = l.find(" = "); if (e == std::string::npos) continue; auto trim = [](std::string s) { const size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t\r"); return a == std::string::npos ? std::string() : s.substr(a, b - a + 1); };
      const std::string k = trim(l.substr(0, e)); if (_k.count(k)) die("key given twice: " + k); _k[k] = trim(l.substr(e + 3)); } }
  bool has(const std::string &k) const { return _k.count(k) > 0; }
  std::string text(const std::string &k, const std::string &def = "") const { _read[k] = true; auto i = _k.find(k); return i == _k.end() ? def : i->second; }
  double num(const std::string &k, double def) const { if (!has(k)) { _read[k] = true; return def; } const std::string s = text(k); char *e; const double v = strtod(s.c_str(), &e); if (e == s.c_str() || *e) die("not a number: " + k + " = " + s); return v; }
  double num(const std::string &k) const { if (!has(k)) die("missing key: " + k); return num(k, 0.); }
  void unread() const { for (auto &p : _k) if (!_read.count(p.first)) die("unknown key: " + p.first); }
};

static vec readTable(const std::string &p) { FILE *f = fopen(p.c_str(), "rb"); if (!f) die("cannot read " + p); vec v; double x; while (fread(&x, 8, 1, f) == 1) v.push_back(x); fclose(f); return v; }
static vec readField(const std::string &path, size_t n, bool optional = false)
{
  FILE *f = fopen(path.c_str(), "rb"); if (!f) { if (optional) return vec(); die("cannot open " + path); }
  vec v(n); const size_t m = fread(v.data(), 8, n, f); char c; const bool more = fread(&c, 1, 1, f) == 1; fclose(f); if (m != n || more) die("wrong size: " + path); return v;
}
static void vexp(double *x, int n) {
#ifdef __APPLE__
  vvexp(x, x, &n);
#else
  for (int i = 0; i < n; i++) x[i] = exp(x[i]);
#endif
}

// s[j] = sum over k < m of w[k] x[j + k], for j < n: in blocks of 16, which the compiler keeps in vector registers; reads x up to 16 places past the end
static void movingSum(const double *x, const double *w, int m, int n, double *s)
{
  for (int j = 0; j < n; j += 16) { double c[16] = {}; for (int k = 0; k < m; k++) for (int l = 0; l < 16; l++) c[l] += w[k]*x[j + k + l]; for (int l = 0; l < std::min(16, n - j); l++) s[j + l] = c[l]; }
}

struct Model
{
  Elasticity el; std::vector<Fault> f; std::vector<std::shared_ptr<SelfOperator>> self; std::vector<std::shared_ptr<EndsOperator>> ends;
  bool byDepth = true, bySide = true; std::vector<int> firstRow; vec ve; int nRows = 0;   // first row of a fault among all; rate of the exterior beyond the left end (x < 0) at each row, beyond the right end at each row, below each fault
 std::vector<std::unique_ptr<CrossOperator>> cross; std::vector<int> pairR, pairF;
  // bent faults, joined ones and ones that touch (surface.hpp): the operator of a fault on itself, and of each pair, where the one for planes does not do; else NULL
  std::vector<std::unique_ptr<SurfaceOperator>> bent, bentPair; bool anyBent = false; vec W; struct Local { double t[2], n[2]; }; std::vector<Local> loc;   // loc: strike and normal at each cell
  std::vector<std::array<double, 2>> reach;               // strike of a fault, a mean over the stretch of the plate boundary that all faults cover; how it moves the plates past each other and apart
  // stress on the other fault of pair c from the slip of its fault alone
  void onOther(size_t c, const double *slip, double *t, double *s) const { if (bentPair[c]) bentPair[c]->apply(slip, 0, NULL, t, s); else cross[c]->apply(slip, t, s); }
  // the same from slip along strike and up dip; t2: the stress along dip, where the other fault can slip there too
  void onOther2(size_t c, const double *slip, const double *up, double *t, double *t2, double *s) const { if (!twoPair[c]) { onOther(c, slip, t, s); return; } const double *v[2] = {slip, up}, z[2] = {0, 0}; double *out[3] = {t, t2, s}; twoPair[c]->apply(v, z, NULL, out); }
  void survey() {
    loc.resize(N); reach.resize(f.size()); double lo = 1e99, hi = -1e99; for (const Fault &g : f) { for (int i = 0; i < g.cells(); i++) { const Frame &c = g.col[i % g.nx]; loc[g.first + i] = g.curved ? Local{{c.t[0], c.t[1]}, {c.n[0], c.n[1]}} : Local{{g.t[0], g.t[1]}, {g.n[0], g.n[1]}}; } for (int e = 0; e < 2; e++) { const Frame &c = e ? g.col.back() : g.col.front(); const double x = c.x + (e ? .5 : -.5)*g.dx*c.t[0]; lo = std::min(lo, x); hi = std::max(hi, x); } }
    // cells that move as one feel one load: with the strike of each its own, those at a bend would drift apart, and no stress would hold them together
    for (const Group &g : groups) if (f[owner[g.first]].curved) { Local m = {{0, 0}, {0, 0}}; for (int i = g.first; i < g.first + g.n; i++) for (int c = 0; c < 2; c++) { m.t[c] += loc[i].t[c]; m.n[c] += loc[i].n[c]; } const double t = hypot(m.t[0], m.t[1]), n = hypot(m.n[0], m.n[1]); for (int c = 0; c < 2; c++) { m.t[c] /= t; m.n[c] /= n; } for (int i = g.first; i < g.first + g.n; i++) loc[i] = m; }
    for (size_t k = 0; k < f.size(); k++) { const Fault &g = f[k]; if (g.plane()) { reach[k] = {{g.t[0], g.t[1]}}; continue; } double a = 0, b = 0; for (const Frame &c : g.col) { const double w = fabs(g.dx*c.t[0])/(hi - lo); a += w*c.t[0]; b += w*c.t[1]; }
      for (int e = 0; e < 2; e++) if (!g.joined[e]) { const Frame &c = e ? g.col.back() : g.col.front(); const double x = c.x + (e ? .5 : -.5)*g.dx*c.t[0], w = std::max(0., e == (c.t[0] > 0) ? hi - x : x - lo)/(hi - lo); a += w*c.t[0]; b += w*c.t[1]; } reach[k] = {{a, b}}; } }
  // faults that slip up and down dip as well (oblique.hpp): friction acts on the size of the shear stress and slips along it. Second components in the state: shear stress along dip, up-dip slip, their exteriors
  std::vector<char> oblique; bool anyOblique = false; std::vector<std::unique_ptr<ObliqueSelf>> twoSelf; std::vector<std::unique_ptr<ObliquePair>> twoOwn, twoPair; double plate2 = 0; vec ve2, size1, dir1, dir2, W1, W2, U2, T2; int oTau2 = 0, oSlip2 = 0, oExt2 = 0;
  int N = 0, nBand = 0, nRoot = 0; double strength = 0, leastSig = 0, eta, f0, v0, plate, width, extTime, relax, creepN, beta = 0, gammaF = 1, tauC = 1, healT = 1, healD = 1; bool plates, fabric = false, cohesive = false, creeps = false;
  vec a, b, Dc, sig0, G, Cmax, area, total;                // per cell; area/total: weight in the fault's mean
  std::vector<int> owner, root, rootOf;                    // fault of a cell; index among the root cells (-1: none), and back
  vec Gb, avg; int avgHalf = 0;                            // creep coefficient of each point across the root times its width; weights of the strain-rate average
  double dy = 0; long evaluations = 0; mutable std::vector<double> V, Vc, U, T, S;
  // offsets in the state vector: psi, tau, sig, slip, then the exterior slip in the order of ve, P, C, Phi
  int oPsi, oTau, oSig, oSlip, oExt, oP, oC, oPhi, oRock, size;
  // rock that flows (rock.hpp): stress of the blocks in the state; each fault's own steady flow goes on wherever its plane does in elastic rock, so the blocks have only what departs from it
  // the shear stress at every cell from a metre of even slip on fault k and on what carries it on (see relaxBends above); the part of it that has not relaxed yet is in the state at oBend
  struct Even { int k; std::vector<int> along; vec g; }; std::vector<Even> even; double relaxBends = 0; int oBend = 0;
  void evenSlip(const std::vector<int> &goesOn) {
    for (int k = 0; k < (int)f.size(); k++) { if (f[k].plane() || (f[k].joined[0] && f[k].joined[1]) || ((f[k].joined[0] || f[k].joined[1]) && goesOn[k] < 0)) continue; Even e; e.k = k; for (int j = k; j >= 0; j = goesOn[j]) { if (std::find(e.along.begin(), e.along.end(), j) != e.along.end()) die("goesOn: the faults go round in a circle"); e.along.push_back(j); }
      vec t(N, 0.), s(N, 0.); for (int j : e.along) { const vec one(f[j].cells(), 1.), rows(2*(size_t)f[j].nz, 1.); if (bent[j]) bent[j]->apply(one.data(), 1, rows.data(), &t[f[j].first], &s[f[j].first]); for (size_t c = 0; c < cross.size(); c++) if (pairF[c] == j && bentPair[c]) bentPair[c]->apply(one.data(), 1, rows.data(), &t[f[pairR[c]].first], &s[f[pairR[c]].first]); }
      average(t.data()); for (int i = 0; i < N; i++) if (!(fabs(t[i]) < 4*el.mu/f[owner[i]].dx)) { char w[300]; snprintf(w, sizeof w, "even slip on %s puts %.3g MPa per metre on a cell of %s, at x = %.1f km along strike and %.1f km depth: more than a cell does to itself, so the stress operators are wrong", f[k].name.c_str(), t[i], f[owner[i]].name.c_str(), f[owner[i]].xs((i - f[owner[i]].first) % f[owner[i]].nx), f[owner[i]].top + f[owner[i]].zc[(i - f[owner[i]].first)/f[owner[i]].nx]*f[owner[i]].sd); die(w); }
      e.g = t; even.push_back(e); } }
  // Rock of another viscosity on the left side of the faults in 'boundary' (seen along their strike): leftViscosity times that of the right side at the same strain rate. rockF: what that makes of the flow
  // coefficient of each block, a mean over the block. The steady flow under such a fault is the one for equal sides times a factor on each side: with the velocities +-1/2 on the two sides of the cut both
  // solve the same equation on their own side, and the stress is the same from both sides below the cut if leftViscosity (left factor)^(1/n) = (right factor)^(1/n); they add up to 2 for the slip to be 1.
  // Stiffness: the same faults may part rocks of different rigidity. Slip then also changes the clamping, by a multiple of its gradient along strike (plane strain, slip along the boundary of two half-planes):
  // compression += bimaterial d(slip)/dx, bimaterial = -beta mu*/2, beta = (1 - 2 nu)/(2 (1 - nu)) (muL - muR)/(muL + muR), mu* = mu/(1 - nu)/(1 - beta^2), mu the harmonic mean of the two. It is the only effect of the
  // contrast here; next, before: the fault that goes on from the end or the start of each, or -1.
  double bimaterial = 0; std::vector<int> next, before;
  void clamp(const double *v, double *s) const { for (size_t k = 0; k < f.size(); k++) if (boundary[k]) { const Fault &g = f[k]; const int nx = g.nx; for (int r = 0; r < g.nz; r++) for (int i = 0; i < nx; i++) { const int c = g.first + r*nx + i; const int a = i > 0 ? c - 1 : before[k] >= 0 ? f[before[k]].first + (r + 1)*f[before[k]].nx - 1 : c, b = i < nx - 1 ? c + 1 : next[k] >= 0 ? f[next[k]].first + r*f[next[k]].nx : c;
          s[c] += bimaterial*(v[b] - v[a])/(((a != c) + (b != c))*g.dx); } } }
  std::vector<char> boundary; double leftViscosity = 1; vec rockF; int oFlow = 0; bool keepFlow = false;   // oFlow: strain of each block that departs from the faults' steady flow, summed up in the state for the snapshots
  void sides(double &left, double &right) const { const double r = pow(leftViscosity, -rockN); left = 2*r/(1 + r); right = 2/(1 + r); }
  void divideRock() { rockF.assign(nRock, 1.); const double r = pow(leftViscosity, -rockN); for (int b = 0; b < nRock; b++) { const int j = b % grid.ny, i = b/grid.ny % grid.nx; int l = 0; for (int p = 0; p < 8; p++) for (int q = 0; q < 8; q++) { const double x = grid.x(i) + ((p + .5)/8 - .5)*grid.dx, y = grid.y(j) + ((q + .5)/8 - .5)*grid.dy; double best = 1e99; const Frame *o = NULL;
          for (size_t k = 0; k < f.size(); k++) if (boundary[k]) for (const Frame &c : f[k].col) { const double g = pow(x - c.x, 2) + pow(y - c.y, 2); if (g < best) { best = g; o = &c; } } l += -(x - o->x)*o->t[1] + (y - o->y)*o->t[0] > 0; } rockF[b] = (l*r + (64 - l))/64; } }
  BlockGrid grid; std::unique_ptr<BlockOperator> blocks; std::vector<std::unique_ptr<RockLink>> link; vec rockA, flow; double rockN = 3; int nRock = 0;

  // Rows much taller than the cells are long: groups of cells along strike, about as long as the row is tall, move as one. Narrow cells in the weak rock
  // at depth would otherwise dictate the time step.
  struct Group { int first, n; }; std::vector<Group> groups;
  void average(double *q) const { for (const Group &g : groups) { double s = 0; for (int i = 0; i < g.n; i++) s += q[g.first + i]; s /= g.n; for (int i = 0; i < g.n; i++) q[g.first + i] = s; } }

  void layout() { oPsi = 0; oTau = N; oSig = 2*N; oSlip = 3*N; oExt = 4*N; oP = oExt + 2*nRows + f.size(); oC = oP + 1; oPhi = oC + (cohesive ? N : 0); oRock = oPhi + (fabric ? nRoot*nBand : 0); size = oRock + 6*nRock; if (anyOblique) { oTau2 = size; oSlip2 = oTau2 + N; oExt2 = oSlip2 + N; size = oExt2 + 2*nRows + f.size(); for (vec *q : {&size1, &dir1, &dir2, &W1, &W2, &U2, &T2}) q->assign(N, 0.); } if (relaxBends > 0) { oBend = size; size += N; } if (keepFlow && nRock) { oFlow = size; size += 6*nRock; } flow.assign(6*nRock, 0.); V.resize(N); Vc.assign(N, 0.); U.resize(N); T.resize(N); S.resize(N); }

  // loading = rates: the long-term rate of each cell; the sense in which each fault slips in the long run (+1 right-lateral, -1); the flow of the blocks while every fault slides at its rate
  bool given = false; vec rate, way, steady;
  // what slip rates u and flow e, both less the long-term ones, do to the stress on the cells (t shear, s normal) and in the blocks (b)
  void respond(const double *u, const double *e, double *t, double *s, double *b) const {
    for (size_t k = 0; k < f.size(); k++) { const int o = f[k].first; if (bent[k]) bent[k]->apply(u + o, 0, NULL, t + o, s + o); else self[k]->apply(u + o, t + o, s + o); }
    for (size_t c = 0; c < pairR.size(); c++) { const int r = f[pairR[c]].first, o = f[pairF[c]].first; if (bentPair[c]) bentPair[c]->apply(u + o, 0, NULL, t + r, s + r); else cross[c]->apply(u + o, t + r, s + r, NULL); }
    if (nRock) { blocks->apply(e, b); for (size_t k = 0; k < f.size(); k++) { const int o = f[k].first; link[k]->toRock(u + o, NULL, NULL, b); link[k]->toFault(e, t + o, NULL, s + o); } } }

  // power-law flow of the blocks under their stress; engineering shear strains
  void flowRates(const double *s) { const int m = nRock, row = m/grid.nz; for (int i = 0; i < m; i++) { const double p = (s[i] + s[m+i] + s[2*m+i])/3, a = s[i] - p, b = s[m+i] - p, c = s[2*m+i] - p, u = s[3*m+i], v = s[4*m+i], w = s[5*m+i], t2 = .5*(a*a + b*b + c*c) + u*u + v*v + w*w, g = rockA[i/row]*(rockF.empty() ? 1 : rockF[i])*(rockN == 3 ? t2 : pow(t2, .5*(rockN - 1)));
      flow[i] = .5*g*a; flow[m+i] = .5*g*b; flow[2*m+i] = .5*g*c; flow[3*m+i] = g*u; flow[4*m+i] = g*v; flow[5*m+i] = g*w; } }

  double beyond(double x) const { return strength <= 0 ? x : x > strength ? x - strength : x < -strength ? x + strength : 0; }   // the stress that makes the crust yield

  void rates(const vec &y, vec &d)
  {
    evaluations++; const double *psi = &y[oPsi], *tau = &y[oTau], *sig = &y[oSig];
    // a fault does not open: friction has at least this share of the normal stress at the start
    static vec held; if (leastSig > 0) { bool low = false; for (int i = 0; i < N && !low; i++) low = sig[i] < leastSig*sig0[i]; if (low) { held.assign(sig, sig + N); for (int i = 0; i < N; i++) held[i] = std::max(held[i], leastSig*sig0[i]); sig = held.data(); } } const double *const real = &y[oSig];
    const int nf = f.size(), below = 2*nRows; ve.assign(below + nf, given ? 0. : plate);
    static vec dVt; dVt.resize(N);
    if (anyOblique) { const double *t2 = &y[oTau2]; for (int i = 0; i < N; i++) { if (!oblique[owner[i]]) { size1[i] = tau[i]; dir1[i] = 1; dir2[i] = 0; continue; } const double m = sqrt(tau[i]*tau[i] + t2[i]*t2[i]); size1[i] = m; dir1[i] = m > 0 ? tau[i]/m : 1; dir2[i] = m > 0 ? t2[i]/m : 0; } tau = size1.data(); }
    parfor(N, [&](int p, int q) { double e[512];
      for (int i0 = p; i0 < q; i0 += 256) { const int n = std::min(256, q - i0);
        for (int k = 0; k < n; k++) { const int i = i0 + k; double x = tau[i]; if (cohesive) { const double C = y[oC + i]; x = x > C ? x - C : x < -C ? x + C : 0; } x /= a[i]*sig[i]; const double s = psi[i]/a[i]; e[k] = x - s; e[n+k] = -x - s; }
        vexp(e, 2*n);
        for (int k = 0; k < n; k++) { const int i = i0 + k; V[i] = v0*(e[k] - e[n+k]); dVt[i] = v0*(e[k] + e[n+k])/(a[i]*sig[i]); if (cohesive && fabs(tau[i]) <= y[oC + i]) dVt[i] = 0; } } });
    if (creeps) parfor(N, [&](int p, int q) { const int h = avgHalf; vec pad(nBand + 2*h + 16, 0.), mean(nBand); double *g = &pad[h], *s = mean.data(); for (int i = p; i < q; i++) {
        const double t = tau[i], tn = creepN == 3 ? t*t*t : (t > 0 ? pow(t, creepN) : -pow(-t, creepN)); double v = G[i]*tn; const int r = root[i];
        if (r >= 0) { const double *c = &Gb[(size_t)r*nBand];
          if (!fabric) for (int j = 0; j < nBand; j++) v += c[j]*tn;
          else { const double *Phi = &y[oPhi + (size_t)r*nBand]; double *dPhi = &d[oPhi + (size_t)r*nBand];
            if (creepN == 3) for (int j = 0; j < nBand; j++) { const double F = 1 + beta*Phi[j]; g[j] = c[j]*tn*F*F*F; } else for (int j = 0; j < nBand; j++) g[j] = c[j]*tn*pow(1 + beta*Phi[j], creepN);
            double c8[8] = {}; for (int j = 0; j < nBand; j += 8) for (int l = 0; l < 8; l++) c8[l] += g[j + l];   // zeros beyond the band
            for (double q8 : c8) v += q8;
            const double w = 1/(2*dy*1e3);                 // g is a slip rate over the two points at +-y: shear rate = g/(2 dy)
            for (int k = 0; k < h; k++) g[-1 - k] = k < nBand ? g[k] : 0;   // the two sides mirror each other; beyond the band nothing shears
            movingSum(g - h, avg.data(), 2*h + 1, nBand, s);
            for (int j = 0; j < nBand; j++) dPhi[j] = fabs(s[j])*w/gammaF*(1 - Phi[j]) - Phi[j]/tauC; } }
        Vc[i] = v; } });

    // the exteriors, and the plates between them
    double Sxy = 0, Syy = 0, Pyy = 0;                      // rates of the plates' stress; Pyy: that across them with the yielding, which the shear stress feels (in the normal stress it is in its own term)
    if (plates) { double along = 0, across = 0;
      if (anyOblique) { for (int i = 0; i < N; i++) { const double v = V[i] + Vc[i]; W1[i] = dir1[i]*v; W2[i] = dir2[i]*v; } ve2.assign(below + nf, 0.); }
      for (int two = 0; two < (anyOblique ? 2 : 1); two++) { vec &ve = two ? ve2 : this->ve; const int oSlip = two ? oSlip2 : this->oSlip, oExt = two ? oExt2 : this->oExt;
      for (int k = 0; k < nf; k++) { if (two && !oblique[k]) continue; double all = 0; const int nx = f[k].nx, nz = f[k].nz, b = below + k, half = (nx + 1)/2; auto rate = [&](double now, int e) { return extTime > 0 ? (now - y[oExt + e])/extTime : now; };   // now: slip, or its rate where the exterior follows at once
        for (int r = 0; r < nz; r++) { const int o = f[k].first + r*nx, e = firstRow[k] + r; auto sum = [&](int i0, int i1) { double m = 0; if (extTime > 0) for (int i = o + i0; i < o + i1; i++) m += y[oSlip + i]; else if (anyOblique) for (int i = o + i0; i < o + i1; i++) m += two ? W2[i] : W1[i]; else for (int i = o + i0; i < o + i1; i++) m += V[i] + Vc[i]; return m; };
          double left = sum(0, nx/2), right = sum(half, nx); const double middle = sum(nx/2, half), m = left + middle + right; all += area[o]*m; left = bySide ? (left + middle)/half : m/nx; right = bySide ? (right + middle)/half : m/nx;   // a cell in the middle counts on both sides
          ve[e] = rate(left, e); ve[nRows + e] = rate(right, nRows + e); }
        ve[b] = rate(all/total[k], b); if (!byDepth) for (int r = 0; r < nz; r++) ve[firstRow[k] + r] = ve[nRows + firstRow[k] + r] = ve[b];
        for (int e = 0; e < 2; e++) if (f[k].joined[e]) for (int r = 0; r < nz; r++) ve[e*nRows + firstRow[k] + r] = ve[b];   // nothing goes on there
        if (two) { along += ve[b]*f[k].cd*f[k].t[1]; across -= ve[b]*f[k].cd*f[k].t[0]; }   // the side below the plane moves down dip
        else { along += ve[b]*reach[k][0]; across += ve[b]*reach[k][1]; } } }
      std::copy(ve.begin(), ve.end(), &d[oExt]); if (anyOblique) std::copy(ve2.begin(), ve2.end(), &d[oExt2]);
      if (nRock) { flowRates(&y[oRock]); const int row = nRock/grid.nz; const double all = row*grid.dx*grid.dy*grid.ze[grid.nz], Ly = grid.ny*grid.dy*1e3; for (int k = 0; k < nf; k++) { const double *q = link[k]->pattern.data(), v = ve[below + k]; for (int i = 0; i < 6*nRock; i++) flow[i] -= v*q[i]; } if (oFlow) std::copy(flow.begin(), flow.end(), &d[oFlow]);
        for (int i = 0; i < nRock; i++) { const double w = grid.volume(i/row)/all*Ly; along += w*flow[3*nRock + i]; across += w*flow[nRock + i]; } }   // what the rock takes up besides, a mean from the surface to the bottom of the blocks
      Sxy = el.mu*(plate - along)/width; Syy = -2*el.mu/(1 - el.nu)*across/width; Pyy = relax > 0 ? Syy - beyond(y[oP])/relax : Syy; }                   // GPa m/km = MPa; no strain along the plates, free top and base
    else { if (given && nRock) { flowRates(&y[oRock]); for (int i = 0; i < 6*nRock; i++) flow[i] -= steady[i]; if (oFlow) std::copy(flow.begin(), flow.end(), &d[oFlow]); }
      if (anyOblique) { for (int i = 0; i < N; i++) { const double v = V[i] + Vc[i]; W1[i] = dir1[i]*v; W2[i] = dir2[i]*v; } ve2.assign(below + nf, plate2); std::copy(ve2.begin(), ve2.end(), &d[oExt2]); } std::copy(ve.begin(), ve.end(), &d[oExt]); }

    d[oP] = Pyy;
    if (given) { parfor(N, [&](int p, int q) { for (int i = p; i < q; i++) { U[i] = V[i] + Vc[i] - rate[i]; T[i] = S[i] = 0; } }); if (nRock) std::fill(&d[oRock], &d[oRock] + 6*nRock, 0.); respond(U.data(), flow.data(), T.data(), S.data(), nRock ? &d[oRock] : NULL); }
    else {
    // The whole plane of a fault sliding at the rate below it: no stress. To that add what the cells, and the rows beyond the ends, slide faster.
    parfor(N, [&](int p, int q) { for (int i = p; i < q; i++) { U[i] = V[i] + Vc[i] - ve[below + owner[i]]; T[i] = S[i] = 0; } }); if (anyBent) { W.resize(N); for (int i = 0; i < N; i++) W[i] = V[i] + Vc[i]; }   // no such plane for a bent or joined fault: all of its slip
    const bool rows = plates && byDepth; std::vector<vec> R(nf); if (rows) for (int k = 0; k < nf; k++) for (int side = 0; side < 2; side++) for (int r = 0; r < f[k].nz; r++) R[k].push_back(ve[side*nRows + firstRow[k] + r] - ve[below + k]);
    std::vector<vec> R2(nf); if (anyOblique) { for (int i = 0; i < N; i++) { U[i] = W1[i] - ve[below + owner[i]]; U2[i] = W2[i] - ve2[below + owner[i]]; T2[i] = 0; } if (anyBent) W = W1; if (rows) for (int k = 0; k < nf; k++) for (int side = 0; side < 2; side++) for (int r = 0; r < f[k].nz; r++) R2[k].push_back(ve2[side*nRows + firstRow[k] + r] - ve2[below + k]); }
    std::vector<vec> Q; if (anyBent && rows) for (int k = 0; k < nf; k++) { Q.push_back(R[k]); for (double &x : Q.back()) x += ve[below + k]; }
    // a plane against what goes on below it; a fault that is bent or joined with all of its slip
    auto both = [&](int k, bool plane, const double *v[2], const double *e[2], double b[2], vec raw[2]) { v[0] = plane ? &U[f[k].first] : &W1[f[k].first]; v[1] = plane ? &U2[f[k].first] : &W2[f[k].first]; b[0] = ve[below + k]; b[1] = ve2[below + k]; if (!rows) { e[0] = e[1] = NULL; return; }
      raw[0] = R[k]; raw[1] = R2[k]; if (!plane) for (int c = 0; c < 2; c++) for (double &x : raw[c]) x += b[c]; e[0] = raw[0].data(); e[1] = raw[1].data(); };
    for (int k = 0; k < nf; k++) { double *t = &T[f[k].first], *s = &S[f[k].first]; if (anyOblique && oblique[k]) { const double *v[2], *e[2]; double b[2], *out[3] = {t, &T2[f[k].first], s}; vec raw[2]; both(k, !!twoSelf[k], v, e, b, raw); if (twoSelf[k]) twoSelf[k]->apply(v, rows ? e : NULL, out); else twoOwn[k]->apply(v, b, rows ? e : NULL, out); continue; }
      if (bent[k]) { bent[k]->apply(&W[f[k].first], ve[below + k], rows ? Q[k].data() : NULL, t, s); continue; } self[k]->apply(&U[f[k].first], t, s); if (rows) ends[k]->apply(R[k].data(), t, s); }
    for (size_t c = 0; c < cross.size(); c++) if (anyOblique && twoPair[c]) { const int r = pairR[c], k = pairF[c]; const double *v[2], *e[2]; double b[2], *out[3] = {&T[f[r].first], oblique[r] ? &T2[f[r].first] : NULL, &S[f[r].first]}; vec raw[2]; both(k, f[k].plane(), v, e, b, raw); twoPair[c]->apply(v, f[k].plane() ? NULL : b, rows ? e : NULL, out); }
      else if (bentPair[c]) bentPair[c]->apply(&W[f[pairF[c]].first], ve[below + pairF[c]], rows ? Q[pairF[c]].data() : NULL, &T[f[pairR[c]].first], &S[f[pairR[c]].first]); else cross[c]->apply(&U[f[pairF[c]].first], &T[f[pairR[c]].first], &S[f[pairR[c]].first], rows ? R[pairF[c]].data() : NULL);
    if (nRock) { double *b = &d[oRock]; std::fill(b, b + 6*nRock, 0.); for (int i = 0; i < nRock; i++) { b[i] = el.nu*Pyy; b[nRock + i] = Pyy; b[3*nRock + i] = Sxy; } blocks->apply(flow.data(), b);
      for (int k = 0; k < nf; k++) { const bool o = anyOblique && oblique[k]; link[k]->toRock(&U[f[k].first], o ? &U2[f[k].first] : NULL, rows ? R[k].data() : NULL, b); link[k]->toFault(flow.data(), &T[f[k].first], o ? &T2[f[k].first] : NULL, &S[f[k].first]); } } }
    if (bimaterial != 0) { static vec all; all.resize(N); for (int i = 0; i < N; i++) all[i] = V[i] + Vc[i]; clamp(all.data(), S.data()); }
    average(T.data()); average(S.data()); if (anyOblique) average(T2.data());
    if (relaxBends > 0) { const double *B = &y[oBend]; double *dB = &d[oBend]; parfor(N, [&](int p, int q) { for (int i = p; i < q; i++) { double g = 0; for (const Even &e : even) g += ve[below + e.k]*e.g[i]; dB[i] = g - B[i]/relaxBends; T[i] -= B[i]/relaxBends; } }); }

    parfor(N, [&](int p, int q) { double e[256];
      for (int i0 = p; i0 < q; i0 += 256) { const int n = std::min(256, q - i0); for (int k = 0; k < n; k++) e[k] = (f0 - psi[i0+k])/b[i0+k]; vexp(e, n);
        for (int k = 0; k < n; k++) { const int i = i0 + k; const Local &g = loc[i];
          const double lt = g.t[0]*(Pyy*el.nu*g.n[0] + Sxy*g.n[1]) + g.t[1]*(Sxy*g.n[0] + Pyy*g.n[1]), ln = -(g.n[0]*(Syy*el.nu*g.n[0] + Sxy*g.n[1]) + g.n[1]*(Sxy*g.n[0] + Syy*g.n[1]));
          const double dp = b[i]*v0/Dc[i]*(e[k] - fabs(V[i])/v0), ds = S[i] + ln - (relax > 0 ? beyond(real[i] - sig0[i])/relax : 0), dh = sig[i] == real[i] ? ds : 0; double x = tau[i], dC = 0;
          if (cohesive) { const double C = y[oC + i]; dC = (Cmax[i] - C)/healT - C*fabs(V[i])/healD; d[oC + i] = dC; x = x > C ? x - C : x < -C ? x + C : 0; }
          d[oPsi + i] = dp; d[oSig + i] = ds;
          if (anyOblique) { d[oSlip + i] = W1[i]; d[oSlip2 + i] = W2[i]; if (!oblique[owner[i]]) d[oTau2 + i] = 0; else {   // the size of the stress as below; its direction turns with what the stress rate has across it
              const Fault &h = f[owner[i]]; const double e0 = h.cd*g.t[1], e1 = -h.cd*g.t[0], lt2 = e0*(Pyy*el.nu*g.n[0] + Sxy*g.n[1]) + e1*(Sxy*g.n[0] + Pyy*g.n[1]), r1 = T[i] + lt, r2 = T2[i] + lt2, c1 = dir1[i], c2 = dir2[i];
              const double m = (r1*c1 + r2*c2 + eta*(V[i]/a[i]*dp + dVt[i]*(x/sig[i]*dh + (x > 0 ? dC : -dC))))/(1 + eta*dVt[i]), w = (r2*c1 - r1*c2)/(1 + (tau[i] > 0 ? eta*V[i]/tau[i] : 0)); d[oTau + i] = m*c1 - w*c2; d[oTau2 + i] = m*c2 + w*c1; continue; } }
          else d[oSlip + i] = V[i] + Vc[i];
          d[oTau + i] = (T[i] + lt + eta*(V[i]/a[i]*dp + dVt[i]*(x/sig[i]*dh + (x > 0 ? dC : -dC))))/(1 + eta*dVt[i]); } } });
  }
};

// For a fault with oblique slip the shear stress is the one along the slip of its own last earthquake.
// Static stress change on every other fault from the slip of each earthquake in outputDir: transfer.csv, and transfer.f32 with the shear and then the normal stress change of every cell
// of the other fault (MPa, floats, in the order of transfer.csv). Coulomb: shear - friction x normal (> 0: closer to failure). Means are over the cells that weaken with slip rate (a < b).
static int transfer(const Model &m, const std::string &out, double friction)
{
  struct Quake { int k; double t, x, z, rake; }; std::vector<Quake> q; std::ifstream in(out + "/events.csv"); std::string l, w; std::getline(in, l); const int nf = m.f.size();
  while (std::getline(in, l)) { std::istringstream s(l); std::vector<std::string> c; while (std::getline(s, w, ',')) c.push_back(w); if (c.size() < 15) break; Quake e = {-1, atof(c[2].c_str()), atof(c[5].c_str()), atof(c[6].c_str()), c.size() > 15 ? atof(c[15].c_str())*M_PI/180 : 0}; for (int k = 0; k < nf; k++) if (m.f[k].name == c[1]) e.k = k; if (e.k < 0) die("events.csv names a fault that run.in does not have"); q.push_back(e); }
  FILE *fu = m.anyOblique ? fopen((out + "/event_updip.f32").c_str(), "rb") : NULL, *fs = fopen((out + "/event_slip.f32").c_str(), "rb"), *fo = fopen((out + "/transfer.csv").c_str(), "w"), *ff = fopen((out + "/transfer.f32").c_str(), "wb"); if (!fs || !fo || !ff) die("cannot read event_slip.f32 or write transfer.csv in " + out);
  fprintf(fo, "event,fault,onset_yr,on,shear_MPa,normal_MPa,coulomb_MPa,coulomb_min_MPa,coulomb_max_MPa,closer_fraction,next_onset_yr,next_x_km,next_depth_km,next_shear_MPa,next_normal_MPa,next_coulomb_MPa\n"); std::vector<double> sum(nf*nf, 0.), up(nf*nf, 0.); std::vector<int> count(nf*nf, 0);
  for (size_t e = 0; e < q.size(); e++) { const int k = q[e].k, n = m.f[k].cells(); std::vector<float> raw(n); if (fread(raw.data(), 4, n, fs) != (size_t)n) die("event_slip.f32 is shorter than events.csv"); const vec s(raw.begin(), raw.end()); vec u(n, 0.); if (fu) { if (fread(raw.data(), 4, n, fu) != (size_t)n) die("event_updip.f32 is shorter than events.csv"); u.assign(raw.begin(), raw.end()); }
    for (size_t c = 0; c < m.cross.size(); c++) if (m.pairF[c] == k) { const int r = m.pairR[c]; const Fault &g = m.f[r]; vec T(g.cells(), 0.), S(g.cells(), 0.); if (!m.anyOblique) m.onOther(c, s.data(), T.data(), S.data());
        else { vec D(g.cells(), 0.); m.onOther2(c, s.data(), u.data(), T.data(), D.data(), S.data()); if (m.oblique[r]) { double rk = 0; for (const Quake &o : q) if (o.k == r) rk = o.rake; for (int i = 0; i < g.cells(); i++) T[i] = T[i]*cos(rk) + D[i]*sin(rk); } }
         double A = 0, t = 0, o = 0, lo = 1e30, hi = -1e30, closer = 0;
        for (int i = 0; i < g.cells(); i++) if (m.a[g.first + i] < m.b[g.first + i]) { const double a = m.area[g.first + i], C = T[i] - friction*S[i]; A += a; t += a*T[i]; o += a*S[i]; lo = std::min(lo, C); hi = std::max(hi, C); if (C > 0) closer += a; }
        if (A == 0) A = 1;
        size_t j = e + 1; while (j < q.size() && q[j].k != r) j++;
        fprintf(fo, "%zu,%s,%.6f,%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.3f", e + 1, m.f[k].name.c_str(), q[e].t, g.name.c_str(), t/A, o/A, (t - friction*o)/A, lo, hi, closer/A);
        if (j < q.size()) { const int i = std::max(0, std::min(g.nx - 1, (int)std::floor(q[j].x/g.dx + .5*g.nx))); int z = 0; while (z + 1 < g.nz && g.top + g.ze[z + 1]*g.sd < q[j].z) z++; const int at = z*g.nx + i; fprintf(fo, ",%.6f,%.2f,%.2f,%.5f,%.5f,%.5f\n", q[j].t, q[j].x, q[j].z, T[at], S[at], T[at] - friction*S[at]); } else fprintf(fo, ",,,,,,\n");
        const std::vector<float> a(T.begin(), T.end()), b(S.begin(), S.end()); fwrite(a.data(), 4, a.size(), ff); fwrite(b.data(), 4, b.size(), ff); sum[k*nf + r] += (t - friction*o)/A; up[k*nf + r] += closer/A; count[k*nf + r]++; } }
  fclose(fs); fclose(fo); fclose(ff); if (fu) fclose(fu);
  for (int k = 0; k < nf; k++) for (int r = 0; r < nf; r++) if (count[k*nf + r]) printf("%d earthquakes on %s change the Coulomb stress on %s by %+.3f MPa on average; %.0f %% of its locked part comes closer to failure\n", count[k*nf + r], m.f[k].name.c_str(), m.f[r].name.c_str(), sum[k*nf + r]/count[k*nf + r], 100*up[k*nf + r]/count[k*nf + r]);
  return 0;
}

// The state in which the stress on every cell that creeps, and in every block, stays as it is while the cells with a < b hold (see Usage): GMRES, scaled by what a cell or a block does to itself. Flow keeps the volume, so the blocks have
// five unknowns each and only the part of their stress that makes them flow counts.
static int steadyState(Model &m, const std::string &out)
{
  const int N = m.N, M = m.nRock, n = N + 5*M; std::vector<char> holds(N); vec k(N), U(N), T(N), S(N), E(6*M + 1), B(6*M + 1); int held = 0;
  for (int i = 0; i < N; i++) { const Fault &g = m.f[m.owner[i]]; const int r = (i - g.first)/g.nx; holds[i] = m.a[i] < m.b[i]; held += holds[i]; k[i] = m.el.mu/std::min(g.ze[r+1] - g.ze[r], std::max(g.dx, g.ze[r+1] - g.ze[r])); }
  auto stress = [&](const vec &x, bool locked, vec &r) {        // shear stress rates (the part that makes rock flow) from the unknowns, with or without the cells that hold
    for (int i = 0; i < N; i++) U[i] = holds[i] ? (locked ? -m.rate[i] : 0) : x[i]/k[i]; m.average(U.data()); const double q = 1e-3/m.el.mu;
    for (int i = 0; i < M; i++) { const double *e = &x[N]; E[i] = q*e[i]; E[M+i] = q*e[M+i]; E[2*M+i] = -E[i] - E[M+i]; for (int c = 3; c < 6; c++) E[c*M+i] = q*e[(c-1)*M+i]; }
    std::fill(T.begin(), T.end(), 0.); std::fill(S.begin(), S.end(), 0.); std::fill(B.begin(), B.end(), 0.); m.respond(U.data(), E.data(), T.data(), S.data(), B.data()); m.average(T.data()); m.average(S.data()); r.resize(n);
    for (int i = 0; i < N; i++) r[i] = holds[i] ? 0 : T[i]; for (int i = 0; i < M; i++) { const double p = (B[i] + B[M+i] + B[2*M+i])/3; r[N+i] = B[i] - p; r[N+M+i] = B[M+i] - p; for (int c = 3; c < 6; c++) r[N+(c-1)*M+i] = B[c*M+i]; } };
  auto dot = [&](const vec &a, const vec &b) { return cblas_ddot(n, a.data(), 1, b.data(), 1); }; vec x(n, 0.), r, w; double r0 = 0, now = 1; int its = 0; const int most = 60;
  for (int round = 0; round < 12 && now > 1e-5; round++) { stress(x, true, r); const double b = sqrt(dot(r, r)); if (!round) r0 = b; now = r0 > 0 ? b/r0 : 0; if (now <= 1e-5) break; std::vector<vec> Q(1, r); for (double &q : Q[0]) q /= b; std::vector<vec> H; vec g(1, b), cs, sn; int j = 0;
    for (; j < most && now > 1e-5; j++, its++) { stress(Q[j], false, w); for (double &q : w) q = -q; vec h(j + 2); for (int i = 0; i <= j; i++) { h[i] = dot(w, Q[i]); cblas_daxpy(n, -h[i], Q[i].data(), 1, w.data(), 1); } h[j+1] = sqrt(dot(w, w)); for (double &q : w) q /= h[j+1]; Q.push_back(w);
      for (int i = 0; i < j; i++) { const double a = cs[i]*h[i] + sn[i]*h[i+1]; h[i+1] = -sn[i]*h[i] + cs[i]*h[i+1]; h[i] = a; } const double q = hypot(h[j], h[j+1]); cs.push_back(h[j]/q); sn.push_back(h[j+1]/q); h[j] = q; g.push_back(-sn[j]*g[j]); g[j] *= cs[j]; H.push_back(h); now = fabs(g[j+1])/r0; }
    vec z(j); for (int i = j - 1; i >= 0; i--) { z[i] = g[i]; for (int c = i + 1; c < j; c++) z[i] -= H[c][i]*z[c]; z[i] /= H[i][i]; } for (int i = 0; i < j; i++) cblas_daxpy(n, z[i], Q[i].data(), 1, x.data(), 1); }
  stress(x, true, r); now = r0 > 0 ? sqrt(dot(r, r))/r0 : 0; printf("%d of %d cells hold; %d iterations, what is left of the stress rates %.1e\n", held, N, its, now); if (!(now < 1e-3)) die("no steady state found");
  for (size_t j = 0; j < m.f.size(); j++) { const Fault &g = m.f[j]; printf("%s: slip rate over the long-term one at 10, 15, 20, 25, 30, 40 km:", g.name.c_str()); for (double z : {10., 15., 20., 25., 30., 40.}) { int l = 0; while (l + 1 < g.nz && g.top + g.ze[l+1]*g.sd < z) l++; double a = 0, b = 0; for (int i = 0; i < g.nx; i++) { const int c = g.first + l*g.nx + i; a += U[c] + m.rate[c]; b += m.rate[c]; } printf(" %.2f", z > g.top + g.ze[g.nz]*g.sd ? 1. : a/b); } printf("\n"); }
  for (int i = 0; i < N; i++) U[i] = holds[i] ? 0 : U[i] + m.rate[i]; for (int i = 0; i < 6*M; i++) E[i] += m.steady[i]; FILE *o = fopen((out + "/steady.f64").c_str(), "wb"); if (!o || fwrite(U.data(), 8, N, o) != (size_t)N || fwrite(T.data(), 8, N, o) != (size_t)N || fwrite(S.data(), 8, N, o) != (size_t)N || fwrite(E.data(), 8, 6*M, o) != (size_t)6*M) die("cannot write steady.f64"); fclose(o); return 0;
}

struct Event { bool on = false; double t0 = 0, peak = 0; int cell = 0; vec slip0, up0; };

int main(int argc, char **argv)
{
  const bool wantTransfer = argc >= 3 && !strcmp(argv[2], "transfer"), wantStress = argc == 4 && !strcmp(argv[2], "stress"), wantSteady = argc == 3 && !strcmp(argv[2], "steady"); if (argc != 2 && !(wantTransfer && argc <= 4) && !wantStress && !wantSteady) die("usage: planar3d run.in [transfer [friction] | stress SLIP | steady]");
  Input in(argv[1]); Model m; const std::string out = in.text("outputDir"), dir = in.text("fields"); if (out.empty() || dir.empty()) die("missing key: outputDir or fields");
  nThreads() = (int)in.num("threads", 1); cacheDir() = in.text("cache"); if (!cacheDir().empty()) mkdir(cacheDir().c_str(), 0755); m.el.mu = in.num("mu", 30); m.el.nu = in.num("nu", .25); const double rho = in.num("rho", 3);
  m.eta = 0.5*sqrt(m.el.mu*rho); m.f0 = in.num("f0", .6); m.v0 = in.num("v0", 1e-6); m.plate = in.num("plateRate", 1e-9);
  const std::string loading = in.text("loading", "plates"); if (loading != "plates" && loading != "backslip" && loading != "rates") die("loading = plates | backslip | rates"); m.plates = loading == "plates"; m.given = loading == "rates"; if (wantSteady && !m.given) die("steady: for loading = rates");
  m.width = in.num("plateWidth", 200); m.extTime = in.num("exteriorTime", 100)*YEAR; m.byDepth = in.num("exteriorByDepth", 1) != 0; m.bySide = in.num("exteriorBySide", 1) != 0; m.relax = in.num("relaxNormal", 1000)*YEAR; m.strength = in.num("crustStrength", 0); m.leastSig = in.num("leastNormalStress", .05); m.relaxBends = in.num("relaxBends", 0)*YEAR; m.creepN = in.num("creepN", 3);
  const double tol = in.num("tolerance", 1e-4), tmax = in.num("maxTime")*YEAR, every = in.num("seriesEvery", .5)*YEAR, vOn = in.num("eventStart", 1e-2), vOff = in.num("eventEnd", 1e-3); const long maxSteps = (long)in.num("maxSteps", 1e12), chk = (long)in.num("strideCheckpoint", 5000);
  const double bandWidth = in.num("bandWidth", 2), bandTaper = in.num("bandTaper", .5), bandFactor = in.num("bandFactor", 1000), avgWidth = in.num("fabric_averageWidth", .1); m.nBand = (int)in.num("bandPoints", 30);
  m.beta = in.num("fabric_beta", 0); m.gammaF = in.num("fabric_gammaF", 1); m.tauC = in.num("fabric_tauC", 1); m.fabric = m.beta > 0; m.healT = in.num("cohesion_tauHeal", 0); m.healD = in.num("cohesion_Dheal", 1); m.cohesive = m.healT > 0;

  std::istringstream names(in.text("faults")); std::string name;
  while (names >> name) { Fault g; g.name = name; auto key = [&](const char *k, double def) { return in.num(name + "_" + k, in.num(k, def)); };
    g.x0 = key("x0", 0); g.y0 = key("y0", 0); g.top = key("top", 0); g.strike = key("strike", 0); g.dip = key("dip", 90); g.nx = (int)key("nx", 0); g.nz = (int)key("nz", 0); g.dx = key("dx", 0); if (g.nx < 1 || g.nz < 1 || g.dx <= 0) die("missing nx, nz or dx");
    g.ze = readField(dir + "/" + name + "_ze.f64", g.nz + 1); g.first = m.N; const vec trace = readField(dir + "/" + name + "_trace.f64", 3*(size_t)g.nx, true); g.setup(trace.empty() ? NULL : &trace);
    const std::string slides = in.text(name + "_slip", "strike"); if (slides != "strike" && slides != "oblique") die(name + "_slip: strike or oblique"); m.oblique.push_back(slides == "oblique"); m.anyOblique = m.anyOblique || m.oblique.back();
    const std::string joined = in.text(name + "_joined"); if (!joined.empty() && joined != "left" && joined != "right" && joined != "both") die(name + "_joined: left, right or both"); g.joined[0] = joined == "left" || joined == "both"; g.joined[1] = joined == "right" || joined == "both"; if (!g.plane() && !m.plates && !m.given) die("bent and joined faults need loading = plates or rates"); m.N += g.cells(); m.firstRow.push_back(m.nRows); m.nRows += g.nz; m.f.push_back(g); }
  const int nf = m.f.size(), N = m.N; if (!nf) die("missing key: faults"); if (!m.plates && !m.given && nf > 1) die("loading = backslip is for one fault: it would fix how several share the motion"); if (m.given && m.anyOblique) die("loading = rates is for faults that slip along strike");
  auto field = [&](const char *k, bool optional) { vec v; for (const Fault &g : m.f) { vec w = readField(dir + "/" + g.name + "_" + k + ".f64", g.cells(), optional); if (w.empty()) w.assign(g.cells(), 0.); v.insert(v.end(), w.begin(), w.end()); } return v; };
  m.a = field("a", false); m.b = field("b", false); m.Dc = field("Dc", false); m.sig0 = field("sN", false); m.G = field("creep", true); vec band = field("band", true), Ared = field("creepA", true); if (m.cohesive) m.Cmax = field("Cmax", false);
  m.way.assign(nf, 1.); if (m.given) for (int k = 0; k < nf; k++) { const Fault &g = m.f[k]; const vec r = readField(dir + "/" + g.name + "_rate.f64", g.nx); double s = 0; for (double q : r) s += q; m.way[k] = s < 0 ? -1 : 1; for (int i = 0; i < g.cells(); i++) m.rate.push_back(r[i % g.nx]); }
  vec tau0 = field("tau", false), psi0 = field("psi", false), sin0 = field("cohesion", true), two0 = field("tau2", true);
  for (const Fault &g : m.f) for (int r = 0; r < g.nz; r++) { const int n = (int)((g.ze[r+1] - g.ze[r])/g.dx + 1e-9), k = n > 1 ? std::max(1, (int)std::lround((double)g.nx/n)) : 0; for (int j = 0; j < k; j++) { const int a = (int)((long)g.nx*j/k), b = (int)((long)g.nx*(j + 1)/k); m.groups.push_back({g.first + r*g.nx + a, b - a}); } }
  for (vec *q : {&m.a, &m.b, &m.Dc, &m.sig0, &m.G, &tau0, &psi0, &sin0, &two0, &m.Cmax, &band, &Ared, &m.rate}) if (!q->empty()) m.average(q->data());
  m.owner.resize(N); m.area.resize(N); m.total.assign(nf, 0.); m.root.assign(N, -1); for (int k = 0; k < nf; k++) for (int i = 0; i < m.f[k].cells(); i++) { const int c = m.f[k].first + i, r = i/m.f[k].nx; m.owner[c] = k; m.area[c] = m.f[k].dx*m.f[k].w(i % m.f[k].nx, r)*(m.f[k].ze[r+1] - m.f[k].ze[r]); m.total[k] += m.area[c]; }
  m.dy = (0.5*bandWidth + bandTaper)/m.nBand; auto ramp = [](double x) { x = std::min(1., std::max(0., x)); return .5*(1 - cos(M_PI*x)); };
  for (int i = 0; i < N; i++) { if (m.G[i] > 0 || band[i] > 0) m.creeps = true; if (band[i] > 0) { m.root[i] = m.nRoot++; m.rootOf.push_back(i); for (int j = 0; j < m.nBand; j++) m.Gb.push_back(2*m.dy*1e3*Ared[i]*pow(bandFactor, band[i]*ramp((0.5*bandWidth + bandTaper - (j + .5)*m.dy)/bandTaper))); } }   // both sides of the root
  if (m.fabric && avgWidth > 0) { m.avgHalf = (int)std::ceil(4*avgWidth/m.dy); double s = 0; for (int k = -m.avgHalf; k <= m.avgHalf; k++) { m.avg.push_back(exp(-.5*pow(k*m.dy/avgWidth, 2))); s += m.avg.back(); } for (double &w : m.avg) w /= s; } else m.avg.assign(1, 1.);
  const double spacing = in.num("nodeSpacing", 0), blockTol = in.num("blockTolerance", 1e-3); vec rockTau, rz, rA, rT; double patch = 0, background = 0;
  if ((m.grid.nx = (int)in.num("rock_nx", 0)) > 0) { BlockGrid &g = m.grid; g.ny = (int)in.num("rock_ny", 0); g.dx = in.num("rock_dx", 0); g.dy = in.num("rock_dy", 0); g.x0 = in.num("rock_x0", 0); g.y0 = in.num("rock_y0", 0); m.rockN = in.num("rock_n", 3); patch = in.num("rock_patch", 1.5); background = in.num("rock_background", 0); if (background != 0 && !m.given) die("rock_background is for loading = rates"); in.num("rock_tolerance", .1); if (!m.plates && !m.given) die("rock that flows needs loading = plates or rates");
    g.ze = readTable(dir + "/rock_ze.f64"); rz = readTable(dir + "/rock_z.f64"); rA = readTable(dir + "/rock_A.f64"); rT = readTable(dir + "/rock_tau.f64"); g.nz = (int)g.ze.size() - 1; if (g.ny < 1 || g.nz < 1 || g.dx <= 0 || g.dy <= 0 || rA.size() != rz.size() || rT.size() != rz.size() || rz.size() < 2) die("rock_nx: give rock_ny, rock_dx, rock_dy and the fields rock_ze, rock_z, rock_A, rock_tau");
    m.nRock = g.n(); auto at = [&](const vec &v, double z) { size_t k = std::upper_bound(rz.begin(), rz.end(), z) - rz.begin(); k = std::min(rz.size() - 1, std::max((size_t)1, k)); return v[k-1] + (v[k] - v[k-1])*std::min(1., std::max(0., (z - rz[k-1])/(rz[k] - rz[k-1]))); };
    for (int r = 0; r < g.nz; r++) { double a = 0, t = 0; for (int k = 0; k < 40; k++) { const double z = g.ze[r] + (k + .5)/40*g.h(r); a += at(rA, z)/40; t += at(rT, z)/40; } m.rockA.push_back(a); rockTau.push_back(t); } }
  const double rake = in.num("rake", 0)*M_PI/180; if (!m.plates && rake != 0) { if (!m.anyOblique) die("rake: the fault needs <fault>_slip = oblique"); m.plate2 = m.plate*sin(rake); m.plate = fabs(cos(rake)) < 1e-12 ? 0 : m.plate*cos(rake); }
  std::vector<int> goesOn(nf, -1); bool shaped = false; for (int k = 0; k < nf; k++) { shaped = shaped || !m.f[k].plane(); const std::string to = in.text(m.f[k].name + "_goesOn"); if (to.empty()) continue; for (int j = 0; j < nf; j++) if (j != k && m.f[j].name == to) goesOn[k] = j; if (goesOn[k] < 0) die(m.f[k].name + "_goesOn: no other fault " + to); }
  if (m.relaxBends > 0 && m.anyOblique) die("relaxBends is for faults that slip along strike"); if (m.relaxBends > 0 && m.given) die("relaxBends: with loading = rates slip at the long-term rates builds up no stress around bends"); if (!shaped) m.relaxBends = 0;
  { std::istringstream b(in.text("rock_boundary")); std::string w; m.boundary.assign(nf, 0); while (b >> w) { bool found = false; for (int k = 0; k < nf; k++) if (m.f[k].name == w) { m.boundary[k] = 1; found = true; } if (!found) die("rock_boundary: no fault " + w); } m.leftViscosity = in.num("rock_leftViscosity", 1); bool any = false; for (char c : m.boundary) any = any || c; if (m.leftViscosity != 1 && (!any || !m.nRock || m.leftViscosity <= 0)) die("rock_leftViscosity needs rock that flows and rock_boundary");
    const double ratio = in.num("stiffnessRatio", 1); if (ratio != 1) { if (!any || ratio <= 0 || m.anyOblique) die("stiffnessRatio (left over right) needs rock_boundary, and faults that slip along strike"); const double nu = m.el.nu, beta = (1 - 2*nu)/(2*(1 - nu))*(ratio - 1)/(ratio + 1); m.bimaterial = -beta*m.el.mu/(1 - nu)/(1 - beta*beta)/2;
      m.next.assign(nf, -1); m.before.assign(nf, -1); for (int k = 0; k < nf; k++) if (goesOn[k] >= 0 && m.boundary[k] && m.boundary[goesOn[k]] && m.f[k].joined[1] && m.f[goesOn[k]].joined[0] && m.f[goesOn[k]].nz == m.f[k].nz) { m.next[k] = goesOn[k]; m.before[goesOn[k]] = k; } } }
  struct Imposed { double t; int what; double w; }; std::vector<Imposed> imposed; std::vector<vec> jump; std::vector<char> slips; { const std::string file = in.text("imposed"); if (!file.empty()) { if (!m.given) die("imposed needs loading = rates"); std::ifstream f(file); if (!f) die("cannot read " + file); std::map<std::string, int> known; std::string l;
      while (std::getline(f, l)) { l = l.substr(0, l.find('#')); std::istringstream b(l); double t, w = 1; std::string kind, path; if (!(b >> t)) continue; if (!(b >> kind >> path) || (kind != "slip" && kind != "stress")) die("imposed: lines of YEAR slip|stress PATH [FACTOR], not: " + l); b >> w; const std::string id = kind + ' ' + path; if (!known.count(id)) { known[id] = jump.size(); jump.push_back(readField(path, kind == "slip" ? (size_t)N : 2*(size_t)N + 6*(size_t)m.nRock)); slips.push_back(kind == "slip"); } imposed.push_back({t*YEAR, known[id], w}); }
      std::stable_sort(imposed.begin(), imposed.end(), [](const Imposed &a, const Imposed &b) { return a.t < b.t; }); } }
  std::vector<double> snaps; { std::istringstream b(in.text("snapshotTimes")); double x; while (b >> x) snaps.push_back(x*YEAR); std::sort(snaps.begin(), snaps.end()); } m.keepFlow = !snaps.empty();
  in.unread(); m.layout(); if (m.leftViscosity != 1) m.divideRock();

  for (int k = 0; k < nf; k++) { std::shared_ptr<SelfOperator> s; for (auto &q : m.self) if (q->same(m.f[k])) s = q; if (!s) s.reset(new SelfOperator(m.el, m.f[k])); m.self.push_back(s); }
  if (m.plates && m.byDepth && !wantTransfer) for (int k = 0; k < nf; k++) { std::shared_ptr<EndsOperator> s; if (!m.f[k].plane()) { m.ends.push_back(s); continue; } for (int j = 0; j < k; j++) if (m.self[j] == m.self[k]) s = m.ends[j]; if (!s) s.reset(new EndsOperator(m.el, m.f[k])); m.ends.push_back(s); }
  for (int r = 0; r < nf; r++) for (int s = 0; s < nf; s++) if (r != s && m.anyOblique && (m.oblique[r] || m.oblique[s])) { m.bentPair.emplace_back(nullptr); m.cross.emplace_back(nullptr); m.twoPair.emplace_back(new ObliquePair(m.el, m.f[r], m.f[s])); m.pairR.push_back(r); m.pairF.push_back(s); }
    else if (r != s) { m.twoPair.emplace_back(nullptr); double d = 1e99; for (const Frame &a : m.f[r].col) for (const Frame &b : m.f[s].col) d = std::min(d, hypot(a.x - b.x, a.y - b.y)); const bool touch = m.f[r].dip == 90 && m.f[s].dip == 90 && d < 2;   // nodes would have to be denser than cells
      if (!m.f[s].plane() || touch) { m.bentPair.emplace_back(new SurfaceOperator(m.el, m.f[r], m.f[s], NULL, !m.given)); m.cross.emplace_back(nullptr); m.anyBent = true; } else { m.cross.emplace_back(new CrossOperator(m.el, m.f[r], m.f[s], blockTol, spacing)); m.bentPair.emplace_back(nullptr); } m.pairR.push_back(r); m.pairF.push_back(s); }
  for (int k = 0; k < nf; k++) { const bool two = m.oblique[k] && !wantTransfer; m.twoSelf.emplace_back(two && m.f[k].plane() ? new ObliqueSelf(m.el, m.f[k], m.plates && m.byDepth && m.f[k].nx*m.f[k].dx < 1e4) : NULL); m.twoOwn.emplace_back(two && !m.f[k].plane() ? new ObliquePair(m.el, m.f[k], m.f[k]) : NULL); }
  for (int k = 0; k < nf; k++) { if (m.f[k].plane() || m.oblique[k]) { m.bent.emplace_back(nullptr); m.anyBent = m.anyBent || !m.f[k].plane(); continue; } m.anyBent = true; m.bent.emplace_back(wantTransfer ? NULL : new SurfaceOperator(m.el, m.f[k], m.f[k], m.self[k].get(), !m.given)); } m.survey();
  mkdir(out.c_str(), 0755); double mb = 0; for (size_t k = 0; k < m.self.size(); k++) if (std::find(m.self.begin(), m.self.begin() + k, m.self[k]) == m.self.begin() + k) mb += m.self[k]->megabytes() + (k < m.ends.size() && m.ends[k] ? m.ends[k]->megabytes() : 0); for (auto &c : m.cross) if (c) mb += c->megabytes(); for (auto &c : m.bent) if (c) mb += c->megabytes(); for (auto &c : m.bentPair) if (c) mb += c->megabytes(); for (auto &c : m.twoSelf) if (c) mb += c->megabytes(); for (auto &c : m.twoOwn) if (c) mb += c->megabytes(); for (auto &c : m.twoPair) if (c) mb += c->megabytes();
  printf("%d cells on %d faults, %d root cells%s%s; stress operators %.0f MB", N, nf, m.nRoot, m.fabric ? ", fabric" : "", m.cohesive ? ", cohesion" : "", mb); if (nf > 1 && m.cross[0]) printf(", faults %.1f km apart at the closest, rank up to %d", m.cross[0]->distance, m.cross[0]->rank()); if (m.anyBent) { int b = 0, j = 0; for (const Fault &g : m.f) { b += g.curved; j += g.joined[0] + g.joined[1]; } printf(", %d bent, %d joined ends", b, j); } if (m.anyOblique) { int o = 0; for (char q : m.oblique) o += q; printf(", %d with oblique slip", o); } printf("\n");

  if (wantTransfer) return transfer(m, out, argc == 4 ? atof(argv[3]) : m.f0);
  if (m.relaxBends > 0) { m.evenSlip(goesOn); for (const auto &e : m.even) { printf("a metre of even slip on %s", m.f[e.k].name.c_str()); for (size_t j = 1; j < e.along.size(); j++) printf(", going on as %s", m.f[e.along[j]].name.c_str()); printf(": shear stress above 20 km"); for (int j = 0; j < nf; j++) { const Fault &g = m.f[j]; double s = 0, w = 0; for (int i = 0; i < g.cells(); i++) if (g.top + g.zc[i/g.nx]*g.sd < 20) { s += m.area[g.first + i]*e.g[g.first + i]; w += m.area[g.first + i]; } printf("%s %+.3f MPa on %s", j ? "," : "", s/w, g.name.c_str()); } printf("; relaxes in %g yr\n", m.relaxBends/YEAR); if (FILE *o = fopen((out + "/even_" + m.f[e.k].name + ".f64").c_str(), "wb")) { fwrite(e.g.data(), 8, e.g.size(), o); fclose(o); } } }
  if (wantStress) { if (m.anyOblique) die("stress: for faults that slip along strike"); vec v = readTable(argv[3]), t(N, 0.), q(N, 0.); if ((int)v.size() != N) die("stress: the slip file needs one number per cell"); m.average(v.data());
    for (int k = 0; k < nf; k++) { double *o = &t[m.f[k].first], *n = &q[m.f[k].first]; if (m.bent[k]) m.bent[k]->apply(&v[m.f[k].first], 0, NULL, o, n); else m.self[k]->apply(&v[m.f[k].first], o, n); } for (size_t c = 0; c < m.cross.size(); c++) m.onOther(c, &v[m.f[m.pairF[c]].first], &t[m.f[m.pairR[c]].first], &q[m.f[m.pairR[c]].first]);
    if (m.bimaterial != 0) m.clamp(v.data(), q.data());
    m.average(t.data()); m.average(q.data()); FILE *o = fopen((out + "/stress.f64").c_str(), "wb"); if (!o || fwrite(t.data(), 8, N, o) != (size_t)N || fwrite(q.data(), 8, N, o) != (size_t)N) die("cannot write stress.f64"); fclose(o); printf("stress of the slip in %s: %s/stress.f64\n", argv[3], out.c_str());
    if (m.nRock) { vec b(6*m.nRock, 0.); for (const Fault &g : m.f) RockLink(m.el, g, m.grid, patch, in.num("rock_tolerance", .1), false).toRock(&v[g.first], NULL, NULL, b.data()); o = fopen((out + "/stress_rock.f64").c_str(), "wb"); if (!o || fwrite(b.data(), 8, b.size(), o) != b.size()) die("cannot write stress_rock.f64"); fclose(o); }
    return 0; }
  if (m.nRock) { m.blocks.reset(new BlockOperator(m.el, m.grid)); mb = m.blocks->megabytes(); double bottom = -1; SteadyFlow s; m.steady.assign(6*m.nRock, 0.);
    for (const Fault &g : m.f) { const double b = g.top + g.ze[g.nz]*g.sd; if (b != bottom) { s.solve(b, m.grid.ze[m.grid.nz], m.rockN, [&](double z) { size_t k = std::upper_bound(rz.begin(), rz.end(), z) - rz.begin(); k = std::min(rz.size() - 1, std::max((size_t)1, k)); const double w = std::min(1., std::max(0., (z - rz[k-1])/(rz[k] - rz[k-1]))); return exp(log(rA[k-1]) + w*log(rA[k]/rA[k-1])); }); bottom = b; }
      m.link.emplace_back(new RockLink(m.el, g, m.grid, patch, in.num("rock_tolerance", .1), m.plates && m.byDepth && g.nx*g.dx < 1e4)); { double left = 1, right = 1; if (m.leftViscosity != 1 && m.boundary[&g - &m.f[0]]) m.sides(left, right); m.link.back()->setPattern(s, left, right, m.given ? &m.rate[g.first] : NULL); if (m.given) for (int i = 0; i < 6*m.nRock; i++) m.steady[i] += m.link.back()->pattern[i]; } mb += m.link.back()->megabytes(); if (FILE *o = fopen((out + "/pattern_" + g.name + ".f64").c_str(), "wb")) { const vec &v = m.link.back()->pattern; fwrite(v.data(), 8, v.size(), o); fclose(o); } }
    if (background != 0) for (int i = 0; i < m.nRock; i++) m.steady[3*m.nRock + i] += background;   // shear of the whole region by faults that are not here
    printf("%d x %d x %d blocks of flowing rock from %g to %g km, %.0f MB\n", m.grid.nx, m.grid.ny, m.grid.nz, m.grid.ze[0], m.grid.ze[m.grid.nz], mb); }

  if (wantSteady) return steadyState(m, out);

  vec y(m.size, 0.), y1, k1(m.size, 0.), k2(m.size, 0.), k3(m.size, 0.), k4(m.size, 0.); std::copy(psi0.begin(), psi0.end(), y.begin() + m.oPsi); std::copy(tau0.begin(), tau0.end(), y.begin() + m.oTau); std::copy(m.sig0.begin(), m.sig0.end(), y.begin() + m.oSig); for (int i = 0; i < m.nRock; i++) y[m.oRock + 3*m.nRock + i] = rockTau[i/(m.nRock/m.grid.nz)]; if (m.cohesive) std::copy(sin0.begin(), sin0.end(), y.begin() + m.oC); if (m.anyOblique) for (int i = 0; i < N; i++) if (m.oblique[m.owner[i]]) y[m.oTau2 + i] = two0[i];
  double t = 0, h = 1e-2, eold = 1, tSeries = -1e30; long step = 0, rejected = 0, events = 0; std::vector<Event> ev(nf);
  const std::string cp = out + "/checkpoint.bin"; const double head[4] = {20261228, (double)m.size, (double)N, (double)nf}; bool resumed = false;
  if (FILE *c = fopen(cp.c_str(), "rb")) { double g[4], q[8]; if (fread(g, 8, 4, c) != 4 || memcmp(g, head, sizeof g)) die("the checkpoint in " + out + " is from another problem"); if (fread(q, 8, 8, c) != 8 || fread(y.data(), 8, m.size, c) != (size_t)m.size) die("bad checkpoint");
    t = q[0]; h = q[1]; eold = q[2]; tSeries = q[3]; step = (long)q[4]; rejected = (long)q[5]; events = (long)q[6];
    for (Event &e : ev) { double w[4]; if (fread(w, 8, 4, c) != 4) die("bad checkpoint"); e.on = w[0] > 0; e.t0 = w[1]; e.peak = w[2]; e.cell = (int)w[3]; if (e.on) { e.slip0.resize(N); if (fread(e.slip0.data(), 8, N, c) != (size_t)N) die("bad checkpoint"); if (m.anyOblique) { e.up0.resize(N); if (fread(e.up0.data(), 8, N, c) != (size_t)N) die("bad checkpoint"); } } } fclose(c); resumed = true; printf("RESTARTING from step %ld, %.3f yr\n", step, t/YEAR); }
  auto checkpoint = [&]() { const std::string tmp = cp + ".tmp"; FILE *c = fopen(tmp.c_str(), "wb"); if (!c) die("cannot write " + tmp); const double q[8] = {t, h, eold, tSeries, (double)step, (double)rejected, (double)events, 0}; bool ok = fwrite(head, 8, 4, c) == 4 && fwrite(q, 8, 8, c) == 8 && fwrite(y.data(), 8, m.size, c) == (size_t)m.size;
    for (Event &e : ev) { const double w[4] = {(double)e.on, e.t0, e.peak, (double)e.cell}; ok = ok && fwrite(w, 8, 4, c) == 4 && (!e.on || (fwrite(e.slip0.data(), 8, N, c) == (size_t)N && (!m.anyOblique || fwrite(e.up0.data(), 8, N, c) == (size_t)N))); } ok = fclose(c) == 0 && ok; if (!ok) die("cannot write the checkpoint (disk full?)"); rename(tmp.c_str(), cp.c_str()); };
  FILE *fe = fopen((out + "/events.csv").c_str(), resumed ? "a" : "w"), *fs = fopen((out + "/series.csv").c_str(), resumed ? "a" : "w"), *fd = fopen((out + "/event_slip.f32").c_str(), resumed ? "ab" : "wb"); FILE *fu = m.anyOblique ? fopen((out + "/event_updip.f32").c_str(), resumed ? "ab" : "wb") : NULL; if (!fe || !fs || !fd) die("cannot write to " + out);
  if (!resumed) { fprintf(fe, "event,fault,onset_yr,duration_s,peakV_m_per_s,x_km,depth_km,moment_Nm,Mw,area_km2,length_km,mean_slip_m,max_slip_m,dtau_MPa,dsig_MPa%s\n", m.anyOblique ? ",rake_deg" : ""); fprintf(fs, "step,time_yr"); for (const Fault &g : m.f) for (const char *q : {"maxV", "potencyRate_m3_per_s", "slip10_m", "rootRate_m_per_s", "tau_MPa", "sig_MPa", "exteriorSlip_m"}) fprintf(fs, ",%s_%s", g.name.c_str(), q); for (int k = 0; k < nf; k++) if (m.oblique[k]) fprintf(fs, ",%s_upDip10_m,%s_dipTau_MPa", m.f[k].name.c_str(), m.f[k].name.c_str()); fprintf(fs, "\n"); }
  signal(SIGTERM, onSignal); signal(SIGINT, onSignal);

  std::vector<vec> tauOn(nf), sigOn(nf);
  // snapshots.bin: 4 doubles (cells, exterior slips, block strains, 0), then for each time: the time (s), slip of all cells, exterior slips, strain of the blocks beyond the faults' steady flow (6 components in turn), as doubles
  size_t nextSnap = 0; while (nextSnap < snaps.size() && snaps[nextSnap] < t) nextSnap++; const int nExt = 2*m.nRows + nf, nFlow = m.oFlow ? 6*m.nRock : 0; FILE *fn = snaps.empty() ? NULL : fopen((out + "/snapshots.bin").c_str(), resumed && t > 0 ? "ab" : "wb"); if (fn && !(resumed && t > 0)) { const double w[4] = {(double)N, (double)nExt, (double)nFlow, 0}; fwrite(w, 8, 4, fn); }
  auto snap = [&]() { fwrite(&t, 8, 1, fn); fwrite(&y[m.oSlip], 8, N, fn); fwrite(&y[m.oExt], 8, nExt, fn); if (nFlow) fwrite(&y[m.oFlow], 8, nFlow, fn); fflush(fn); nextSnap++; }; if (fn && nextSnap < snaps.size() && snaps[nextSnap] <= t) snap();
  // earthquakes put in at given times: the slip, and what it does to the stress on all cells and in the blocks. A cell that this drives to slip fast radiates part of the step at once: friction gets what is left of the stress
  // after eta V, where V is the slip rate at which it carries just that
  auto shared = [&](int i, double total) { const double sg = y[m.oSig + i], C = m.cohesive ? y[m.oC + i] : 0, q = fabs(total), as = m.a[i]*sg, o = y[m.oPsi + i]/m.a[i]; auto V = [&](double x) { const double u = (x - C)/as; return x > C ? m.v0*(exp(std::min(700., u - o)) - exp(-u - o)) : 0; };
    if (m.eta*V(q) < 1e-9*q) return total; double lo = 0, hi = q; for (int k = 0; k < 200 && hi - lo > 1e-15*q; k++) { const double x = .5*(lo + hi); (x + m.eta*V(x) > q ? hi : lo) = x; } return total < 0 ? -lo : lo; };
  for (size_t j = 0; j < jump.size(); j++) { vec z(N, 0.), c(2*(size_t)N + 6*m.nRock, 0.), none(6*m.nRock + 1, 0.); if (slips[j]) { z = jump[j]; m.average(z.data()); m.respond(z.data(), none.data(), &c[0], &c[N], m.nRock ? &c[2*N] : NULL); if (m.bimaterial != 0) m.clamp(z.data(), &c[N]); } else c = jump[j]; m.average(&c[0]); m.average(&c[N]); z.insert(z.end(), c.begin(), c.end()); jump[j] = z; }
  size_t nextQuake = 0; while (resumed && nextQuake < imposed.size() && imposed[nextQuake].t <= t + 1e-6) nextQuake++;
  auto quakes = [&]() { bool any = false; for (; nextQuake < imposed.size() && imposed[nextQuake].t <= t + 1e-6; nextQuake++) { const Imposed &q = imposed[nextQuake]; const vec &c = jump[q.what]; for (int i = 0; i < N; i++) { y[m.oSlip + i] += q.w*c[i]; y[m.oSig + i] += q.w*c[2*N + i]; y[m.oTau + i] = shared(i, y[m.oTau + i] + q.w*c[N + i]); } for (int i = 0; i < 6*m.nRock; i++) y[m.oRock + i] += q.w*c[3*N + i]; any = true; } if (any) { h = std::min(h, 1e-2); eold = 1; } return any; };
  quakes(); m.rates(y, k1); const double es = 1;
  while (t < tmax && step < maxSteps && !stopSignal) {
    if (t + h > tmax) h = tmax - t;
    if (nextSnap < snaps.size() && t + h > snaps[nextSnap]) h = std::max(snaps[nextSnap] - t, 1e-6);
    if (nextQuake < imposed.size() && t + h > imposed[nextQuake].t) h = std::max(imposed[nextQuake].t - t, 1e-6);
    y1.resize(m.size); double *py1 = y1.data(); const double *py = y.data(), *p1 = k1.data(), *p2 = k2.data(), *p3 = k3.data();
    parfor(m.size, [=](int p, int q) { for (int i = p; i < q; i++) py1[i] = py[i] + .5*h*p1[i]; }); m.rates(y1, k2);
    parfor(m.size, [=](int p, int q) { for (int i = p; i < q; i++) py1[i] = py[i] + .75*h*p2[i]; }); m.rates(y1, k3);
    parfor(m.size, [=](int p, int q) { for (int i = p; i < q; i++) py1[i] = py[i] + h*(2*p1[i] + 3*p2[i] + 4*p3[i])/9; }); m.rates(y1, k4);
    std::vector<double> part(64, 0.); double *pp = part.data(); const double *p4 = k4.data(); // largest error: psi, tau and sig as friction, Phi, the blocks' stress
    { const int nt = std::max(1, std::min(nThreads(), 64)); parfor(nt, [&, pp, p4](int a, int b) { for (int w = a; w < b; w++) { double e = 0; for (int o = 0; o < 5; o++) { const int off = o == 0 ? m.oPsi : o == 1 ? m.oTau : o == 2 ? m.oSig : o == 3 ? m.oPhi : m.oRock, n = o < 3 ? N : o == 3 ? m.oRock - m.oPhi : m.size - m.oRock;
          for (int i = (int)((long)n*w/nt); i < (int)((long)n*(w + 1)/nt); i++) { const int j = off + i; const double q = fabs(h*(-5*p1[j]/72 + p2[j]/12 + p3[j]/9 - p4[j]/8))/(o == 0 ? es : o >= 3 ? 10. : m.sig0[i]); if (!(q <= e)) { e = q; if (q != q) { o = 5; break; } } } } pp[w] = e; } }); }   // a number that is none ends the search, or the next one would hide it
    if (m.anyOblique) { double e = 0; for (int i = 0; i < N; i++) { const int j = m.oTau2 + i; const double q = fabs(h*(-5*p1[j]/72 + p2[j]/12 + p3[j]/9 - p4[j]/8))/m.sig0[i]; if (!(q <= e)) e = q; } if (part[0] == part[0] && !(e <= part[0])) part[0] = e; }
    double er = 0; for (double q : part) if (!(q <= er)) { er = q; if (q != q) break; }
    er /= tol; if (!(er == er) || std::isinf(er)) er = 1e6;
    if (er > 1) { rejected++; h *= std::max(.2, .9*pow(er, -1/3.)); if (h < 1e-9) { int c = 0; for (int i = 0; i < N; i++) if (!(y[m.oSig + i] >= y[m.oSig + c])) c = i; const Fault &g = m.f[m.owner[c]]; const int i = c - g.first; char w[300];
        snprintf(w, sizeof w, "time step too small at step %ld, %.4f yr. The least normal stress is %.3g MPa, on %s at x = %.1f km along strike and %.1f km depth (shear stress %.3g MPa, slip %.3g m)", step, t/YEAR, y[m.oSig + c], g.name.c_str(), g.xs(i % g.nx), g.top + g.zc[i/g.nx]*g.sd, y[m.oTau + c], y[m.oSlip + c]); checkpoint(); die(w); } continue; }
    t += h; y.swap(y1); k1.swap(k4); step++; 
    h *= std::min(3., std::max(.3, .9*pow(std::max(er, 1e-8), -.7/3)*pow(eold, .4/3))); eold = std::max(er, 1e-4);

    if (nextSnap < snaps.size() && t >= snaps[nextSnap] - 1e-6) snap();
    if (quakes()) m.rates(y, k1);

    // events and series (V, Vc are those of the last stage, at the new time)
    bool line = t - tSeries >= every; std::vector<double> vmax(nf, 0.);
    for (int k = 0; k < nf; k++) { const Fault &g = m.f[k]; int at = g.first; const double way = m.way[k]; for (int i = g.first; i < g.first + g.cells(); i++) if (way*m.V[i] > way*m.V[at]) at = i; vmax[k] = way*m.V[at]; Event &e = ev[k];
      if (vmax[k] > 1e3) { char w[200]; snprintf(w, sizeof w, "a slip rate of %.3g m/s on %s, at x = %.1f km along strike and %.1f km depth, at step %ld, %.4f yr: no rock does that", vmax[k], g.name.c_str(), g.xs((at - g.first) % g.nx), g.top + g.zc[(at - g.first)/g.nx]*g.sd, step, t/YEAR); checkpoint(); die(w); }
      if (!e.on && vmax[k] > vOn) { e.on = true; e.t0 = t; e.peak = 0; e.cell = at; e.slip0.assign(y.begin() + m.oSlip, y.begin() + m.oSlip + N); if (m.anyOblique) e.up0.assign(y.begin() + m.oSlip2, y.begin() + m.oSlip2 + N); tauOn[k].assign(y.begin() + m.oTau, y.begin() + m.oTau + N); if (m.oblique[k]) for (int i = 0; i < N; i++) tauOn[k][i] = hypot(y[m.oTau + i], y[m.oTau2 + i]); sigOn[k].assign(y.begin() + m.oSig, y.begin() + m.oSig + N); line = true; }
      if (e.on) { e.peak = std::max(e.peak, vmax[k]); if (vmax[k] < vOff) { e.on = false; line = true; double M0 = 0, A = 0, As = 0, big = 0, dt = 0, ds = 0, p1 = 0, p2 = 0; const bool two = m.oblique[k]; std::vector<float> up(m.anyOblique ? g.cells() : 0); int lo = g.nx, hi = -1; std::vector<float> s(g.cells());
          for (int i = 0; i < g.cells(); i++) { const int c = g.first + i; const double along = way*(y[m.oSlip + c] - e.slip0[c]), dip = two ? y[m.oSlip2 + c] - e.up0[c] : 0, q = two ? hypot(along, dip) : along; s[i] = (float)(way*along); if (two) up[i] = (float)dip; p1 += m.area[c]*along; p2 += m.area[c]*dip; M0 += m.el.mu*1e9*m.area[c]*1e6*q; if (q > .1) { A += m.area[c]; As += m.area[c]*q; big = std::max(big, q); lo = std::min(lo, i % g.nx); hi = std::max(hi, i % g.nx); if (!tauOn[k].empty()) { dt += m.area[c]*way*(tauOn[k][c] - (two ? hypot(y[m.oTau + c], y[m.oTau2 + c]) : y[m.oTau + c])); ds += m.area[c]*(y[m.oSig + c] - sigOn[k][c]); } } }
          if (A > 0) { events++; fprintf(fe, "%ld,%s,%.6f,%.2f,%.4f,%.2f,%.2f,%.4e,%.3f,%.1f,%.1f,%.3f,%.3f,%.3f,%.4f", events, g.name.c_str(), e.t0/YEAR, t - e.t0, e.peak, g.xs((e.cell - g.first) % g.nx), g.top + g.zc[(e.cell - g.first)/g.nx]*g.sd, M0, (log10(M0) - 9.05)/1.5, A, (hi - lo + 1)*g.dx, As/A, big, dt/A, ds/A); if (m.anyOblique) fprintf(fe, ",%.1f", atan2(p2, p1)*180/M_PI); fprintf(fe, "\n"); fflush(fe); fwrite(s.data(), 4, s.size(), fd); fflush(fd); if (fu) { fwrite(up.data(), 4, up.size(), fu); fflush(fu); } } } } }
    if (line) { tSeries = t; fprintf(fs, "%ld,%.9f", step, t/YEAR);
      for (int k = 0; k < nf; k++) { const Fault &g = m.f[k]; double pot = 0, s10 = 0, w10 = 0, rt = 0, wr = 0, ta = 0, si = 0, w = 0; for (int r = 0; r < g.nz; r++) { const double z = g.top + g.zc[r]*g.sd; for (int i = 0; i < g.nx; i++) { const int c = g.first + r*g.nx + i; const double A = m.area[c]; pot += A*1e6*(m.V[c] + m.Vc[c]); if (z > 9 && z < 11) { s10 += A*y[m.oSlip + c]; w10 += A; } if (z > 24 && z < 26) { rt += A*(m.V[c] + m.Vc[c]); wr += A; } if (z > 2 && z < 18) { ta += A*y[m.oTau + c]; si += A*y[m.oSig + c]; w += A; } } }
        fprintf(fs, ",%.4e,%.4e,%.5f,%.4e,%.5f,%.5f,%.5f", vmax[k], pot, w10 > 0 ? s10/w10 : 0, wr > 0 ? rt/wr : 0, w > 0 ? ta/w : 0, w > 0 ? si/w : 0, y[m.oExt + 2*m.nRows + k]); }
      for (int k = 0; k < nf; k++) if (m.oblique[k]) { const Fault &g = m.f[k]; double u = 0, wu = 0, ta = 0, w = 0; for (int c = 0; c < g.cells(); c++) { const double z = g.top + g.zc[c/g.nx]*g.sd, A = m.area[g.first + c]; if (z > 9 && z < 11) { u += A*y[m.oSlip2 + g.first + c]; wu += A; } if (z > 2 && z < 18) { ta += A*y[m.oTau2 + g.first + c]; w += A; } } fprintf(fs, ",%.5f,%.5f", wu > 0 ? u/wu : 0, w > 0 ? ta/w : 0); }
      fprintf(fs, "\n"); if (step % 200 == 0) fflush(fs); }
    if (step % 1000 == 0) { printf("%ld: %.4f yr, dt %.3e s, V", step, t/YEAR, h); for (double v : vmax) printf(" %.2e", v); printf("\n"); fflush(stdout); fflush(fs); }
    if (step % chk == 0) { fflush(fs); checkpoint(); }
  }
  fclose(fe); fclose(fs); fclose(fd); if (fu) fclose(fu); checkpoint(); printf("%s at step %ld, %.4f yr: %ld rejected steps, %ld evaluations, %ld events\n", stopSignal ? "STOPPED by a signal" : "finished", step, t/YEAR, rejected, m.evaluations, events);
  return stopSignal ? 128 + stopSignal : 0;
}
