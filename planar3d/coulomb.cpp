/*
 * Static stress change on given planes from strike-parallel slip on any set of rectangles in an elastic half-space:  coulomb [mu GPa, 30] [nu, 0.25] < list
 *
 *   source   x y strike dip top length width slip      x, y: middle of the top edge (km); strike counterclockwise from x, dip to its right (degrees); down-dip width (km);
 *                                                      slip in m, right-lateral > 0
 *   receiver x y depth strike dip                      a point (km) and the plane there
 *
 * Prints one line per receiver: shear stress change (MPa, > 0 drives right-lateral slip) and normal stress change (MPa, > 0 clamps). Coulomb stress change with friction f, for
 * right-lateral slip: shear - f normal; for left-lateral slip: -shear - f normal. For what the earthquakes of a planar3d run do to its other faults: planar3d run.in transfer.
 */
#include <cstdlib>
#include <cstring>
#include "elastic.hpp"
int main(int argc, char **argv)
{
  Elasticity el = {argc > 1 ? atof(argv[1]) : 30., argc > 2 ? atof(argv[2]) : .25}; std::vector<Fault> S, R; vec len, wid, slip, dep; char l[512], w[32]; double q[8];
  while (fgets(l, sizeof l, stdin)) { const int n = sscanf(l, "%31s %lf %lf %lf %lf %lf %lf %lf %lf", w, q, q+1, q+2, q+3, q+4, q+5, q+6, q+7) - 1; if (n < 0 || w[0] == '#') continue; Fault f; f.x0 = q[0]; f.y0 = q[1];
    if (!strcmp(w, "source") && n == 8) { f.strike = q[2]; f.dip = q[3]; f.top = q[4]; f.setup(); S.push_back(f); len.push_back(q[5]); wid.push_back(q[6]); slip.push_back(q[7]); }
    else if (!strcmp(w, "receiver") && n == 5) { f.strike = q[3]; f.dip = q[4]; f.setup(); R.push_back(f); dep.push_back(q[2]); }
    else { fprintf(stderr, "Error: cannot read: %s", l); return 1; } }
  for (size_t r = 0; r < R.size(); r++) { const double P[3] = {R[r].x0, R[r].y0, -dep[r]}; double t = 0, s = 0; for (size_t k = 0; k < S.size(); k++) { double a, b; traction(el, R[r], P, S[k], -.5*len[k], .5*len[k], 0, wid[k], a, b); t += a*slip[k]; s += b*slip[k]; } printf("%.6g %.6g\n", t, s); }
  return 0;
}
