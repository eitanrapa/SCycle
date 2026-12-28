#ifndef OKADA_HPP_INCLUDED
#define OKADA_HPP_INCLUDED
#include <cmath>

/*
 * Strike slip on a rectangle in an elastic half-space: displacement and its gradients at depth
 * (Okada 1992, Bull. Seismol. Soc. Am. 82, 1018-1040, tables 6 to 9, strike-slip rows).
 *
 * Okada's frame: x along strike, y horizontal to the left of strike, z up (0 at the surface). The
 * plane dips towards -y; its points are (x, -d cos(dip), -(top + d sin(dip))) at down-dip distance d.
 * Slip s > 0 here is right-lateral: the side y > 0 moves by +s along x relative to the other.
 *
 * The field of a rectangle is the sum of four corner terms (Chinnery's notation),
 *     f(xi1, eta1) - f(xi1, eta2) - f(xi2, eta1) + f(xi2, eta2),
 * and okadaCorner gives one of them, so that cells of a regular grid can share their corners.
 */

// out[0..2]: displacement; out[3..5], [6..8], [9..11]: its derivatives with x, y, z. For unit right-lateral slip.
inline void okadaCorner(double alpha, double sd, double cd, double top, double xi, double y, double z, double d, double out[12])
{
  const double alp1 = 0.5*(1 - alpha), alp2 = 0.5*alpha, alp3 = (1 - alpha)/alpha, alp4 = 1 - alpha, alp5 = alpha;
  for (int i = 0; i < 12; i++) out[i] = 0;

  for (int image = 0; image < 2; image++) {
    const double D = image ? top - z : top + z;
    const double p = y*cd + D*sd, q0 = y*sd - D*cd;
    const double et = p + d;                            // the edge lies d down dip: aw = -d
    const double q = std::fabs(q0) < 1e-9*(std::fabs(xi) + std::fabs(et)) ? 0. : q0;
    const double xi2 = xi*xi, et2 = et*et, q2 = q*q, R2 = xi2 + et2 + q2, R = std::sqrt(R2), R3 = R*R2, R5 = R3*R2;
    const double yt = et*cd + q*sd, dt = et*sd - q*cd;
    const double tt = q == 0 ? 0 : std::atan(xi*et/(q*R));

    // R + xi and R + eta without cancellation; terms that are singular on the edges' extensions are dropped there, as in Okada's DC3D
    double X11 = 0, Y11 = 0, Y32 = 0, X53 = 0, Y53 = 0, ale;
    const double rxi = xi < 0 ? (et2 + q2)/(R - xi) : R + xi, ret = et < 0 ? (xi2 + q2)/(R - et) : R + et;
    if (rxi > 1e-14*R) { X11 = 1/(R*rxi); X53 = (8*R2 + 9*R*xi + 3*xi2)*X11*X11*X11/R2; }
    if (ret > 1e-14*R) { ale = std::log(ret); Y11 = 1/(R*ret); Y32 = (R + ret)*Y11*Y11/R; Y53 = (8*R2 + 9*R*et + 3*et2)*Y11*Y11*Y11/R2; }
    else ale = -std::log(R - et);
    (void)X53;
    const double ey = sd/R - yt*q/R3, ez = cd/R + dt*q/R3, fy = dt/R3 + xi2*Y32*sd, fz = yt/R3 + xi2*Y32*cd;
    const double xy = xi*Y11, qy = q*Y11;

    // part A (infinite medium)
    double a[12];
    a[0]  = 0.5*tt + alp2*xi*qy;            a[1]  = alp2*q/R;           a[2]  = alp1*ale - alp2*q*qy;
    a[3]  = -alp1*qy - alp2*xi2*q*Y32;      a[4]  = -alp2*xi*q/R3;      a[5]  = alp1*xy + alp2*xi*q2*Y32;
    a[6]  = alp1*xy*sd + alp2*xi*fy + 0.5*dt*X11;  a[7]  = alp2*ey;     a[8]  = alp1*(cd/R + qy*sd) - alp2*q*fy;
    a[9]  = alp1*xy*cd + alp2*xi*fz + 0.5*yt*X11;  a[10] = alp2*ez;     a[11] = -alp1*(sd/R - qy*cd) - alp2*q*fz;

    double du[12];
    if (!image) {
      for (int i = 0; i < 12; i += 3) {
        const double s = i == 9 ? -1 : 1;
        du[i] = -s*a[i]; du[i+1] = s*(-a[i+1]*cd + a[i+2]*sd); du[i+2] = s*(-a[i+1]*sd - a[i+2]*cd);
      }
    }
    else {
      // part B (surface deformation)
      double b[12];
      const double Rd = R + dt, D11 = 1/(R*Rd), aj2 = xi*yt/Rd*D11, aj5 = -(dt + yt*yt/Rd)*D11;
      double ai3, ai4, ak1, ak3, aj3, aj6;
      if (cd != 0) {
        const double X = std::sqrt(xi2 + q2);
        ai4 = xi == 0 ? 0 : (xi/Rd*sd*cd + 2*std::atan((et*(X + q*cd) + X*(R + X)*sd)/(xi*(R + X)*cd)))/(cd*cd);
        ai3 = (yt*cd/Rd - ale + sd*std::log(Rd))/(cd*cd);
        ak1 = xi*(D11 - Y11*sd)/cd; ak3 = (qy - yt*D11)/cd; aj3 = (ak1 - aj2*sd)/cd; aj6 = (ak3 - aj5*sd)/cd;
      }
      else {
        const double Rd2 = Rd*Rd;
        ai3 = 0.5*(et/Rd + yt*q/Rd2 - ale); ai4 = 0.5*xi*yt/Rd2;
        ak1 = xi*q/Rd*D11; ak3 = sd/Rd*(xi2*D11 - 1); aj3 = -xi/Rd2*(q2*D11 - 0.5); aj6 = -yt/Rd2*(xi2*D11 - 0.5);
      }
      const double ai1 = -xi/Rd*cd - ai4*sd, ai2 = std::log(Rd) + ai3*sd, ak2 = 1/R + ak3*sd;
      const double aj1 = aj5*cd - aj6*sd, aj4 = -xy - aj2*cd + aj3*sd;
      b[0] = -xi*qy - tt - alp3*ai1*sd;         b[1]  = -q/R + alp3*yt/Rd*sd;       b[2]  = q*qy - alp3*ai2*sd;
      b[3] = xi2*q*Y32 - alp3*aj1*sd;           b[4]  = xi*q/R3 - alp3*aj2*sd;      b[5]  = -xi*q2*Y32 - alp3*aj3*sd;
      b[6] = -xi*fy - dt*X11 + alp3*(xy + aj4)*sd;  b[7] = -ey + alp3*(1/R + aj5)*sd;  b[8] = q*fy - alp3*(qy - aj6)*sd;
      b[9] = -xi*fz - yt*X11 + alp3*ak1*sd;     b[10] = -ez + alp3*yt*D11*sd;       b[11] = q*fz + alp3*ak2*sd;

      // part C (multiplied by depth)
      double c[12];
      const double C = dt + z, h = q*cd - z, Z32 = sd/R3 - h*Y32, Z53 = 3*sd/R5 - h*Y53, Y0 = Y11 - xi2*Y32, Z0 = Z32 - xi2*Z53;
      const double ppy = cd/R3 + q*Y32*sd, ppz = sd/R3 - q*Y32*cd, qq = z*Y32 + Z32 + Z0;
      const double qqy = 3*C*dt/R5 - qq*sd, qqz = 3*C*yt/R5 - qq*cd + q*Y32, qr = 3*q/R5, cdr = (C + dt)/R3, yy0 = yt/R3 - Y0*cd;
      c[0]  = alp4*xy*cd - alp5*xi*q*Z32;
      c[1]  = alp4*(cd/R + 2*qy*sd) - alp5*C*q/R3;
      c[2]  = alp4*qy*cd - alp5*(C*et/R3 - z*Y11 + xi2*Z32);
      c[3]  = alp4*Y0*cd - alp5*q*Z0;
      c[4]  = -alp4*xi*(cd/R3 + 2*q*Y32*sd) + alp5*C*xi*qr;
      c[5]  = -alp4*xi*q*Y32*cd + alp5*xi*(3*C*et/R5 - qq);
      c[6]  = -alp4*xi*ppy*cd - alp5*xi*qqy;
      c[7]  = alp4*2*(dt/R3 - Y0*sd)*sd - yt/R3*cd - alp5*(cdr*sd - et/R3 - C*yt*qr);
      c[8]  = -alp4*q/R3 + yy0*sd + alp5*(cdr*cd + C*dt*qr - (Y0*cd + q*Z0)*sd);
      c[9]  = alp4*xi*ppz*cd - alp5*xi*qqz;
      c[10] = alp4*2*(yt/R3 - Y0*cd)*sd + dt/R3*cd - alp5*(cdr*cd + C*dt*qr);
      c[11] = yy0*cd - alp5*(cdr*sd - C*yt*qr - Y0*sd*sd + q*Z0*cd);

      for (int i = 0; i < 12; i += 3) {
        du[i]   = a[i] + b[i] + z*c[i];
        du[i+1] = (a[i+1] + b[i+1] + z*c[i+1])*cd - (a[i+2] + b[i+2] + z*c[i+2])*sd;
        du[i+2] = (a[i+1] + b[i+1] - z*c[i+1])*sd + (a[i+2] + b[i+2] - z*c[i+2])*cd;
      }
      du[9] += c[0]; du[10] += c[1]*cd - c[2]*sd; du[11] -= c[1]*sd + c[2]*cd;
    }
    for (int i = 0; i < 12; i++) out[i] += du[i];
  }
  for (int i = 0; i < 12; i++) out[i] *= -1/(2*M_PI);   // Okada's slip is left-lateral
}

// Rectangle x1 < x < x2 (along strike), d1 < d < d2 (down dip): displacement and gradients at (x, y, z), z <= 0.
inline void okadaRectangle(double alpha, double sd, double cd, double top, double x1, double x2, double d1, double d2, double x, double y, double z, double u[12])
{
  double c[12];
  for (int i = 0; i < 12; i++) u[i] = 0;
  for (int k = 0; k < 4; k++) {          // xi1 = x - x1, xi2 = x - x2; eta1 = p + d2, eta2 = p + d1
    okadaCorner(alpha, sd, cd, top, k < 2 ? x - x1 : x - x2, y, z, k % 2 ? d1 : d2, c);
    const double s = (k == 0 || k == 3) ? 1 : -1;
    for (int i = 0; i < 12; i++) u[i] += s*c[i];
  }
}

// stress tensor (xx, yy, zz, xy, xz, yz) of the gradients out[3..11]
inline void stressOf(const double g[12], double lambda, double mu, double s[6])
{
  const double tr = lambda*(g[3] + g[7] + g[11]);
  s[0] = tr + 2*mu*g[3]; s[1] = tr + 2*mu*g[7]; s[2] = tr + 2*mu*g[11];
  s[3] = mu*(g[6] + g[4]); s[4] = mu*(g[9] + g[5]); s[5] = mu*(g[10] + g[8]);
}
#endif
