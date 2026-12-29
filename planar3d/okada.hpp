#ifndef OKADA_HPP_INCLUDED
#define OKADA_HPP_INCLUDED
#include <cmath>

/*
 * Slip on a rectangle in an elastic half-space, or its opening: displacement and its gradients at depth
 * (Okada 1992, Bull. Seismol. Soc. Am. 82, 1018-1040, tables 6 to 9).
 *
 * Okada's frame: x along strike, y horizontal to the left of strike, z up (0 at the surface). The
 * plane dips towards -y; its points are (x, -d cos(dip), -(top + d sin(dip))) at down-dip distance d.
 * Slip s > 0 here is right-lateral: the side y > 0 moves by +s along x relative to the other. The other two, in okadaCorner3 only: up-dip slip
 * (thrust): the side y > 0, below the plane, moves down dip by s relative to the other; opening: it moves away from the other by s.
 *
 * The field of a rectangle is the sum of four corner terms (Chinnery's notation),
 *     f(xi1, eta1) - f(xi1, eta2) - f(xi2, eta1) + f(xi2, eta2),
 * and okadaCorner gives one of them, so that cells of a regular grid can share their corners.
 *
 * On the line that carries an edge on beyond its ends two of the four have terms without limit, which cancel. They are dropped there, as in Okada's DC3D, within LINE of it: by the
 * distance from the line, which is the same for both corners. DC3D goes by R + eta (or R + xi), which is not: half a millimetre off the line one corner could drop them and the other keep them.
 */
static const double LINE = 1e-8;                           // km. Closer than cells ever are by design, farther than rounding puts what should be on the line

// out[0..2]: displacement; out[3..5], [6..8], [9..11]: its derivatives with x, y, z. For unit right-lateral slip.
inline void okadaCorner(double alpha, double sd, double cd, double top, double xi, double y, double z, double d, double out[12])
{
  const double alp1 = 0.5*(1 - alpha), alp2 = 0.5*alpha, alp3 = (1 - alpha)/alpha, alp4 = 1 - alpha, alp5 = alpha;
  for (int i = 0; i < 12; i++) out[i] = 0;

  for (int image = 0; image < 2; image++) {
    const double D = image ? top - z : top + z;
    const double p = y*cd + D*sd, q0 = y*sd - D*cd;
    const double et = p + d;                            // the edge lies d down dip: aw = -d
    const double q = std::fabs(q0) < LINE ? 0. : q0;
    const double xi2 = xi*xi, et2 = et*et, q2 = q*q, R2 = xi2 + et2 + q2, R = std::sqrt(R2), R3 = R*R2, R5 = R3*R2;
    const double yt = et*cd + q*sd, dt = et*sd - q*cd;
    const double tt = q == 0 ? 0 : std::atan(xi*et/(q*R));

    // R + xi and R + eta without cancellation; terms that are singular on the edges' extensions are dropped there, as in Okada's DC3D
    double X11 = 0, Y11 = 0, Y32 = 0, X53 = 0, Y53 = 0, ale;
    const double rxi = xi < 0 ? (et2 + q2)/(R - xi) : R + xi, ret = et < 0 ? (xi2 + q2)/(R - et) : R + et;
    if (xi > 0 ? R > 0 : et2 + q2 > LINE*LINE) { X11 = 1/(R*rxi); X53 = (8*R2 + 9*R*xi + 3*xi2)*X11*X11*X11/R2; }
    if (et > 0 ? R > 0 : xi2 + q2 > LINE*LINE) { ale = std::log(ret); Y11 = 1/(R*ret); Y32 = (R + ret)*Y11*Y11/R; Y53 = (8*R2 + 9*R*et + 3*et2)*Y11*Y11*Y11/R2; }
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

// All three kinds at once: out[0] right-lateral slip, out[1] up-dip slip (thrust), out[2] opening; each as in okadaCorner.
inline void okadaCorner3(double alpha, double sd, double cd, double top, double xi, double y, double z, double d, double out[3][12])
{
  okadaCorner(alpha, sd, cd, top, xi, y, z, d, out[0]);
  const double alp1 = 0.5*(1 - alpha), alp2 = 0.5*alpha, alp3 = (1 - alpha)/alpha, alp4 = 1 - alpha, alp5 = alpha, sdcd = sd*cd, sdsd = sd*sd, cdcd = cd*cd;
  for (int k = 1; k < 3; k++) for (int i = 0; i < 12; i++) out[k][i] = 0;
  for (int image = 0; image < 2; image++) {
    const double D = image ? top - z : top + z, p = y*cd + D*sd, q0 = y*sd - D*cd, et = p + d, q = std::fabs(q0) < LINE ? 0. : q0;
    const double xi2 = xi*xi, et2 = et*et, q2 = q*q, R2 = xi2 + et2 + q2, R = std::sqrt(R2), R3 = R*R2, R5 = R3*R2, yt = et*cd + q*sd, dt = et*sd - q*cd, tt = q == 0 ? 0 : std::atan(xi*et/(q*R));
    double X11 = 0, X32 = 0, X53 = 0, Y11 = 0, Y32 = 0, Y53 = 0, alx, ale; const double rxi = xi < 0 ? (et2 + q2)/(R - xi) : R + xi, ret = et < 0 ? (xi2 + q2)/(R - et) : R + et;
    if (xi > 0 ? R > 0 : et2 + q2 > LINE*LINE) { alx = std::log(rxi); X11 = 1/(R*rxi); X32 = (R + rxi)*X11*X11/R; X53 = (8*R2 + 9*R*xi + 3*xi2)*X11*X11*X11/R2; } else alx = -std::log(R - xi);
    if (et > 0 ? R > 0 : xi2 + q2 > LINE*LINE) { ale = std::log(ret); Y11 = 1/(R*ret); Y32 = (R + ret)*Y11*Y11/R; Y53 = (8*R2 + 9*R*et + 3*et2)*Y11*Y11*Y11/R2; } else ale = -std::log(R - et);
    const double ey = sd/R - yt*q/R3, ez = cd/R + dt*q/R3, fy = dt/R3 + xi2*Y32*sd, fz = yt/R3 + xi2*Y32*cd, gy = 2*X11*sd - yt*q*X32, gz = 2*X11*cd + dt*q*X32, hy = dt*q*X32 + xi*q*Y32*sd, hz = yt*q*X32 + xi*q*Y32*cd;
    const double xy = xi*Y11, qx = q*X11, qy = q*Y11;
    const double a[2][12] = {
      {alp2*q/R, 0.5*tt + alp2*et*qx, alp1*alx - alp2*q*qx, -alp2*xi*q/R3, -0.5*qy - alp2*et*q/R3, alp1/R + alp2*q2/R3,
       alp2*ey, alp1*dt*X11 + 0.5*xy*sd + alp2*et*gy, alp1*yt*X11 - alp2*q*gy, alp2*ez, alp1*yt*X11 + 0.5*xy*cd + alp2*et*gz, -alp1*dt*X11 - alp2*q*gz},
      {-alp1*ale - alp2*q*qy, -alp1*alx - alp2*q*qx, 0.5*tt - alp2*(et*qx + xi*qy), -alp1*xy + alp2*xi*q2*Y32, -alp1/R + alp2*q2/R3, -alp1*qy - alp2*q*q2*Y32,
       -alp1*(cd/R + qy*sd) - alp2*q*fy, -alp1*yt*X11 - alp2*q*gy, alp1*(dt*X11 + xy*sd) + alp2*q*hy, alp1*(sd/R - qy*cd) - alp2*q*fz, alp1*dt*X11 - alp2*q*gz, alp1*(yt*X11 + xy*cd) + alp2*q*hz}};
    double b[2][12] = {}, c[2][12] = {};
    if (image) {
      const double Rd = R + dt, D11 = 1/(R*Rd), aj2 = xi*yt/Rd*D11, aj5 = -(dt + yt*yt/Rd)*D11; double ai3, ai4, ak1, ak3, aj3, aj6;
      if (cd != 0) { const double X = std::sqrt(xi2 + q2); ai4 = xi == 0 ? 0 : (xi/Rd*sdcd + 2*std::atan((et*(X + q*cd) + X*(R + X)*sd)/(xi*(R + X)*cd)))/cdcd; ai3 = (yt*cd/Rd - ale + sd*std::log(Rd))/cdcd;
        ak1 = xi*(D11 - Y11*sd)/cd; ak3 = (qy - yt*D11)/cd; aj3 = (ak1 - aj2*sd)/cd; aj6 = (ak3 - aj5*sd)/cd; }
      else { const double Rd2 = Rd*Rd; ai3 = 0.5*(et/Rd + yt*q/Rd2 - ale); ai4 = 0.5*xi*yt/Rd2; ak1 = xi*q/Rd*D11; ak3 = sd/Rd*(xi2*D11 - 1); aj3 = -xi/Rd2*(q2*D11 - 0.5); aj6 = -yt/Rd2*(xi2*D11 - 0.5); }
      const double ak4 = xy*cd - ak1*sd, aj1 = aj5*cd - aj6*sd, aj4 = -xy - aj2*cd + aj3*sd;
      const double B[2][12] = {
        {-q/R + alp3*ai3*sdcd, -et*qx - tt - alp3*xi/Rd*sdcd, q*qx + alp3*ai4*sdcd, xi*q/R3 + alp3*aj4*sdcd, et*q/R3 + qy + alp3*aj5*sdcd, -q2/R3 + alp3*aj6*sdcd,
         -ey + alp3*aj1*sdcd, -et*gy - xy*sd + alp3*aj2*sdcd, q*gy + alp3*aj3*sdcd, -ez - alp3*ak3*sdcd, -et*gz - xy*cd - alp3*xi*D11*sdcd, q*gz - alp3*ak4*sdcd},
        {q*qy - alp3*ai3*sdsd, q*qx + alp3*xi/Rd*sdsd, et*qx + xi*qy - tt - alp3*ai4*sdsd, -xi*q2*Y32 - alp3*aj4*sdsd, -q2/R3 - alp3*aj5*sdsd, q*q2*Y32 - alp3*aj6*sdsd,
         q*fy - alp3*aj1*sdsd, q*gy - alp3*aj2*sdsd, -q*hy - alp3*aj3*sdsd, q*fz + alp3*ak3*sdsd, q*gz + alp3*xi*D11*sdsd, -q*hz + alp3*ak4*sdsd}};
      const double C = dt + z, h = q*cd - z, Z32 = sd/R3 - h*Y32, Z53 = 3*sd/R5 - h*Y53, Y0 = Y11 - xi2*Y32, Z0 = Z32 - xi2*Z53, ppy = cd/R3 + q*Y32*sd, ppz = sd/R3 - q*Y32*cd, qq = z*Y32 + Z32 + Z0;
      const double qqy = 3*C*dt/R5 - qq*sd, qqz = 3*C*yt/R5 - qq*cd + q*Y32, qr = 3*q/R5, cdr = (C + dt)/R3, yy0 = yt/R3 - Y0*cd;
      const double E[2][12] = {
        {alp4*cd/R - qy*sd - alp5*C*q/R3, alp4*yt*X11 - alp5*C*et*q*X32, -dt*X11 - xy*sd - alp5*C*(X11 - q2*X32), -alp4*xi/R3*cd + alp5*C*xi*qr + xi*q*Y32*sd, -alp4*yt/R3 + alp5*C*et*qr, dt/R3 - Y0*sd + alp5*C/R3*(1 - 3*q2/R2),
         -alp4*et/R3 + Y0*sdsd - alp5*(cdr*sd - C*yt*qr), alp4*(X11 - yt*yt*X32) - alp5*C*((dt + 2*q*cd)*X32 - yt*et*q*X53), xi*ppy*sd + yt*dt*X32 + alp5*C*((yt + 2*q*sd)*X32 - yt*q2*X53),
         -q/R3 + Y0*sdcd - alp5*(cdr*cd + C*dt*qr), alp4*yt*dt*X32 - alp5*C*((yt - 2*q*sd)*X32 + dt*et*q*X53), -xi*ppz*sd + X11 - dt*dt*X32 - alp5*C*((dt - 2*q*cd)*X32 - dt*q2*X53)},
        {-alp4*(sd/R + qy*cd) - alp5*(z*Y11 - q2*Z32), alp4*2*xy*sd + dt*X11 - alp5*C*(X11 - q2*X32), alp4*(yt*X11 + xy*cd) + alp5*q*(C*et*X32 + xi*Z32), alp4*xi/R3*sd + xi*q*Y32*cd + alp5*xi*(3*C*et/R5 - 2*Z32 - Z0),
         alp4*2*Y0*sd - dt/R3 + alp5*C/R3*(1 - 3*q2/R2), -alp4*yy0 - alp5*(C*et*qr - q*Z0), alp4*(q/R3 + Y0*sdcd) + alp5*(z/R3*cd + C*dt*qr - q*Z0*sd), -alp4*2*xi*ppy*sd - yt*dt*X32 + alp5*C*((yt + 2*q*sd)*X32 - yt*q2*X53),
         -alp4*(xi*ppy*cd - X11 + yt*yt*X32) + alp5*(C*((dt + 2*q*cd)*X32 - yt*et*q*X53) + xi*qqy), -et/R3 + Y0*cdcd - alp5*(z/R3*sd - C*yt*qr - Y0*sdsd + q*Z0*cd),
         alp4*2*xi*ppz*sd - X11 + dt*dt*X32 - alp5*C*((dt - 2*q*cd)*X32 - dt*q2*X53), alp4*(xi*ppz*cd + yt*dt*X32) + alp5*(C*((yt - 2*q*sd)*X32 + dt*et*q*X53) + xi*qqz)}};
      for (int k = 0; k < 2; k++) for (int i = 0; i < 12; i++) { b[k][i] = B[k][i]; c[k][i] = E[k][i]; }
    }
    for (int k = 0; k < 2; k++) { double du[12]; const double *A = a[k], *B = b[k], *C = c[k];
      for (int i = 0; i < 12; i += 3) {
        if (!image) { const double s = i == 9 ? -1 : 1; du[i] = -s*A[i]; du[i+1] = s*(-A[i+1]*cd + A[i+2]*sd); du[i+2] = s*(-A[i+1]*sd - A[i+2]*cd); }
        else { du[i] = A[i] + B[i] + z*C[i]; du[i+1] = (A[i+1] + B[i+1] + z*C[i+1])*cd - (A[i+2] + B[i+2] + z*C[i+2])*sd; du[i+2] = (A[i+1] + B[i+1] - z*C[i+1])*sd + (A[i+2] + B[i+2] - z*C[i+2])*cd; } }
      if (image) { du[9] += C[0]; du[10] += C[1]*cd - C[2]*sd; du[11] -= C[1]*sd + C[2]*cd; }
      for (int i = 0; i < 12; i++) out[k + 1][i] += du[i]/(2*M_PI); }
  }
}

// okadaRectangle for all three kinds
inline void okadaRectangle3(double alpha, double sd, double cd, double top, double x1, double x2, double d1, double d2, double x, double y, double z, double u[3][12])
{
  double c[3][12];
  for (int k = 0; k < 3; k++) for (int i = 0; i < 12; i++) u[k][i] = 0;
  for (int m = 0; m < 4; m++) { okadaCorner3(alpha, sd, cd, top, m < 2 ? x - x1 : x - x2, y, z, m % 2 ? d1 : d2, c); const double s = (m == 0 || m == 3) ? 1 : -1; for (int k = 0; k < 3; k++) for (int i = 0; i < 12; i++) u[k][i] += s*c[k][i]; }
}

// stress tensor (xx, yy, zz, xy, xz, yz) of the gradients out[3..11]
inline void stressOf(const double g[12], double lambda, double mu, double s[6])
{
  const double tr = lambda*(g[3] + g[7] + g[11]);
  s[0] = tr + 2*mu*g[3]; s[1] = tr + 2*mu*g[7]; s[2] = tr + 2*mu*g[11];
  s[3] = mu*(g[6] + g[4]); s[4] = mu*(g[9] + g[5]); s[5] = mu*(g[10] + g[8]);
}
#endif
