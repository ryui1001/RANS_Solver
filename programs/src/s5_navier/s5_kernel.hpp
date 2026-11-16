#pragma once
// Shared, non-validating S5 kernels: primitive/conservative conversion, Rusanov
// flux, Newtonian stress, Fourier heat flux and the G2 wall reconstruction.
// All callers validate once before entering these loops; the kernels throw
// S5Error on non-finite results rather than clipping.
#include <array>
#include <cmath>
#include <string>

#include "s2_flux.hpp"
#include "s5_navier.hpp"

namespace s5::detail {

inline Prim to_primitive(const s2::Conservative& u, const Gas& gas) {
  Prim w;
  w.rho = u.rho;
  if (!std::isfinite(u.rho) || !(u.rho > 0.0))
    throw S5Error(ErrCode::NonPositiveState, "non-positive or non-finite density",
                  "primitive");
  const double inv = 1.0 / u.rho;
  w.u = u.rho_u * inv;
  w.v = u.rho_v * inv;
  w.w = u.rho_w * inv;
  const double ke = 0.5 * (u.rho_u * w.u + u.rho_v * w.v + u.rho_w * w.w);
  w.p = (gas.gamma - 1.0) * (u.rho_E - ke);
  if (!std::isfinite(w.u) || !std::isfinite(w.v) || !std::isfinite(w.w) ||
      !std::isfinite(w.p) || !(w.p > 0.0))
    throw S5Error(ErrCode::NonPositiveState,
                  "non-positive or non-finite pressure", "primitive");
  w.T = w.p / (w.rho * gas.R);
  if (!std::isfinite(w.T) || !(w.T > 0.0))
    throw S5Error(ErrCode::NonPositiveState,
                  "non-positive or non-finite temperature", "primitive");
  w.a = std::sqrt(gas.gamma * w.p / w.rho);
  return w;
}

inline s2::Conservative to_conservative(const Prim& w, const Gas& gas) {
  s2::Conservative u;
  u.rho = w.rho;
  u.rho_u = w.rho * w.u;
  u.rho_v = w.rho * w.v;
  u.rho_w = w.rho * w.w;
  u.rho_E = w.p / (gas.gamma - 1.0) +
            0.5 * w.rho * (w.u * w.u + w.v * w.v + w.w * w.w);
  return u;
}

// Area-scaled physical inviscid flux (same expression order as S2/S3).
inline s2::Flux physical(const s2::Conservative& u, const Prim& w,
                         const double s[3]) {
  const double vn = w.u * s[0] + w.v * s[1] + w.w * s[2];
  s2::Flux f;
  f.mass = w.rho * vn;
  f.mx = w.rho * w.u * vn + w.p * s[0];
  f.my = w.rho * w.v * vn + w.p * s[1];
  f.mz = w.rho * w.w * vn + w.p * s[2];
  f.energy = (u.rho_E + w.p) * vn;
  return f;
}

// Rusanov flux identical to the S3 dissipative scheme with speed_safety=1.
inline s2::Flux rusanov(const s2::Conservative& L, const Prim& wL,
                        const s2::Conservative& R, const Prim& wR,
                        const s2::FaceGeometry& face) {
  const s2::Flux FL = physical(L, wL, face.s);
  const s2::Flux FR = physical(R, wR, face.s);
  const double n0 = face.s[0] / face.area;
  const double n1 = face.s[1] / face.area;
  const double n2 = face.s[2] / face.area;
  const double unL = wL.u * n0 + wL.v * n1 + wL.w * n2;
  const double unR = wR.u * n0 + wR.v * n1 + wR.w * n2;
  const double wave = std::fmax(std::fabs(unL) + wL.a, std::fabs(unR) + wR.a);
  const double dU[5] = {R.rho - L.rho, R.rho_u - L.rho_u, R.rho_v - L.rho_v,
                        R.rho_w - L.rho_w, R.rho_E - L.rho_E};
  const double half = 0.5 * wave * face.area;
  s2::Flux f;
  f.mass = 0.5 * (FL.mass + FR.mass) - half * dU[0];
  f.mx = 0.5 * (FL.mx + FR.mx) - half * dU[1];
  f.my = 0.5 * (FL.my + FR.my) - half * dU[2];
  f.mz = 0.5 * (FL.mz + FR.mz) - half * dU[3];
  f.energy = 0.5 * (FL.energy + FR.energy) - half * dU[4];
  return f;
}

// Newtonian stress with Stokes hypothesis. grad[i][j] = d(u_i)/d(x_j).
inline void stress_tensor(const double gu[3], const double gv[3],
                          const double gw[3], double mu, double tau[3][3]) {
  const double div = gu[0] + gv[1] + gw[2];
  const double g[3][3] = {{gu[0], gu[1], gu[2]},
                          {gv[0], gv[1], gv[2]},
                          {gw[0], gw[1], gw[2]}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      tau[i][j] = mu * (g[i][j] + g[j][i] -
                        (i == j ? (2.0 / 3.0) * div : 0.0));
}

inline void stress_velocity(const double n[3], const double gu[3],
                            const double gv[3], const double gw[3],
                            double mu, double m[3]) {
  double tau[3][3];
  stress_tensor(gu, gv, gw, mu, tau);
  for (int i = 0; i < 3; ++i)
    m[i] = tau[i][0] * n[0] + tau[i][1] * n[1] + tau[i][2] * n[2];
}

// Magnitude of the traction tangent to a wall. `n` is a unit wall normal and
// `m` is the full traction tau.n; the normal component is removed before taking
// the norm.
inline double tangential_traction_norm(const double m[3], const double n[3]) {
  const double mn = m[0] * n[0] + m[1] * n[1] + m[2] * n[2];
  const double t0 = m[0] - mn * n[0];
  const double t1 = m[1] - mn * n[1];
  const double t2 = m[2] - mn * n[2];
  return std::sqrt(t0 * t0 + t1 * t1 + t2 * t2);
}

// Viscous flux F_v . n (area scaled): momentum tau.n, energy (tau.u).n - q.n.
// `u,v,w` are the face velocities used in the work term.
inline s2::Flux visc_flux(const double n[3], double area,
                          const double gu[3], const double gv[3],
                          const double gw[3], const double gT[3], double u,
                          double v, double w, const Gas& gas) {
  double m[3];
  stress_velocity(n, gu, gv, gw, gas.mu, m);
  const double work = u * m[0] + v * m[1] + w * m[2];
  const double qn = -gas.kappa * (gT[0] * n[0] + gT[1] * n[1] + gT[2] * n[2]);
  s2::Flux f;
  f.mass = 0.0;
  f.mx = m[0] * area;
  f.my = m[1] * area;
  f.mz = m[2] * area;
  f.energy = (work - qn) * area;
  return f;
}

// G2 wall reconstruction: quadratic p(s)=a+b s+c s^2 through phi_w at s=0 with
// cell averages phi1 (cell 1) and phi2 (cell 2). s points into the fluid.
// Returns the derivative at the wall b = d(phi)/ds. Falls back to the G1
// one-sided value if the geometry is degenerate.
inline double wall_derivative(double phi_w, double phi1, double d1, double phi2,
                              double d2, bool has_second) {
  if (!(d1 > 0.0) || !std::isfinite(phi1))
    throw S5Error(ErrCode::InvalidParameter, "invalid wall distance/value",
                  "wall_derivative");
  if (!has_second || !(d2 > d1) || !std::isfinite(phi2))
    return (phi1 - phi_w) / d1;
  const double h1 = 2.0 * d1;
  const double h2 = 2.0 * (d2 - h1);
  if (!(h2 > 0.0)) return (phi1 - phi_w) / d1;
  const double a00 = 0.5 * h1;
  const double a01 = (1.0 / 3.0) * h1 * h1;
  const double a10 = h1 + 0.5 * h2;
  const double a11 = h1 * h1 + h1 * h2 + (1.0 / 3.0) * h2 * h2;
  const double r0 = phi1 - phi_w;
  const double r1 = phi2 - phi_w;
  const double det = a00 * a11 - a01 * a10;
  if (!std::isfinite(det) || std::fabs(det) < 1e-300)
    return (phi1 - phi_w) / d1;
  return (r0 * a11 - r1 * a01) / det;
}

// G3 cell-average-consistent wall reconstruction. Cubic p(s)=a0+b s+c s^2+d s^3
// with p(0)=phi_w and cell averages phi1..phi3 over the three cells adjacent to
// the wall (centroid distances d1<d2<d3 along s, which points into the fluid).
// Returns b = d(phi)/ds at the wall. Exact for a cubic sampled by cell averages,
// so a cell-average state does not degrade the wall gradient to first order
// (Sejekan & Ollivier-Gooch 2016, accuracy-preserving diffusive flux). Falls
// back to G2 when a third cell or the geometry is unavailable.
inline double wall_derivative_avg(double phi_w, double phi1, double d1,
                                  double phi2, double d2, double phi3,
                                  double d3) {
  if (!(d1 > 0.0) || !(d2 > d1) || !(d3 > d2) || !std::isfinite(phi1) ||
      !std::isfinite(phi2) || !std::isfinite(phi3))
    return wall_derivative(phi_w, phi1, d1, phi2, d2,
                           std::isfinite(phi2) && d2 > d1);
  const double dd[3] = {d1, d2, d3};
  const double phi[3] = {phi1, phi2, phi3};
  double M[3][3];
  double rhs[3];
  // Cell widths from contiguous cells whose centroid is the geometric centre and
  // whose first boundary is the wall: w1 = 2 d1, w_j = 2(d_j-d_{j-1}) - w_{j-1}.
  double w[3];
  w[0] = 2.0 * d1;
  w[1] = 2.0 * (d2 - d1) - w[0];
  w[2] = 2.0 * (d3 - d2) - w[1];
  double lo = 0.0;
  for (int j = 0; j < 3; ++j) {
    const double h = w[j];
    const double A = lo;
    const double B = lo + h;
    if (!(h > 0.0) || !(B > A))
      return wall_derivative(phi_w, phi1, d1, phi2, d2, true);
    const double k1 = (B * B - A * A) / 2.0;
    const double k2 = (B * B * B - A * A * A) / 3.0;
    const double k3 = (B * B * B * B - A * A * A * A) / 4.0;
    M[j][0] = k1 / h;
    M[j][1] = k2 / h;
    M[j][2] = k3 / h;
    rhs[j] = phi[j] - phi_w;
    lo = B;
  }
  const double det =
      M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
      M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  if (!std::isfinite(det) || std::fabs(det) < 1e-300)
    return wall_derivative(phi_w, phi1, d1, phi2, d2, true);
  const double num =
      rhs[0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (rhs[1] * M[2][2] - M[1][2] * rhs[2]) +
      M[0][2] * (rhs[1] * M[2][1] - M[1][1] * rhs[2]);
  const double b = num / det;
  if (!std::isfinite(b)) return wall_derivative(phi_w, phi1, d1, phi2, d2, true);
  return b;
}

inline bool finite_flux(const s2::Flux& f) {
  return std::isfinite(f.mass) && std::isfinite(f.mx) && std::isfinite(f.my) &&
         std::isfinite(f.mz) && std::isfinite(f.energy);
}

inline void add(s2::Flux& a, const s2::Flux& b) {
  a.mass += b.mass;
  a.mx += b.mx;
  a.my += b.my;
  a.mz += b.mz;
  a.energy += b.energy;
}

}  // namespace s5::detail
