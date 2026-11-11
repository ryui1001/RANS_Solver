#pragma once
// Internal, non-validating S3 flux kernels.
//
// These are used by the residual assembler after it has validated the mesh and
// the cell states once per call and precomputed the primitive state of every
// cell. They are deliberately NOT part of the S3 public contract: the public
// rusanov_flux/roe_flux/central_flux_s3 functions keep full per-call
// validation. The arithmetic is identical to the validated path, so results
// are bit-for-bit unchanged.
#include <cmath>
#include <sstream>

#include "s3_euler.hpp"

namespace s3::detail {

inline s2::Flux average(const s2::Flux& a, const s2::Flux& b) {
  s2::Flux f;
  f.mass = 0.5 * (a.mass + b.mass);
  f.mx = 0.5 * (a.mx + b.mx);
  f.my = 0.5 * (a.my + b.my);
  f.mz = 0.5 * (a.mz + b.mz);
  f.energy = 0.5 * (a.energy + b.energy);
  return f;
}

// Area-scaled physical flux from an already-computed primitive state. Same
// expression order as s2::physical_flux.
inline s2::Flux physical_flux_primitive(const s2::Conservative& u,
                                        const s2::Primitive& w,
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

inline bool finite_flux(const s2::Flux& f) {
  return std::isfinite(f.mass) && std::isfinite(f.mx) &&
         std::isfinite(f.my) && std::isfinite(f.mz) &&
         std::isfinite(f.energy);
}

// Component 0..4 (mass, mx, my, mz, energy), or -1 when all are finite. Used
// only to locate the failing component in an error message.
inline int first_nonfinite_flux_component(const s2::Flux& f) {
  if (!std::isfinite(f.mass)) return 0;
  if (!std::isfinite(f.mx)) return 1;
  if (!std::isfinite(f.my)) return 2;
  if (!std::isfinite(f.mz)) return 3;
  if (!std::isfinite(f.energy)) return 4;
  return -1;
}

inline const char* flux_component_name(int comp) {
  switch (comp) {
    case 0: return "mass";
    case 1: return "mx";
    case 2: return "my";
    case 3: return "mz";
    case 4: return "energy";
  }
  return "unknown";
}

// Same arithmetic as s2::conservative_to_primitive without the per-call checks.
// Callers must have validated the state and gas first.
inline s2::Primitive to_primitive_unchecked(const s2::Conservative& u,
                                            const s2::IdealGas& gas) {
  s2::Primitive w;
  w.rho = u.rho;
  w.u = u.rho_u / u.rho;
  w.v = u.rho_v / u.rho;
  w.w = u.rho_w / u.rho;
  const double kinetic = 0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  w.p = (gas.gamma - 1.0) * (u.rho_E - u.rho * kinetic);
  w.T = w.p / (u.rho * gas.R);
  w.a = std::sqrt(gas.gamma * w.p / u.rho);
  return w;
}

// Same arithmetic as s2::primitive_to_conservative without the checks.
inline s2::Conservative to_conservative_unchecked(const s2::Primitive& w,
                                                  const s2::IdealGas& gas) {
  const double kinetic = 0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  const double e = w.p / ((gas.gamma - 1.0) * w.rho) + kinetic;
  s2::Conservative u;
  u.rho = w.rho;
  u.rho_u = w.rho * w.u;
  u.rho_v = w.rho * w.v;
  u.rho_w = w.rho * w.w;
  u.rho_E = w.rho * e;
  return u;
}

// Harten entropy correction (same as the validated path).
inline double phi(double lambda, bool apply, double coeff, double a_t) {
  if (apply && coeff > 0.0) {
    const double delta = coeff * a_t;
    if (delta > 0.0 && std::fabs(lambda) < delta)
      return (lambda * lambda + delta * delta) / (2.0 * delta);
  }
  return std::fabs(lambda);
}

inline s2::Flux rusanov_flux_primitive(
    const s2::Conservative& L, const s2::Primitive& wL,
    const s2::Conservative& R, const s2::Primitive& wR,
    const s2::FaceGeometry& face, const RusanovParams& params) {
  const double n0 = face.s[0] / face.area;
  const double n1 = face.s[1] / face.area;
  const double n2 = face.s[2] / face.area;
  const double unL = wL.u * n0 + wL.v * n1 + wL.w * n2;
  const double unR = wR.u * n0 + wR.v * n1 + wR.w * n2;
  const double wave = params.speed_safety *
                      std::fmax(std::fabs(unL) + wL.a, std::fabs(unR) + wR.a);
  if (!std::isfinite(wave) || !(wave >= 0.0))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "non-finite Rusanov wave-speed estimate");

  const s2::Flux fL = physical_flux_primitive(L, wL, face.s);
  const s2::Flux fR = physical_flux_primitive(R, wR, face.s);
  s2::Flux f = average(fL, fR);
  const double scale = 0.5 * face.area * wave;
  f.mass -= scale * (R.rho - L.rho);
  f.mx -= scale * (R.rho_u - L.rho_u);
  f.my -= scale * (R.rho_v - L.rho_v);
  f.mz -= scale * (R.rho_w - L.rho_w);
  f.energy -= scale * (R.rho_E - L.rho_E);
  return f;
}

inline s2::Flux roe_flux_primitive(const s2::Conservative& L,
                                   const s2::Primitive& wL,
                                   const s2::Conservative& R,
                                   const s2::Primitive& wR,
                                   const s2::FaceGeometry& face,
                                   const RoeParams& params,
                                   const s2::IdealGas& gas) {
  const double n[3] = {face.s[0] / face.area, face.s[1] / face.area,
                       face.s[2] / face.area};
  const double sl = std::sqrt(wL.rho);
  const double sr = std::sqrt(wR.rho);
  const double sum = sl + sr;
  if (!(sum > 0.0) || !std::isfinite(sum))
    throw S3Error(S3ErrCode::NonPositiveRoeSound,
                  "Roe density average is invalid");
  const double rho_t = sl * sr;
  const double u_t = (sl * wL.u + sr * wR.u) / sum;
  const double v_t = (sl * wL.v + sr * wR.v) / sum;
  const double w_t = (sl * wL.w + sr * wR.w) / sum;
  const double HL = (L.rho_E + wL.p) / wL.rho;
  const double HR = (R.rho_E + wR.p) / wR.rho;
  const double H_t = (sl * HL + sr * HR) / sum;
  const double a2 = (gas.gamma - 1.0) *
                    (H_t - 0.5 * (u_t * u_t + v_t * v_t + w_t * w_t));
  if (!std::isfinite(a2) || !(a2 > 0.0)) {
    std::ostringstream os;
    os << "non-positive Roe-averaged sound speed squared a2=" << a2;
    throw S3Error(S3ErrCode::NonPositiveRoeSound, os.str(),
                  "face=" + std::to_string(face.owner));
  }
  const double a_t = std::sqrt(a2);
  const double un_t = u_t * n[0] + v_t * n[1] + w_t * n[2];

  const double dp = wR.p - wL.p;
  const double drho = wR.rho - wL.rho;
  const double dun = (wR.u - wL.u) * n[0] + (wR.v - wL.v) * n[1] +
                     (wR.w - wL.w) * n[2];

  double t1[3];
  if (std::fabs(n[2]) < 0.9) {
    t1[0] = n[1];
    t1[1] = -n[0];
    t1[2] = 0.0;
  } else {
    t1[0] = 0.0;
    t1[1] = n[2];
    t1[2] = -n[1];
  }
  const double t1n = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
  if (!(t1n > 0.0) || !std::isfinite(t1n))
    throw S3Error(S3ErrCode::InvalidParameter, "degenerate Roe tangent");
  for (int i = 0; i < 3; ++i) t1[i] /= t1n;
  const double t2[3] = {n[1] * t1[2] - n[2] * t1[1],
                        n[2] * t1[0] - n[0] * t1[2],
                        n[0] * t1[1] - n[1] * t1[0]};
  const double du[3] = {wR.u - wL.u, wR.v - wL.v, wR.w - wL.w};
  const double dut1 = du[0] * t1[0] + du[1] * t1[1] + du[2] * t1[2];
  const double dut2 = du[0] * t2[0] + du[1] * t2[1] + du[2] * t2[2];

  const double alpha1 = (dp - rho_t * a_t * dun) / (2.0 * a2);
  const double alpha2 = drho - dp / a2;
  const double alpha3 = rho_t * dut1;
  const double alpha4 = rho_t * dut2;
  const double alpha5 = (dp + rho_t * a_t * dun) / (2.0 * a2);

  const double lam1 = un_t - a_t;
  const double lam2 = un_t;
  const double lam5 = un_t + a_t;
  const bool all_eigen = !params.fix_acoustic_only;
  const double phi1 = phi(lam1, true, params.entropy_fix_coeff, a_t);
  const double phi2 = phi(lam2, all_eigen, params.entropy_fix_coeff, a_t);
  const double phi5 = phi(lam5, true, params.entropy_fix_coeff, a_t);

  const double kinetic = 0.5 * (u_t * u_t + v_t * v_t + w_t * w_t);
  const double ut1 = u_t * t1[0] + v_t * t1[1] + w_t * t1[2];
  const double ut2 = u_t * t2[0] + v_t * t2[1] + w_t * t2[2];

  const double r1[5] = {1.0, u_t - a_t * n[0], v_t - a_t * n[1],
                        w_t - a_t * n[2], H_t - un_t * a_t};
  const double r2[5] = {1.0, u_t, v_t, w_t, kinetic};
  const double r3[5] = {0.0, t1[0], t1[1], t1[2], ut1};
  const double r4[5] = {0.0, t2[0], t2[1], t2[2], ut2};
  const double r5[5] = {1.0, u_t + a_t * n[0], v_t + a_t * n[1],
                        w_t + a_t * n[2], H_t + un_t * a_t};

  const double alpha[5] = {alpha1, alpha2, alpha3, alpha4, alpha5};
  const double ph[5] = {phi1, phi2, phi2, phi2, phi5};
  const double* rv[5] = {r1, r2, r3, r4, r5};
  double diss[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int k = 0; k < 5; ++k) {
    const double c = alpha[k] * ph[k];
    for (int j = 0; j < 5; ++j) diss[j] += c * rv[k][j];
  }

  const s2::Flux fL = physical_flux_primitive(L, wL, face.s);
  const s2::Flux fR = physical_flux_primitive(R, wR, face.s);
  s2::Flux f = average(fL, fR);
  const double scale = 0.5 * face.area;
  f.mass -= scale * diss[0];
  f.mx -= scale * diss[1];
  f.my -= scale * diss[2];
  f.mz -= scale * diss[3];
  f.energy -= scale * diss[4];
  return f;
}

inline s2::Flux central_flux_primitive(const s2::Conservative& L,
                                       const s2::Primitive& wL,
                                       const s2::Conservative& R,
                                       const s2::Primitive& wR,
                                       const s2::FaceGeometry& face) {
  const s2::Flux fL = physical_flux_primitive(L, wL, face.s);
  const s2::Flux fR = physical_flux_primitive(R, wR, face.s);
  return average(fL, fR);
}

}  // namespace s3::detail
