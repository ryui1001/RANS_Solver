// S3 flux kernels.
//
// Rusanov (local Lax-Friedrichs), Toro & Tokareva (2024) Eqs. (25)-(27):
//   F = 1/2 (F_L + F_R) - 1/2 area * s_hat * (U_R - U_L)
//   s_hat = sigma * max(|u_n,L| + a_L, |u_n,R| + a_R),  sigma = speed_safety >= 1
//
// Roe, Lee (2017) Eq. (9.129), with Roe averages and the acoustic-only Harten
// entropy correction (Blazek 026 Eq. (4.92)):
//   F = 1/2 (F_L + F_R) - 1/2 area * sum_k alpha_k phi(lambda_k) r_k
//
// Central is the diagnostic baseline 1/2 (F_L + F_R) only. It carries no
// validation claim beyond the exact algebra it implements.
#include "s3_euler.hpp"

#include <cmath>
#include <sstream>
#include <string>

namespace s3 {
namespace {

[[noreturn]] void fail_params(const std::string& detail) {
  throw S3Error(S3ErrCode::InvalidParameter, detail, "flux params");
}

void check_face(const s2::FaceGeometry& face, s2::Diagnostics& diag) {
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(face.s[i])) {
      diag.record(s2::ErrCode::FaceGeometry, -1, face.owner, i,
                  "non-finite face area vector");
      throw s2::S2Error(s2::ErrCode::FaceGeometry,
                        "non-finite face area vector",
                        "face=" + std::to_string(face.owner));
    }
  }
  if (!std::isfinite(face.area) || !(face.area > 0.0)) {
    diag.record(s2::ErrCode::FaceGeometry, -1, face.owner, -1,
                "face area must be positive and finite");
    throw s2::S2Error(s2::ErrCode::FaceGeometry,
                      "face area must be positive and finite",
                      "face=" + std::to_string(face.owner));
  }
}

void check_finite_flux(const s2::Flux& f, const char* where) {
  const double v[5] = {f.mass, f.mx, f.my, f.mz, f.energy};
  for (int i = 0; i < 5; ++i)
    if (!std::isfinite(v[i])) {
      std::ostringstream os;
      os << "non-finite flux component " << i << " in " << where;
      throw S3Error(S3ErrCode::InvalidParameter, os.str());
    }
}

s2::Flux average(const s2::Flux& a, const s2::Flux& b) {
  s2::Flux f;
  f.mass = 0.5 * (a.mass + b.mass);
  f.mx = 0.5 * (a.mx + b.mx);
  f.my = 0.5 * (a.my + b.my);
  f.mz = 0.5 * (a.mz + b.mz);
  f.energy = 0.5 * (a.energy + b.energy);
  return f;
}

s2::Flux add(const s2::Flux& a, const s2::Flux& b, double fa, double fb) {
  s2::Flux f;
  f.mass = fa * a.mass + fb * b.mass;
  f.mx = fa * a.mx + fb * b.mx;
  f.my = fa * a.my + fb * b.my;
  f.mz = fa * a.mz + fb * b.mz;
  f.energy = fa * a.energy + fb * b.energy;
  return f;
}

void subtract_inplace(s2::Flux& a, const s2::Flux& b, double scale) {
  a.mass -= scale * b.mass;
  a.mx -= scale * b.mx;
  a.my -= scale * b.my;
  a.mz -= scale * b.mz;
  a.energy -= scale * b.energy;
}

// Harten entropy correction phi(lambda). When entropy_fix_coeff == 0 the
// correction is the plain absolute value (no hidden floor).
double phi(double lambda, bool apply, double coeff, double a_t) {
  // Harten correction, delta = entropy_fix_coeff * Roe-averaged sound speed
  // (plan 6.2, Blazek Eq. (4.92)). coeff == 0 gives the plain absolute value.
  if (apply && coeff > 0.0) {
    const double delta = coeff * a_t;
    if (delta > 0.0 && std::fabs(lambda) < delta)
      return (lambda * lambda + delta * delta) / (2.0 * delta);
  }
  return std::fabs(lambda);
}

}  // namespace

const char* scheme_name(FluxScheme s) {
  switch (s) {
    case FluxScheme::Rusanov: return "Rusanov";
    case FluxScheme::Roe: return "Roe";
    case FluxScheme::Central: return "Central";
  }
  return "Unknown";
}

bool parse_scheme(const std::string& text, FluxScheme& out) {
  if (text == "Rusanov") { out = FluxScheme::Rusanov; return true; }
  if (text == "Roe") { out = FluxScheme::Roe; return true; }
  if (text == "Central") { out = FluxScheme::Central; return true; }
  return false;
}

const char* s3_err_name(S3ErrCode c) {
  switch (c) {
    case S3ErrCode::InvalidParameter: return "InvalidParameter";
    case S3ErrCode::UnsupportedBc: return "UnsupportedBc";
    case S3ErrCode::PeriodicPairMismatch: return "PeriodicPairMismatch";
    case S3ErrCode::NonPositiveRoeSound: return "NonPositiveRoeSound";
    case S3ErrCode::VolumeMismatch: return "VolumeMismatch";
    case S3ErrCode::StepAbort: return "StepAbort";
    case S3ErrCode::InvalidCase: return "InvalidCase";
    case S3ErrCode::InvalidMesh: return "InvalidMesh";
    case S3ErrCode::CountMismatch: return "CountMismatch";
  }
  return "Unknown";
}

void validate_flux_params(const FluxParams& params) {
  const RoeParams& r = params.roe;
  if (!std::isfinite(r.entropy_fix_coeff) || r.entropy_fix_coeff < 0.0)
    fail_params("Roe entropy_fix_coeff must be finite and >= 0");
  const RusanovParams& u = params.rusanov;
  if (!std::isfinite(u.speed_safety) || !(u.speed_safety >= 1.0))
    fail_params("Rusanov speed_safety must be finite and >= 1");
}

void validate_step_control(const StepControl& control) {
  if (!std::isfinite(control.cfl) || !(control.cfl > 0.0))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "CFL must be positive and finite", "step control");
  if (!std::isfinite(control.t_final) || !(control.t_final > 0.0))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "t_final must be positive and finite", "step control");
  if (!(control.max_steps > 0))
    throw S3Error(S3ErrCode::InvalidParameter,
                  "max_steps must be positive", "step control");
  if (!std::isfinite(control.fixed_dt) || control.fixed_dt < 0.0)
    throw S3Error(S3ErrCode::InvalidParameter,
                  "fixed_dt must be finite and non-negative", "step control");
}

s2::Flux rusanov_flux(const s2::Conservative& L, const s2::Conservative& R,
                      const s2::FaceGeometry& face, const s2::IdealGas& gas,
                      const RusanovParams& params, s2::Diagnostics& diag) {
  validate_flux_params(FluxParams{RoeParams{}, params});
  check_face(face, diag);
  s2::Primitive wL;
  s2::Primitive wR;
  s2::conservative_to_primitive(L, gas, wL, diag);
  s2::conservative_to_primitive(R, gas, wR, diag);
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

  const s2::Flux fL = s2::physical_flux(L, face.s, gas, diag);
  const s2::Flux fR = s2::physical_flux(R, face.s, gas, diag);
  s2::Flux f = average(fL, fR);
  const double scale = 0.5 * face.area * wave;
  f.mass -= scale * (R.rho - L.rho);
  f.mx -= scale * (R.rho_u - L.rho_u);
  f.my -= scale * (R.rho_v - L.rho_v);
  f.mz -= scale * (R.rho_w - L.rho_w);
  f.energy -= scale * (R.rho_E - L.rho_E);
  check_finite_flux(f, "rusanov_flux");
  return f;
}

s2::Flux roe_flux(const s2::Conservative& L, const s2::Conservative& R,
                  const s2::FaceGeometry& face, const s2::IdealGas& gas,
                  const RoeParams& params, s2::Diagnostics& diag) {
  validate_flux_params(FluxParams{params, RusanovParams{}});
  check_face(face, diag);
  s2::Primitive wL;
  s2::Primitive wR;
  s2::conservative_to_primitive(L, gas, wL, diag);
  s2::conservative_to_primitive(R, gas, wR, diag);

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

  // Deterministic orthonormal tangents from n.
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
  const bool all_eigen = !params.fix_acoustic_only;  // plan 6.2 alternative
  const double phi1 = phi(lam1, true, params.entropy_fix_coeff, a_t);
  const double phi2 = phi(lam2, all_eigen, params.entropy_fix_coeff, a_t);
  const double phi5 = phi(lam5, true, params.entropy_fix_coeff, a_t);

  const double kinetic = 0.5 * (u_t * u_t + v_t * v_t + w_t * w_t);
  const double ut1 = u_t * t1[0] + v_t * t1[1] + w_t * t1[2];
  const double ut2 = u_t * t2[0] + v_t * t2[1] + w_t * t2[2];

  // Right eigenvectors.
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

  const s2::Flux fL = s2::physical_flux(L, face.s, gas, diag);
  const s2::Flux fR = s2::physical_flux(R, face.s, gas, diag);
  s2::Flux f = average(fL, fR);
  const double scale = 0.5 * face.area;
  f.mass -= scale * diss[0];
  f.mx -= scale * diss[1];
  f.my -= scale * diss[2];
  f.mz -= scale * diss[3];
  f.energy -= scale * diss[4];
  check_finite_flux(f, "roe_flux");
  return f;
}

s2::Flux central_flux_s3(const s2::Conservative& L, const s2::Conservative& R,
                         const s2::FaceGeometry& face, const s2::IdealGas& gas,
                         s2::Diagnostics& diag) {
  check_face(face, diag);
  const s2::Flux fL = s2::physical_flux(L, face.s, gas, diag);
  const s2::Flux fR = s2::physical_flux(R, face.s, gas, diag);
  s2::Flux f = average(fL, fR);
  check_finite_flux(f, "central_flux_s3");
  return f;
}

s2::Flux numerical_flux(FluxScheme scheme, const s2::Conservative& L,
                        const s2::Conservative& R,
                        const s2::FaceGeometry& face, const s2::IdealGas& gas,
                        const FluxParams& params, s2::Diagnostics& diag) {
  switch (scheme) {
    case FluxScheme::Rusanov:
      return rusanov_flux(L, R, face, gas, params.rusanov, diag);
    case FluxScheme::Roe:
      return roe_flux(L, R, face, gas, params.roe, diag);
    case FluxScheme::Central:
      return central_flux_s3(L, R, face, gas, diag);
  }
  throw S3Error(S3ErrCode::InvalidParameter, "unknown flux scheme");
}

}  // namespace s3
