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
//
// The per-face arithmetic lives in s3_flux_kernel.hpp so the residual
// assembler can reuse it with precomputed primitive states. This file keeps
// the fully validating public entry points (parameter, face, state and finite
// checks) and produces bit-identical fluxes to the internal kernels.
#include "s3_euler.hpp"

#include <cmath>
#include <sstream>
#include <string>

#include "s3_flux_kernel.hpp"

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
  const int comp = detail::first_nonfinite_flux_component(f);
  if (comp >= 0)
    throw S3Error(S3ErrCode::InvalidParameter,
                  std::string("non-finite flux component=") +
                      std::to_string(comp) + " (" +
                      detail::flux_component_name(comp) + ") in " + where);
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

const char* recon_name(Reconstruction r) {
  switch (r) {
    case Reconstruction::FirstOrder: return "FirstOrder";
    case Reconstruction::Upwind4: return "Upwind4";
    case Reconstruction::MUSCL2: return "MUSCL2";
  }
  return "Unknown";
}

bool parse_recon(const std::string& text, Reconstruction& out) {
  if (text == "FirstOrder") { out = Reconstruction::FirstOrder; return true; }
  if (text == "Upwind4") { out = Reconstruction::Upwind4; return true; }
  if (text == "MUSCL2") { out = Reconstruction::MUSCL2; return true; }
  return false;
}

const char* limiter_name(Limiter l) {
  switch (l) {
    case Limiter::Unset: return "Unset";
    case Limiter::Venkatakrishnan: return "Venkatakrishnan";
    case Limiter::VenkatakrishnanEps: return "VenkatakrishnanEps";
  }
  return "Unknown";
}

bool parse_limiter(const std::string& text, Limiter& out) {
  if (text == "strict") { out = Limiter::Venkatakrishnan; return true; }
  if (text == "vk-eps") { out = Limiter::VenkatakrishnanEps; return true; }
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
  switch (params.recon) {
    case Reconstruction::FirstOrder:
    case Reconstruction::Upwind4:
      break;
    case Reconstruction::MUSCL2:
      if (params.limiter == Limiter::Unset)
        fail_params("MUSCL2 requires an explicit limiter (strict or vk-eps)");
      if (!std::isfinite(params.limiter_k) || !(params.limiter_k > 0.0))
        fail_params("limiter_k must be finite and positive");
      break;
    default:
      fail_params("unknown reconstruction enum value");
  }
  switch (params.limiter) {
    case Limiter::Unset:
    case Limiter::Venkatakrishnan:
    case Limiter::VenkatakrishnanEps:
      break;
    default:
      fail_params("unknown limiter enum value");
  }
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
  const s2::Flux f = detail::rusanov_flux_primitive(L, wL, R, wR, face, params);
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
  const s2::Flux f =
      detail::roe_flux_primitive(L, wL, R, wR, face, params, gas);
  check_finite_flux(f, "roe_flux");
  return f;
}

s2::Flux central_flux_s3(const s2::Conservative& L, const s2::Conservative& R,
                         const s2::FaceGeometry& face, const s2::IdealGas& gas,
                         s2::Diagnostics& diag) {
  check_face(face, diag);
  s2::Primitive wL;
  s2::Primitive wR;
  s2::conservative_to_primitive(L, gas, wL, diag);
  s2::conservative_to_primitive(R, gas, wR, diag);
  const s2::Flux f = detail::central_flux_primitive(L, wL, R, wR, face);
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
