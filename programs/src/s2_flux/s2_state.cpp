// S2 state/EOS implementation. See docs/s2_design.md §2-§3.
//
// Ideal gas (Blazek 026, §2.4.1, PDF p. 41):
//   p = rho R T
//   p = (gamma - 1) (rho E - 0.5 rho (u^2 + v^2 + w^2))
//   T = p / (rho R),  a = sqrt(gamma p / rho)
//
// The functions below validate before writing output. Invalid input is never
// clipped or replaced by a floor; it raises S2Error and increments Diagnostics.
#include "s2_state.hpp"

#include <cmath>
#include <sstream>

namespace s2 {
namespace {

std::string fmt_component(int c) {
  switch (c) {
    case 0: return "rho";
    case 1: return "rho_u";
    case 2: return "rho_v";
    case 3: return "rho_w";
    case 4: return "rho_E";
    default: return "component";
  }
}

[[noreturn]] void fail(Diagnostics& diag, ErrCode code, long long cell,
                       long long face, int component, const std::string& detail) {
  diag.record(code, cell, face, component, detail);
  std::ostringstream ctx;
  if (cell >= 0) ctx << "cell=" << cell;
  if (face >= 0) ctx << (ctx.tellp() > 0 ? " " : "") << "face=" << face;
  if (component >= 0)
    ctx << (ctx.tellp() > 0 ? " " : "") << "component=" << component;
  if (ctx.tellp() == 0) ctx << "state";
  throw S2Error(code, detail, ctx.str());
}

void check_gas(const IdealGas& gas, Diagnostics& diag) {
  std::string why;
  if (!valid_gas(gas, &why)) fail(diag, ErrCode::InvalidGas, -1, -1, -1, why);
}

void check_finite(double value, Diagnostics& diag, int component,
                  const char* what) {
  if (!std::isfinite(value))
    fail(diag, ErrCode::NonFiniteState, -1, -1, component,
         std::string("non-finite ") + what);
}

}  // namespace

const char* err_name(ErrCode c) {
  switch (c) {
    case ErrCode::InvalidGas: return "InvalidGas";
    case ErrCode::NonFiniteState: return "NonFiniteState";
    case ErrCode::NonPositiveDensity: return "NonPositiveDensity";
    case ErrCode::NonPositivePressure: return "NonPositivePressure";
    case ErrCode::FaceGeometry: return "FaceGeometry";
    case ErrCode::NonManifoldFace: return "NonManifoldFace";
    case ErrCode::IndexOutOfRange: return "IndexOutOfRange";
    case ErrCode::CountMismatch: return "CountMismatch";
  }
  return "Unknown";
}

void Diagnostics::reset() { *this = Diagnostics{}; }

void Diagnostics::record(ErrCode code, long long cell, long long face,
                         int component, const std::string& detail) {
  switch (code) {
    case ErrCode::InvalidGas: ++invalid_gas; break;
    case ErrCode::NonFiniteState: ++nonfinite; break;
    case ErrCode::NonPositiveDensity: ++nonpositive_density; break;
    case ErrCode::NonPositivePressure: ++nonpositive_pressure; break;
    case ErrCode::FaceGeometry:
    case ErrCode::NonManifoldFace:
    case ErrCode::IndexOutOfRange:
    case ErrCode::CountMismatch: ++bad_face_geometry; break;
  }
  if (!has_error) {
    has_error = true;
    first_code = code;
    first_cell = cell;
    first_face = face;
    first_component = component;
    first_detail = detail;
  }
}

bool valid_gas(const IdealGas& gas, std::string* why) {
  auto reject = [&](const std::string& msg) {
    if (why) *why = msg;
    return false;
  };
  if (!std::isfinite(gas.gamma) || !std::isfinite(gas.R))
    return reject("gas gamma/R must be finite");
  if (!(gas.gamma > 1.0)) return reject("gas gamma must be > 1");
  if (!(gas.R > 0.0)) return reject("gas R must be > 0");
  if (why) why->clear();
  return true;
}

void primitive_to_conservative(const Primitive& w, const IdealGas& gas,
                               Conservative& out, Diagnostics& diag) {
  check_gas(gas, diag);
  check_finite(w.rho, diag, 0, "density");
  check_finite(w.u, diag, 1, "u velocity");
  check_finite(w.v, diag, 2, "v velocity");
  check_finite(w.w, diag, 3, "w velocity");
  check_finite(w.p, diag, 4, "pressure");
  if (!(w.rho > 0.0))
    fail(diag, ErrCode::NonPositiveDensity, -1, -1, 0,
         "primitive density must be positive");
  if (!(w.p > 0.0))
    fail(diag, ErrCode::NonPositivePressure, -1, -1, 4,
         "primitive pressure must be positive");

  const double kinetic =
      0.5 * (w.u * w.u + w.v * w.v + w.w * w.w);
  const double e = w.p / ((gas.gamma - 1.0) * w.rho) + kinetic;
  Conservative u{};
  u.rho = w.rho;
  u.rho_u = w.rho * w.u;
  u.rho_v = w.rho * w.v;
  u.rho_w = w.rho * w.w;
  u.rho_E = w.rho * e;
  if (!std::isfinite(u.rho_E))
    fail(diag, ErrCode::NonFiniteState, -1, -1, 4,
         "conservative total energy is non-finite");
  out = u;
}

bool validate_conservative(const Conservative& u, const IdealGas& gas,
                           Diagnostics& diag, long long cell) {
  if (!valid_gas(gas)) {
    diag.record(ErrCode::InvalidGas, cell, -1, -1,
                "gas gamma/R invalid in cell validation");
    return false;
  }
  const double comps[5] = {u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_E};
  for (int i = 0; i < 5; ++i) {
    if (!std::isfinite(comps[i])) {
      diag.record(ErrCode::NonFiniteState, cell, -1, i,
                  "non-finite " + fmt_component(i));
      return false;
    }
  }
  if (!(u.rho > 0.0)) {
    diag.record(ErrCode::NonPositiveDensity, cell, -1, 0,
                "conservative density must be positive");
    return false;
  }
  const double vel[3] = {u.rho_u / u.rho, u.rho_v / u.rho, u.rho_w / u.rho};
  for (int i = 0; i < 3; ++i) {
    if (!std::isfinite(vel[i])) {
      diag.record(ErrCode::NonFiniteState, cell, -1, i + 1,
                  "non-finite velocity after division");
      return false;
    }
  }
  const double kinetic =
      0.5 * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
  const double p = (gas.gamma - 1.0) * (u.rho_E - u.rho * kinetic);
  if (!std::isfinite(p)) {
    diag.record(ErrCode::NonFiniteState, cell, -1, 4,
                "non-finite pressure");
    return false;
  }
  if (!(p > 0.0)) {
    diag.record(ErrCode::NonPositivePressure, cell, -1, 4,
                "conservative pressure must be positive");
    return false;
  }
  return true;
}

void conservative_to_primitive(const Conservative& u, const IdealGas& gas,
                               Primitive& out, Diagnostics& diag) {
  check_gas(gas, diag);
  const double comps[5] = {u.rho, u.rho_u, u.rho_v, u.rho_w, u.rho_E};
  for (int i = 0; i < 5; ++i)
    check_finite(comps[i], diag, i, fmt_component(i).c_str());
  if (!(u.rho > 0.0))
    fail(diag, ErrCode::NonPositiveDensity, -1, -1, 0,
         "conservative density must be positive");

  const double vel[3] = {u.rho_u / u.rho, u.rho_v / u.rho, u.rho_w / u.rho};
  for (int i = 0; i < 3; ++i)
    check_finite(vel[i], diag, i + 1, "velocity after division");
  const double kinetic =
      0.5 * (vel[0] * vel[0] + vel[1] * vel[1] + vel[2] * vel[2]);
  const double p = (gas.gamma - 1.0) * (u.rho_E - u.rho * kinetic);
  check_finite(p, diag, 4, "pressure");
  if (!(p > 0.0))
    fail(diag, ErrCode::NonPositivePressure, -1, -1, 4,
         "conservative pressure must be positive");

  Primitive w{};
  w.rho = u.rho;
  w.u = vel[0];
  w.v = vel[1];
  w.w = vel[2];
  w.p = p;
  w.T = p / (u.rho * gas.R);
  w.a = std::sqrt(gas.gamma * p / u.rho);
  if (!std::isfinite(w.T) || !std::isfinite(w.a))
    fail(diag, ErrCode::NonFiniteState, -1, -1, 4,
         "temperature or sound speed is non-finite");
  out = w;
}

}  // namespace s2
