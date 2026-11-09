#pragma once
// S2 conservative/primitive state and calorically perfect ideal-gas EOS.
//
// Contract: docs/s2_design.md. All checks are explicit; failures are located
// S2Error values and are recorded in Diagnostics. No value is clipped, floored
// or silently repaired. Numerical criteria are proposed, not approved.
#include <stdexcept>
#include <string>

namespace s2 {

enum class ErrCode {
  InvalidGas,
  NonFiniteState,
  NonPositiveDensity,
  NonPositivePressure,
  FaceGeometry,
  NonManifoldFace,
  IndexOutOfRange,
  CountMismatch,
};

const char* err_name(ErrCode c);

struct S2Error : std::runtime_error {
  ErrCode code;
  std::string context;  // located detail (cell/face/component)
  std::string cause;    // optional preserved detail

  S2Error(ErrCode c, std::string msg, std::string ctx = "", std::string why = "")
      : std::runtime_error(std::move(msg)),
        code(c),
        context(std::move(ctx)),
        cause(std::move(why)) {}
};

// Calorically perfect ideal gas with constant specific heats. Defaults are
// dry-air examples only; callers must supply gas data explicitly.
struct IdealGas {
  double gamma = 1.4;  // cp/cv, must be finite and > 1
  double R = 287.05;   // specific gas constant J/(kg K), finite and > 0
};

bool valid_gas(const IdealGas& gas, std::string* why = nullptr);

struct Conservative {
  double rho = 0.0;
  double rho_u = 0.0;
  double rho_v = 0.0;
  double rho_w = 0.0;
  double rho_E = 0.0;  // total energy per volume, not internal energy
};

struct Primitive {
  double rho = 0.0;
  double u = 0.0;
  double v = 0.0;
  double w = 0.0;
  double p = 0.0;
  double T = 0.0;  // temperature diagnostic
  double a = 0.0;  // sound speed diagnostic
};

struct Diagnostics {
  long long invalid_gas = 0;
  long long nonfinite = 0;
  long long nonpositive_density = 0;
  long long nonpositive_pressure = 0;
  long long bad_face_geometry = 0;

  bool has_error = false;
  ErrCode first_code = ErrCode::NonFiniteState;
  long long first_cell = -1;
  long long first_face = -1;
  int first_component = -1;
  std::string first_detail;

  long long cells_checked = 0;
  long long faces_checked = 0;
  long long interior_faces = 0;
  long long boundary_faces = 0;

  void reset();
  bool ok() const { return !has_error; }
  long long total_errors() const {
    return invalid_gas + nonfinite + nonpositive_density + nonpositive_pressure +
           bad_face_geometry;
  }
  void record(ErrCode code, long long cell, long long face, int component,
              const std::string& detail);
};

// Convert with validation. Throws S2Error and records the failure in `diag`.
// On failure the output is not populated with a repaired state.
void primitive_to_conservative(const Primitive& w, const IdealGas& gas,
                               Conservative& out, Diagnostics& diag);

void conservative_to_primitive(const Conservative& u, const IdealGas& gas,
                               Primitive& out, Diagnostics& diag);

// Non-throwing per-cell validation used by batch residual assembly. Returns
// false and records the first/counted failure; never modifies the state.
bool validate_conservative(const Conservative& u, const IdealGas& gas,
                           Diagnostics& diag, long long cell = -1);

}  // namespace s2
