// S3 explicit SSP-RK2 (Heun) time integration.
//
// Gottlieb & Shu (1998), Math. Comp. 67(221):73-85:
//   U1     = U^n + dt * L(U^n)
//   U^{n+1} = 1/2 U^n + 1/2 (U1 + dt * L(U1)),   L(U) = -R(U)/V
//
// The final step is clipped to t_final - t (variable last dt). Every stage is
// validated; an inadmissible state aborts the run and the previous assigned
// state is not replaced by a clipped/floor/abs value.
#include "s3_euler.hpp"

#include <cmath>
#include <string>
#include <vector>

#include "s3_assembly.hpp"

namespace s3 {
namespace {

bool any_invalid(const std::vector<s2::Conservative>& states,
                 const s2::IdealGas& gas, s2::Diagnostics& diag,
                 long long* first_cell, std::string* detail) {
  for (long long c = 0; c < static_cast<long long>(states.size()); ++c) {
    if (!s2::validate_conservative(states[static_cast<std::size_t>(c)], gas,
                                   diag, c)) {
      if (first_cell) *first_cell = c;
      if (detail) *detail = diag.first_detail;
      return true;
    }
  }
  return false;
}

}  // namespace

double ssprk2_scalar(double u0, double lambda, double t_final, long long steps) {
  if (!(steps > 0) || !std::isfinite(t_final) || !(t_final > 0.0))
    throw S3Error(S3ErrCode::InvalidParameter, "invalid scalar RK2 control");
  const double dt = t_final / static_cast<double>(steps);
  double u = u0;
  for (long long n = 0; n < steps; ++n) {
    const double u1 = u + dt * lambda * u;
    u = 0.5 * u + 0.5 * (u1 + dt * lambda * u1);
  }
  return u;
}

StepReport advance_ssprk2(std::vector<s2::Conservative>& states,
                          const s2::MeshView& view, const s2::IdealGas& gas,
                          const CellGeometry& geom, const BcPlan& bc,
                          FluxScheme scheme, const FluxParams& params,
                          const StepControl& control, s2::Diagnostics& diag) {
  validate_flux_params(params);
  validate_step_control(control);
  if (states.size() != static_cast<std::size_t>(view.n_cells) ||
      geom.volume.size() != static_cast<std::size_t>(view.n_cells) ||
      geom.inv_volume.size() != static_cast<std::size_t>(view.n_cells))
    throw S3Error(S3ErrCode::CountMismatch,
                  "state/volume count does not match mesh cell count",
                  "advance_ssprk2");

  StepReport rep;
  rep.dt_min = 0.0;
  rep.dt_max = 0.0;
  const long long n = view.n_cells;
  double t = 0.0;
  long long first_cell = -1;
  std::string detail;
  if (any_invalid(states, gas, diag, &first_cell, &detail)) {
    rep.aborted = true;
    rep.abort_step = 0;
    rep.abort_cell = first_cell;
    rep.abort_detail = detail;
    rep.final_time = 0.0;
    return rep;
  }

  // Geometry, boundary tables and reconstruction stencils are invariant over
  // the whole step sequence; build them once and reuse across stages. The
  // geometry-aware constructor additionally precomputes the MUSCL2 gradient
  // stencils; FirstOrder/Upwind4 arithmetic is unchanged.
  detail::ResidualAssembler assembler(view, bc, gas, geom);
  // Reused across steps: every component of u1/u2 is assigned before use, so
  // recycling the buffers is bitwise identical to allocating fresh ones.
  std::vector<s2::Conservative> u1(states.size());
  std::vector<s2::Conservative> u2(states.size());

  while (true) {
    double dt = control.fixed_dt > 0.0
                    ? control.fixed_dt
                    : assembler.stable_dt(states, geom, control.cfl, diag);
    bool clipped = false;
    if (t + dt >= control.t_final) {
      dt = control.t_final - t;
      clipped = true;
      rep.last_step_adjusted = true;
    }
    if (!std::isfinite(dt) || !(dt > 0.0)) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = "non-positive/non-finite step size";
      break;
    }
    rep.last_dt = dt;
    if (rep.steps == 0 || dt < rep.dt_min) rep.dt_min = dt;
    if (dt > rep.dt_max) rep.dt_max = dt;

    // The assembler owns one residual buffer that stays valid until the next
    // assemble() call; both stages consume it before that call, so a reference
    // replaces the per-stage vector copy.
    const std::vector<s2::Flux>* r0 = nullptr;
    try {
      r0 = &assembler.assemble(states, scheme, params, diag,
                               /*states_valid=*/true);
    } catch (const std::exception& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_cell = diag.first_cell;
      rep.abort_detail = e.what();
      break;
    }

    for (long long c = 0; c < n; ++c) {
      const std::size_t i = static_cast<std::size_t>(c);
      const double lv = -geom.inv_volume[i];
      const s2::Flux& f = (*r0)[i];
      u1[i].rho = states[i].rho + dt * lv * f.mass;
      u1[i].rho_u = states[i].rho_u + dt * lv * f.mx;
      u1[i].rho_v = states[i].rho_v + dt * lv * f.my;
      u1[i].rho_w = states[i].rho_w + dt * lv * f.mz;
      u1[i].rho_E = states[i].rho_E + dt * lv * f.energy;
    }
    if (any_invalid(u1, gas, diag, &first_cell, &detail)) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_cell = first_cell;
      rep.abort_detail = "stage 1: " + detail;
      break;
    }

    const std::vector<s2::Flux>* r1 = nullptr;
    try {
      r1 = &assembler.assemble(u1, scheme, params, diag,
                               /*states_valid=*/true);
    } catch (const std::exception& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_cell = diag.first_cell;
      rep.abort_detail = "stage 2 residual: " + std::string(e.what());
      break;
    }

    for (long long c = 0; c < n; ++c) {
      const std::size_t i = static_cast<std::size_t>(c);
      const double lv = -geom.inv_volume[i];
      const s2::Flux& f = (*r1)[i];
      u2[i].rho = 0.5 * states[i].rho + 0.5 * (u1[i].rho + dt * lv * f.mass);
      u2[i].rho_u =
          0.5 * states[i].rho_u + 0.5 * (u1[i].rho_u + dt * lv * f.mx);
      u2[i].rho_v =
          0.5 * states[i].rho_v + 0.5 * (u1[i].rho_v + dt * lv * f.my);
      u2[i].rho_w =
          0.5 * states[i].rho_w + 0.5 * (u1[i].rho_w + dt * lv * f.mz);
      u2[i].rho_E =
          0.5 * states[i].rho_E + 0.5 * (u1[i].rho_E + dt * lv * f.energy);
    }
    if (any_invalid(u2, gas, diag, &first_cell, &detail)) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_cell = first_cell;
      rep.abort_detail = "stage 2: " + detail;
      break;
    }

    states.swap(u2);
    ++rep.steps;
    t += dt;
    if (clipped) t = control.t_final;
    if (t >= control.t_final) break;
    if (rep.steps >= control.max_steps) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = "max_steps exceeded";
      break;
    }
  }
  rep.final_time = t;
  return rep;
}

}  // namespace s3
