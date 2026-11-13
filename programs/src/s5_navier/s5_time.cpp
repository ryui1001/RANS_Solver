// S5 explicit SSP-RK2 integrator with acoustic + diffusion step limits and
// boundary-flux accounting. No clipping: an inadmissible intermediate state
// aborts the step and leaves `states` unchanged.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

#include "s5_kernel.hpp"
#include "s5_navier.hpp"

namespace s5 {
namespace {

void fail(ErrCode code, const std::string& msg, const std::string& ctx = "") {
  throw S5Error(code, msg, ctx);
}

}  // namespace

StepReport advance(std::vector<s2::Conservative>& states, Operator& op,
                   const StepControl& control, s2::Diagnostics& diag) {
  const Mesh& mesh = op.mesh();
  if (states.size() != static_cast<std::size_t>(mesh.n_cells))
    fail(ErrCode::CountMismatch, "state count mismatch", "advance");
  if (!(control.cfl > 0.0) || !std::isfinite(control.cfl))
    fail(ErrCode::InvalidParameter, "cfl must be positive", "advance");
  if (control.max_steps <= 0)
    fail(ErrCode::InvalidParameter, "max_steps must be positive", "advance");
  if (control.fixed_dt < 0.0 || !std::isfinite(control.fixed_dt))
    fail(ErrCode::InvalidParameter, "fixed_dt must be non-negative", "advance");
  if (control.t_final < 0.0 || !std::isfinite(control.t_final))
    fail(ErrCode::InvalidParameter, "t_final must be non-negative", "advance");
  if (control.residual_tol < 0.0 || !std::isfinite(control.residual_tol))
    fail(ErrCode::InvalidParameter, "residual_tol must be non-negative",
         "advance");
  if (control.t_final == 0.0 && control.residual_tol == 0.0)
    fail(ErrCode::InvalidParameter,
         "a time or residual stopping condition is required", "advance");

  if (control.local_time) {
    StepReport rep;
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<s2::Flux> R0 = op.residual(states, diag);
    rep.residual0 = residual_norm(mesh, R0);
    double norm = rep.residual0;
    rep.dt_min = std::numeric_limits<double>::infinity();
    rep.dt_max = 0.0;
    if (rep.residual0 == 0.0) {
      rep.converged = true;
      rep.residual_final = 0.0;
      return rep;
    }
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    std::vector<double> dtc;
    std::vector<s2::Conservative> Unew(nc);
    while (rep.steps < control.max_steps) {
      try {
        op.stable_dt_all(states, control.cfl, dtc);
      } catch (const S5Error& e) {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail = std::string("stable dt: ") + e.what();
        break;
      } catch (const s3::S3Error& e) {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail = std::string("stable dt (S3): ") + e.what();
        break;
      }
      double dtmax = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double dt = dtc[c];
        if (control.fixed_dt > 0.0 && dt > control.fixed_dt) dtc[c] = control.fixed_dt;
        const double usdt = dtc[c];
        rep.dt_min = std::fmin(rep.dt_min, usdt);
        rep.dt_max = std::fmax(rep.dt_max, usdt);
        dtmax = std::fmax(dtmax, usdt);
        const double inv = mesh.inv_volume[c];
        Unew[c].rho = states[c].rho - usdt * inv * R0[c].mass;
        Unew[c].rho_u = states[c].rho_u - usdt * inv * R0[c].mx;
        Unew[c].rho_v = states[c].rho_v - usdt * inv * R0[c].my;
        Unew[c].rho_w = states[c].rho_w - usdt * inv * R0[c].mz;
        Unew[c].rho_E = states[c].rho_E - usdt * inv * R0[c].energy;
      }
      bool ok = true;
      for (std::size_t c = 0; c < nc && ok; ++c) {
        try {
          (void)detail::to_primitive(Unew[c], op.gas());
        } catch (const S5Error&) {
          ok = false;
        }
      }
      if (!ok) {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail = "local pseudo-time step produced an inadmissible state";
        break;
      }
      // Evaluate the next residual BEFORE committing the state. If the
      // evaluation raises (S5Error or S3Error), abort and leave `states`
      // unchanged, honouring the no-clipping / state-unchanged contract.
      std::vector<s2::Flux> Rnext;
      try {
        Rnext = op.residual(Unew, diag);
      } catch (const S5Error& e) {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail = std::string("post-step residual: ") + e.what();
        break;
      } catch (const s3::S3Error& e) {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail = std::string("post-step residual (S3): ") + e.what();
        break;
      }
      states = Unew;
      ++rep.steps;
      R0 = std::move(Rnext);
      norm = residual_norm(mesh, R0);
      {
        static const char* dbg = std::getenv("S5_DEBUG_STEPS");
        if (dbg && std::atoi(dbg) > 0 &&
            rep.steps % static_cast<long long>(std::atoi(dbg)) == 0) {
          double rmin = 1e300, rmax = -1e300, tmin = 1e300, tmax = -1e300;
          double vmax = 0.0, emax = 0.0;
          double msum = 0.0, Esum = 0.0;
          for (std::size_t c = 0; c < nc; ++c) {
            const Prim q = detail::to_primitive(states[c], op.gas());
            rmin = std::fmin(rmin, q.rho);
            rmax = std::fmax(rmax, q.rho);
            tmin = std::fmin(tmin, q.T);
            tmax = std::fmax(tmax, q.T);
            vmax = std::fmax(vmax, std::sqrt(q.u * q.u + q.v * q.v + q.w * q.w));
            emax = std::fmax(emax, std::fabs(states[c].rho_E));
            msum += states[c].rho * mesh.volume[c];
            Esum += states[c].rho_E * mesh.volume[c];
          }
          std::fprintf(stderr,
                       "LT step=%lld norm=%.6g rho=[%.6g,%.6g] T=[%.6g,%.6g] "
                       "|u|max=%.6g E=%.6g M=%.9g Etot=%.9g dt=[%.3g,%.3g]\n",
                       rep.steps, norm, rmin, rmax, tmin, tmax, vmax, emax,
                       msum, Esum, rep.dt_min, rep.dt_max);
        }
      }
      if (control.residual_tol > 0.0 &&
          norm <= control.residual_tol * rep.residual0) {
        rep.converged = true;
        break;
      }
    }
    rep.residual_final = norm;
    rep.final_time = 0.0;  // pseudo-time, not physical
    rep.walltime = std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
    return rep;
  }

  auto wall_heat = [&]() {
    double s = 0.0;
    for (const WallMeasure& m : op.wall_measures())
      s += m.Q_w * mesh.faces[static_cast<std::size_t>(m.face)].area;
    return s;
  };
  auto wall_work = [&]() {
    double s = 0.0;
    for (const WallMeasure& m : op.wall_measures())
      s += m.W_w * mesh.faces[static_cast<std::size_t>(m.face)].area;
    return s;
  };
  StepReport rep;
  const auto t0 = std::chrono::steady_clock::now();
  std::vector<s2::Flux> R0 = op.residual(states, diag);
  s2::Flux B0 = op.boundary_flux();
  double Q0 = wall_heat();
  double W0 = wall_work();
  rep.residual0 = residual_norm(mesh, R0);
  double norm = rep.residual0;
  if (rep.residual0 == 0.0) {
    rep.converged = true;
    rep.residual_final = 0.0;
    return rep;
  }

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  std::vector<s2::Conservative> U1(nc), U2(nc), Unew(nc);
  double t = 0.0;
  rep.dt_min = std::numeric_limits<double>::infinity();
  rep.dt_max = 0.0;
  auto admissible = [&](const std::vector<s2::Conservative>& s) {
    for (std::size_t c = 0; c < nc; ++c) {
      try {
        (void)detail::to_primitive(s[c], op.gas());
      } catch (const S5Error&) {
        return false;
      }
    }
    return true;
  };

  while (rep.steps < control.max_steps) {
    double dt = 0.0;
    const double stable = op.stable_dt(states, control.cfl, diag);
    if (control.fixed_dt > 0.0) {
      if (control.enforce_stability && control.fixed_dt > stable)
        fail(ErrCode::InvalidParameter,
             "fixed_dt exceeds the acoustic/diffusion stability limit",
             "advance");
      dt = control.fixed_dt;
    } else {
      dt = stable;
    }
    if (control.t_final > 0.0) {
      const double remain = control.t_final - t;
      if (remain <= 0.0) break;
      if (remain < dt) {
        dt = remain;
        rep.last_step_adjusted = true;
      }
    }
    if (!std::isfinite(dt) || !(dt > 0.0))
      fail(ErrCode::InvalidParameter, "non-positive dt", "advance");
    rep.dt_min = std::fmin(rep.dt_min, dt);
    rep.dt_max = std::fmax(rep.dt_max, dt);

    // Stage 1: U1 = U0 + dt * L(U0).
    for (std::size_t c = 0; c < nc; ++c) {
      const double inv = mesh.inv_volume[c];
      U1[c] = states[c];
      U1[c].rho -= dt * inv * R0[c].mass;
      U1[c].rho_u -= dt * inv * R0[c].mx;
      U1[c].rho_v -= dt * inv * R0[c].my;
      U1[c].rho_w -= dt * inv * R0[c].mz;
      U1[c].rho_E -= dt * inv * R0[c].energy;
    }
    if (!admissible(U1)) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = "intermediate SSP-RK2 stage state is inadmissible";
      break;
    }
    std::vector<s2::Flux> R1;
    s2::Flux B1;
    try {
      R1 = op.residual(U1, diag);
      B1 = op.boundary_flux();
    } catch (const S5Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = std::string("stage residual: ") + e.what();
      break;
    } catch (const s3::S3Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = std::string("stage residual (S3): ") + e.what();
      break;
    }
    const double Q1 = wall_heat();
    const double W1 = wall_work();

    // Stage 2: Unew = 0.5 U0 + 0.5 (U1 + dt L(U1)).
    for (std::size_t c = 0; c < nc; ++c) {
      const double inv = mesh.inv_volume[c];
      U2[c] = U1[c];
      U2[c].rho -= dt * inv * R1[c].mass;
      U2[c].rho_u -= dt * inv * R1[c].mx;
      U2[c].rho_v -= dt * inv * R1[c].my;
      U2[c].rho_w -= dt * inv * R1[c].mz;
      U2[c].rho_E -= dt * inv * R1[c].energy;
      Unew[c].rho = 0.5 * (states[c].rho + U2[c].rho);
      Unew[c].rho_u = 0.5 * (states[c].rho_u + U2[c].rho_u);
      Unew[c].rho_v = 0.5 * (states[c].rho_v + U2[c].rho_v);
      Unew[c].rho_w = 0.5 * (states[c].rho_w + U2[c].rho_w);
      Unew[c].rho_E = 0.5 * (states[c].rho_E + U2[c].rho_E);
    }
    if (!admissible(Unew)) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = "final SSP-RK2 state is inadmissible";
      break;
    }
    // Evaluate the next residual BEFORE committing the state, so an abort
    // leaves `states` unchanged (no-clipping / state-unchanged contract).
    std::vector<s2::Flux> Rnext;
    s2::Flux Bnext;
    try {
      Rnext = op.residual(Unew, diag);
      Bnext = op.boundary_flux();
    } catch (const S5Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = std::string("post-step residual: ") + e.what();
      break;
    } catch (const s3::S3Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = std::string("post-step residual (S3): ") + e.what();
      break;
    }
    const double Qnext = wall_heat();
    const double Wnext = wall_work();
    states = Unew;
    s2::Flux Bsum;
    Bsum.mass = 0.5 * (B0.mass + B1.mass);
    Bsum.mx = 0.5 * (B0.mx + B1.mx);
    Bsum.my = 0.5 * (B0.my + B1.my);
    Bsum.mz = 0.5 * (B0.mz + B1.mz);
    Bsum.energy = 0.5 * (B0.energy + B1.energy);
    Bsum.mass *= dt;
    Bsum.mx *= dt;
    Bsum.my *= dt;
    Bsum.mz *= dt;
    Bsum.energy *= dt;
    detail::add(rep.boundary_integral, Bsum);
    rep.heat_integral += 0.5 * (Q0 + Q1) * dt;
    rep.work_integral += 0.5 * (W0 + W1) * dt;

    t += dt;
    ++rep.steps;
    rep.last_dt = dt;

    // Adopt the residual/boundary flux already evaluated at the new state.
    R0 = std::move(Rnext);
    B0 = Bnext;
    Q0 = Qnext;
    W0 = Wnext;
    norm = residual_norm(mesh, R0);
    if (control.t_final > 0.0 && t >= control.t_final) {
      rep.final_time = t;
      break;
    }
    if (control.residual_tol > 0.0 && norm <= control.residual_tol * rep.residual0) {
      rep.converged = true;
      rep.final_time = t;
      break;
    }
    rep.final_time = t;
  }
  rep.residual_final = norm;
  rep.final_time = t;
  const auto t1 = std::chrono::steady_clock::now();
  rep.walltime =
      std::chrono::duration<double>(t1 - t0).count();
  return rep;
}

}  // namespace s5
