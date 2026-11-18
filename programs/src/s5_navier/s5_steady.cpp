// S5 steady-state implicit solver: LU-SGS (lower-upper symmetric Gauss-Seidel)
// with local pseudo-time and a spectral-radius approximate Jacobian.
//
// The explicit SSP-RK2 local pseudo-time integrator needs O(1e5) iterations to
// drive the Blasius residual eight orders down; this steady solver replaces it
// for the C-06 plateau.  The residual operator (Rusanov + Upwind4 inviscid,
// viscous flux, wall/inflow/outflow/farfield fluxes) is unchanged: only the
// update is preconditioned.
//
// References: Blazek, "Computational Fluid Dynamics: Principles and
// Applications" (026), implicit residual smoothing / LU-SGS chapter; Yoon &
// Jameson (1988) LU-SGS; Jameson & Turkel (1981) implicit schemes.  The
// A^+/- = 0.5(A +/- lambda I) split uses the face spectral radius lambda =
// (|u_n| + a) S plus the viscous radius.  The diagonal D = V/dt + sum(lambda).
// A steady update solves D dU* = -R - sum_lower A^- dU* then D dU = D dU* -
// sum_upper A^- dU.  No clipping: an inadmissible update is under-relaxed by
// halving omega, and the run aborts if no positive omega keeps the state
// admissible.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <numeric>
#include <vector>

#include "s5_kernel.hpp"
#include "s5_navier.hpp"
#include "s5_parallel.hpp"

namespace s5 {
namespace {

void fail(ErrCode code, const std::string& msg, const std::string& ctx = "") {
  throw S5Error(code, msg, ctx);
}

struct Delta {
  double rho = 0.0, mx = 0.0, my = 0.0, mz = 0.0, E = 0.0;
};

struct CellFace {
  int face = -1;
  int other = -1;   // interior neighbour; -1 for a boundary/periodic face
  bool lower = false;  // other cell has a smaller index (forward sweep)
};

// A(n, W) * dU for the Euler flux in the outward direction n of the current
// cell and the perturbation dU of the neighbour.  Explicit analytic Jacobian,
// no matrix assembly.
Delta flux_jacobian(const Prim& w, const double n[3], const Gas& gas,
                    const Delta& d) {
  const double inv = 1.0 / w.rho;
  const double du = (d.mx - w.u * d.rho) * inv;
  const double dv = (d.my - w.v * d.rho) * inv;
  const double dw = (d.mz - w.w * d.rho) * inv;
  const double dun = du * n[0] + dv * n[1] + dw * n[2];
  const double q2 = w.u * w.u + w.v * w.v + w.w * w.w;
  const double dp = (gas.gamma - 1.0) *
                    (d.E - (w.u * d.mx + w.v * d.my + w.w * d.mz) +
                     0.5 * q2 * d.rho);
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double E = w.p / (gas.gamma - 1.0) + 0.5 * w.rho * q2;
  const double H = (E + w.p) / w.rho;
  Delta f;
  f.rho = w.rho * dun + un * d.rho;
  f.mx = un * d.mx + w.rho * w.u * dun + n[0] * dp;
  f.my = un * d.my + w.rho * w.v * dun + n[1] * dp;
  f.mz = un * d.mz + w.rho * w.w * dun + n[2] * dp;
  f.E = un * d.E + H * w.rho * dun + un * dp;
  return f;
}

void spectral_radius(const Prim& wa, const Prim& wb, const double n[3],
                     double area, double volume, const Gas& gas, double* conv,
                     double* visc) {
  const double una = wa.u * n[0] + wa.v * n[1] + wa.w * n[2];
  const double unb = wb.rho > 0.0
                         ? wb.u * n[0] + wb.v * n[1] + wb.w * n[2]
                         : una;
  *conv = std::fmax(std::fabs(una) + wa.a,
                    std::fabs(unb) + (wb.rho > 0.0 ? wb.a : wa.a)) *
          area;
  const double rho_min = wb.rho > 0.0 ? std::fmin(wa.rho, wb.rho) : wa.rho;
  const double nu = gas.mu / rho_min;
  const double alpha = gas.kappa / (rho_min * gas.cp());
  // Per-face thickness V/A (not the global minimum cell size): the streamwise
  // face must not import the wall-normal spacing, which would over-estimate
  // the viscous radius by the cell aspect ratio and destroy the anisotropy.
  *visc = std::fmax(4.0 / 3.0 * nu, gas.gamma * alpha) * area * area / volume;
}

bool infer_structured_grid(const Mesh& mesh, int& nx, int& ny) {
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  if (nc < 4 || mesh.centroid.size() != 3 * nc) return false;
  double ymin = mesh.centroid[1], ymax = ymin;
  for (std::size_t c = 1; c < nc; ++c) {
    ymin = std::fmin(ymin, mesh.centroid[3 * c + 1]);
    ymax = std::fmax(ymax, mesh.centroid[3 * c + 1]);
  }
  const double tol = 1e-10 * std::fmax(1.0, ymax - ymin);
  nx = 0;
  for (std::size_t c = 0; c < nc; ++c)
    if (std::fabs(mesh.centroid[3 * c + 1] - ymin) <= tol) ++nx;
  if (nx < 2 || nc % static_cast<std::size_t>(nx) != 0) return false;
  ny = static_cast<int>(nc / static_cast<std::size_t>(nx));
  if (ny < 2) return false;

  for (const s2::FaceGeometry& face : mesh.faces) {
    if (face.neighbour < 0) continue;
    const long long delta = std::llabs(face.neighbour - face.owner);
    if (delta == 1) {
      if (face.neighbour / nx != face.owner / nx) return false;
      const std::size_t a = 3 * static_cast<std::size_t>(face.owner);
      const std::size_t b = 3 * static_cast<std::size_t>(face.neighbour);
      if (std::fabs(mesh.centroid[a + 1] - mesh.centroid[b + 1]) > tol)
        return false;
    } else if (delta == nx) {
      const std::size_t a = 3 * static_cast<std::size_t>(face.owner);
      const std::size_t b = 3 * static_cast<std::size_t>(face.neighbour);
      if (std::fabs(mesh.centroid[a] - mesh.centroid[b]) > tol) return false;
    } else {
      return false;
    }
  }
  return true;
}

bool admissible(const std::vector<s2::Conservative>& states, const Gas& gas) {
  const int threads = detail::configured_threads();
  if (threads > 1 && states.size() >= 2048) {
    std::atomic<bool> all_valid{true};
    detail::parallel_chunks(
        states.size(), 512, threads,
        [&states, &gas, &all_valid](std::size_t begin, std::size_t end) {
          for (std::size_t c = begin; c < end; ++c) {
            const s2::Conservative& u = states[c];
            if (!(u.rho > 0.0) || !std::isfinite(u.rho) ||
                !std::isfinite(u.rho_u) || !std::isfinite(u.rho_v) ||
                !std::isfinite(u.rho_w) || !std::isfinite(u.rho_E)) {
              all_valid.store(false, std::memory_order_relaxed);
              continue;
            }
            try {
              (void)detail::to_primitive(u, gas);
            } catch (const S5Error&) {
              all_valid.store(false, std::memory_order_relaxed);
            }
          }
        });
    return all_valid.load(std::memory_order_relaxed);
  }
  for (const s2::Conservative& u : states) {
    if (!(u.rho > 0.0) || !std::isfinite(u.rho) || !std::isfinite(u.rho_u) ||
        !std::isfinite(u.rho_v) || !std::isfinite(u.rho_w) ||
        !std::isfinite(u.rho_E))
      return false;
    try {
      (void)detail::to_primitive(u, gas);
    } catch (const S5Error&) {
      return false;
    }
  }
  return true;
}

}  // namespace

StepReport steady_solve(std::vector<s2::Conservative>& states, Operator& op,
                        const StepControl& control, s2::Diagnostics& diag) {
  const Mesh& mesh = op.mesh();
  const Gas& gas = op.gas();
  if (states.size() != static_cast<std::size_t>(mesh.n_cells))
    fail(ErrCode::CountMismatch, "state count mismatch", "steady_solve");
  if (!(control.cfl > 0.0) || !std::isfinite(control.cfl))
    fail(ErrCode::InvalidParameter, "cfl must be positive", "steady_solve");
  if (control.max_steps <= 0)
    fail(ErrCode::InvalidParameter, "max_steps must be positive",
         "steady_solve");
  if (!(control.residual_tol > 0.0))
    fail(ErrCode::InvalidParameter, "steady solve needs residual_tol",
         "steady_solve");

  StepReport rep;
  const auto t0 = std::chrono::steady_clock::now();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t nf = mesh.faces.size();

  // Cell -> face adjacency, built once.  Faces are owner-outward; interior
  // owner indices are smaller than neighbour indices, so "lower" means the
  // other cell appears earlier in the sweep order.  Periodic pairs in this
  // one-cell-thick mesh have cell_a == cell_b and act as boundary faces.
  std::vector<std::vector<CellFace>> cell_faces(nc);
  cell_faces.reserve(nc);
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const s2::FaceGeometry& f = mesh.faces[fi];
    if (f.neighbour >= 0) {
      const std::size_t a = static_cast<std::size_t>(f.owner);
      const std::size_t b = static_cast<std::size_t>(f.neighbour);
      CellFace fa;
      fa.face = static_cast<int>(fi);
      fa.other = f.neighbour;
      fa.lower = false;
      cell_faces[a].push_back(fa);
      CellFace fb;
      fb.face = static_cast<int>(fi);
      fb.other = f.owner;
      fb.lower = true;
      cell_faces[b].push_back(fb);
    } else {
      const std::size_t a = static_cast<std::size_t>(f.owner);
      CellFace fa;
      fa.face = static_cast<int>(fi);
      fa.other = -1;
      fa.lower = false;
      cell_faces[a].push_back(fa);
    }
  }

  std::vector<Prim> prim(nc);
  std::vector<double> lambda(nf, 0.0);
  std::vector<double> lambda_c(nf, 0.0);
  std::vector<double> lambda_v(nf, 0.0);
  std::vector<double> diagv(nc, 0.0);
  std::vector<double> cell_dt;
  std::vector<double> cell_alpha;
  std::vector<char> invalid_diag;
  std::vector<std::exception_ptr> primitive_errors;
  std::vector<Delta> dstar(nc), dcell(nc);
  std::vector<s2::Conservative> trial(nc);
  // Keep the next residual's storage across iterations. Copying the Operator's
  // borrowed buffer is still necessary: a subsequent residual call mutates it.
  std::vector<s2::Flux> Rnext(nc);

  std::vector<s2::Flux> R = op.residual(states, diag);
  rep.residual0 = residual_norm(mesh, R);
  double norm = rep.residual0;
  rep.dt_min = std::numeric_limits<double>::infinity();
  rep.dt_max = 0.0;
  if (rep.residual0 == 0.0) {
    rep.converged = true;
    rep.residual_final = 0.0;
    return rep;
  }

  const char* dbg = std::getenv("S5_STEADY_DEBUG");
  const long long dbg_every = dbg ? std::atoi(dbg) : 0;
  // Steady LU-SGS: the pseudo-time term (sumc/cfl) only dominates at low CFL,
  // where the update degenerates into a Jacobi/explicit step.  Start low for
  // the initial transient, then ramp aggressively so the implicit operator
  // (0.5*omega*sum(lambda_c) + sum(lambda_v)) does the work at high CFL.
  double cfl_max = std::fmin(std::fmax(control.cfl, 0.05), 1.0e4);
  double cfl = std::fmin(1.0, cfl_max);
  double prev_ratio = 1.0;
  double prev_prev_ratio = 1.0;
  double best_ratio = 1.0;
  double peak_ratio = 1.0;
  long long stagnant = 0;
  double omega_ov = 1.6;
  if (const char* ov = std::getenv("S5_STEADY_OMEGA")) {
    const double v = std::atof(ov);
    if (v >= 1.0 && v <= 2.0) omega_ov = v;
  }

  // Wall-normal line-implicit option: with cell id = i + nx*j (k = 0), the
  // j-lines are the contiguous cells (i, i+nx, i+2*nx, ...).  The stiff
  // wall-normal diffusion is then solved exactly by a scalar tridiagonal
  // (Thomas) solve along each line, replacing the point sweeps whose effective
  // pseudo-time scales like h^2/nu and stalls on fine grids.  This changes only
  // the update (the residual operator is untouched).
  const int lnx = control.line_nx;
  const int lny = control.line_ny;
  const bool line_mode =
      lnx > 0 && lny > 0 && static_cast<std::size_t>(lnx) * lny == nc;
  const int threads = detail::configured_threads();
  const bool parallel_cells = threads > 1 && nc >= 2048;
  if (parallel_cells) {
    cell_dt.resize(nc);
    cell_alpha.resize(nc);
    invalid_diag.resize(nc);
    primitive_errors.resize(nc);
  }
  // Three-grid paired ablations favored tile sweeps at 64x48 and 128x64,
  // but serial sweeps were faster at 256x96. Do not generalize the tile path
  // to larger or unstructured meshes without new measurements.
  constexpr std::size_t max_tile_wavefront_cells = 8192;
  constexpr int sweep_tile_width = 8;
  constexpr int sweep_tile_height = 4;
  bool tile_wavefront = false;
  int tile_nx = 0, tile_ny = 0, tiles_x = 0;
  detail::WavefrontSchedule forward_schedule, backward_schedule;
  if (parallel_cells && !line_mode && nc <= max_tile_wavefront_cells) {
    int structured_nx = 0, structured_ny = 0;
    if (infer_structured_grid(mesh, structured_nx, structured_ny)) {
      tiles_x = (structured_nx + sweep_tile_width - 1) / sweep_tile_width;
      const int tiles_y =
          (structured_ny + sweep_tile_height - 1) / sweep_tile_height;
      const std::size_t tile_count =
          static_cast<std::size_t>(tiles_x) * static_cast<std::size_t>(tiles_y);
      std::vector<std::vector<std::size_t>> fdeps(tile_count), bdeps(tile_count);
      std::vector<std::size_t> forder(tile_count), border(tile_count);
      std::iota(forder.begin(), forder.end(), 0);
      for (std::size_t t = 0; t < tile_count; ++t)
        border[t] = tile_count - 1 - t;
      for (int tj = 0; tj < tiles_y; ++tj) {
        for (int ti = 0; ti < tiles_x; ++ti) {
          const std::size_t tile = static_cast<std::size_t>(ti) +
                                   static_cast<std::size_t>(tiles_x) * tj;
          if (ti > 0) fdeps[tile].push_back(tile - 1);
          if (tj > 0) fdeps[tile].push_back(tile - tiles_x);
          if (ti + 1 < tiles_x) bdeps[tile].push_back(tile + 1);
          if (tj + 1 < tiles_y) bdeps[tile].push_back(tile + tiles_x);
        }
      }
      forward_schedule = detail::make_wavefront_schedule(forder, fdeps);
      backward_schedule = detail::make_wavefront_schedule(border, bdeps);
      tile_nx = structured_nx;
      tile_ny = structured_ny;
      tile_wavefront = true;
    }
  }
  std::vector<double> line_lo, line_up, line_cp, line_dp;
  if (line_mode) {
    line_lo.assign(static_cast<std::size_t>(lny), 0.0);
    line_up.assign(static_cast<std::size_t>(lny), 0.0);
    line_cp.assign(static_cast<std::size_t>(lny), 0.0);
    line_dp.assign(static_cast<std::size_t>(5 * lny), 0.0);
  }
  // Diagnostic weights for the wall-normal line coupling (convective fraction
  // and viscous sign).  Off by default (line mode is opt-in).
  double line_cw = 1.0, line_vw = 1.0;
  if (const char* s = std::getenv("S5_LINE_CW")) line_cw = std::atof(s);
  if (const char* s = std::getenv("S5_LINE_VW")) line_vw = std::atof(s);

  // Explicit streamwise coupling for one cell: the wall-normal neighbours are
  // handled by the line tridiagonal, the streamwise neighbours (|diff| == 1)
  // are added explicitly with the swept (or starred) perturbation.  `dlow` is
  // used for the lower-i neighbour; `dup` (optional) for the upper-i one.
  auto stream_contrib = [&](std::size_t c, double rhs[5],
                            const std::vector<Delta>* dlow,
                            const std::vector<Delta>* dup) {
    for (const CellFace& cf : cell_faces[c]) {
      if (cf.other < 0) continue;
      const long long o = cf.other;
      const long long diff = o - static_cast<long long>(c);
      if (diff == lnx || diff == -lnx) continue;  // wall-normal: tridiag
      const std::size_t jn = static_cast<std::size_t>(o);
      const Delta* dj = nullptr;
      if (diff < 0) {
        if (dlow != nullptr) dj = &(*dlow)[jn];
      } else {
        if (dup != nullptr) dj = &(*dup)[jn];
      }
      if (dj == nullptr) continue;
      const s2::FaceGeometry& f =
          mesh.faces[static_cast<std::size_t>(cf.face)];
      const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
      const double sign = (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
      const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
      Delta F = flux_jacobian(prim[jn], no, gas, *dj);
      F.rho *= f.area;
      F.mx *= f.area;
      F.my *= f.area;
      F.mz *= f.area;
      F.E *= f.area;
      const double lc = lambda_c[cf.face];
      rhs[0] -= 0.5 * (F.rho - omega_ov * lc * dj->rho);
      rhs[1] -= 0.5 * (F.mx - omega_ov * lc * dj->mx);
      rhs[2] -= 0.5 * (F.my - omega_ov * lc * dj->my);
      rhs[3] -= 0.5 * (F.mz - omega_ov * lc * dj->mz);
      rhs[4] -= 0.5 * (F.E - omega_ov * lc * dj->E);
    }
  };

  // Block coupling between cell c and its wall-normal neighbour nb:
  //   M(c,nb) d = 0.5*(area*A(n_out; prim[nb]) - omega*lambda_c I) d
  //               - lambda_v I d
  // This is the exact convective A^- block (as the point LU-SGS uses) plus the
  // viscous diffusion block.  A scalar (lambda_c/lambda_v) approximation cannot
  // replace the acoustic A^- matrix: the zero-coupling and scalar-coupling line
  // sweeps both diverged (the wall-normal coupling is essential and non-scalar).
  auto block_apply = [&](std::size_t c, std::size_t nb,
                         const Delta& d) -> Delta {
    Delta out{};
    for (const CellFace& cf : cell_faces[c]) {
      if (cf.other < 0) continue;
      if (static_cast<std::size_t>(cf.other) != nb) continue;
      const s2::FaceGeometry& f =
          mesh.faces[static_cast<std::size_t>(cf.face)];
      const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
      const double sign = (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
      const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
      Delta F = flux_jacobian(prim[nb], no, gas, d);
      const double ar = f.area;
      const double lc = lambda_c[cf.face];
      const double lv = line_vw * lambda_v[cf.face];
      out.rho = 0.5 * (F.rho * ar - omega_ov * lc * d.rho) - lv * d.rho;
      out.mx = 0.5 * (F.mx * ar - omega_ov * lc * d.mx) - lv * d.mx;
      out.my = 0.5 * (F.my * ar - omega_ov * lc * d.my) - lv * d.my;
      out.mz = 0.5 * (F.mz * ar - omega_ov * lc * d.mz) - lv * d.mz;
      out.E = 0.5 * (F.E * ar - omega_ov * lc * d.E) - lv * d.E;
      break;
    }
    return out;
  };

  // Solve one wall-normal line i as a symmetric Gauss-Seidel sweep with the
  // 5x5 block coupling on the wall-normal faces.  The diagonal block is the
  // scalar diagv*I (so no matrix inverse is needed): the forward sweep is
  //   dstar_j = ( -R_j - stream_lower_j - M(c_j,c_{j-1}) dstar_{j-1} ) / diagv_j
  // and the backward sweep is
  //   d_j = dstar_j - ( stream_upper_j + M(c_j,c_{j+1}) d_{j+1} ) / diagv_j,
  // which is exactly (D+L)dstar=-R, (D+U)d=D·dstar with scalar D.
  auto solve_line = [&](int i, std::vector<Delta>& out, bool forward) {
    for (int j = 0; j < lny; ++j) {
      const std::size_t c =
          static_cast<std::size_t>(i) + static_cast<std::size_t>(lnx) * j;
      const double b = diagv[c];
      double rhs[5];
      Delta& d = out[c];
      if (forward) {
        rhs[0] = -R[c].mass;
        rhs[1] = -R[c].mx;
        rhs[2] = -R[c].my;
        rhs[3] = -R[c].mz;
        rhs[4] = -R[c].energy;
        stream_contrib(c, rhs, &dstar, nullptr);
        if (j > 0) {
          const std::size_t nb = c - static_cast<std::size_t>(lnx);
          const Delta m = block_apply(c, nb, dstar[nb]);
          rhs[0] -= m.rho;
          rhs[1] -= m.mx;
          rhs[2] -= m.my;
          rhs[3] -= m.mz;
          rhs[4] -= m.E;
        }
        const double inv = 1.0 / b;
        d.rho = rhs[0] * inv;
        d.mx = rhs[1] * inv;
        d.my = rhs[2] * inv;
        d.mz = rhs[3] * inv;
        d.E = rhs[4] * inv;
      } else {
        rhs[0] = b * dstar[c].rho;
        rhs[1] = b * dstar[c].mx;
        rhs[2] = b * dstar[c].my;
        rhs[3] = b * dstar[c].mz;
        rhs[4] = b * dstar[c].E;
        stream_contrib(c, rhs, nullptr, &dcell);
        if (j < lny - 1) {
          const std::size_t nb = c + static_cast<std::size_t>(lnx);
          const Delta m = block_apply(c, nb, dcell[nb]);
          rhs[0] -= m.rho;
          rhs[1] -= m.mx;
          rhs[2] -= m.my;
          rhs[3] -= m.mz;
          rhs[4] -= m.E;
        }
        const double inv = 1.0 / b;
        d.rho = rhs[0] * inv;
        d.mx = rhs[1] * inv;
        d.my = rhs[2] * inv;
        d.mz = rhs[3] * inv;
        d.E = rhs[4] * inv;
      }
    }
  };

  while (rep.steps < control.max_steps) {
    // Primitive state and face spectral radii at the current iterate.
    if (parallel_cells) {
      detail::parallel_chunks(nc, 512, threads,
                              [&states, &gas, &prim, &primitive_errors](
                                  std::size_t begin, std::size_t end) {
                                for (std::size_t c = begin; c < end; ++c) {
                                  try {
                                    prim[c] = detail::to_primitive(states[c], gas);
                                  } catch (...) {
                                    primitive_errors[c] =
                                        std::current_exception();
                                  }
                                }
                              });
      for (const std::exception_ptr& error : primitive_errors)
        if (error) std::rethrow_exception(error);
    } else {
      for (std::size_t c = 0; c < nc; ++c)
        prim[c] = detail::to_primitive(states[c], gas);
    }
    auto face_radius = [&](std::size_t fi) {
      const s2::FaceGeometry& f = mesh.faces[fi];
      const std::size_t a = static_cast<std::size_t>(f.owner);
      const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
      if (f.neighbour >= 0) {
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        spectral_radius(prim[a], prim[b], n, f.area, mesh.volume[a], gas,
                        &lambda_c[fi], &lambda_v[fi]);
      } else {
        Prim ghost;
        ghost.rho = 0.0;  // boundary: owner-only radius
        spectral_radius(prim[a], ghost, n, f.area, mesh.volume[a], gas,
                        &lambda_c[fi], &lambda_v[fi]);
      }
      lambda[fi] = lambda_c[fi] + lambda_v[fi];
    };
    if (parallel_cells) {
      detail::parallel_chunks(nf, 512, threads,
                              [&face_radius](std::size_t begin,
                                             std::size_t end) {
                                for (std::size_t fi = begin; fi < end; ++fi)
                                  face_radius(fi);
                              });
    } else {
      for (std::size_t fi = 0; fi < nf; ++fi) face_radius(fi);
    }
    for (std::size_t fi = 0; fi < nf; ++fi)
      if (!(lambda[fi] > 0.0) || !std::isfinite(lambda[fi]))
        fail(ErrCode::InvalidParameter, "invalid face spectral radius",
             "steady_solve");

    // Diagonal and local pseudo-time.  Blazek Eq. (6.53): the convective part
    // is 0.5*omega*sum(lambda_c) (the 0.5 follows from A^+ = 0.5(A + omega
    // lambda_c I)); the viscous part is sum(lambda_v) (TSL scalar diffusion).
    auto diagonal_cell = [&](std::size_t c) {
      double sumc = 0.0, sumv = 0.0;
      for (const CellFace& cf : cell_faces[c]) {
        sumc += lambda_c[cf.face];
        sumv += lambda_v[cf.face];
      }
      diagv[c] = sumc / cfl + omega_ov * sumc + sumv;
      invalid_diag[c] = !(diagv[c] > 0.0) || !std::isfinite(diagv[c]);
      cell_dt[c] = cfl * mesh.volume[c] / std::fmax(sumc, 1e-300);
    };
    if (parallel_cells) {
      detail::parallel_chunks(nc, 512, threads,
                              [&diagonal_cell](std::size_t begin,
                                               std::size_t end) {
                                for (std::size_t c = begin; c < end; ++c)
                                  diagonal_cell(c);
                              });
      for (std::size_t c = 0; c < nc; ++c)
        if (invalid_diag[c])
          fail(ErrCode::InvalidParameter, "invalid implicit diagonal",
               "steady_solve");
      for (std::size_t c = 0; c < nc; ++c) {
        rep.dt_min = std::fmin(rep.dt_min, cell_dt[c]);
        rep.dt_max = std::fmax(rep.dt_max, cell_dt[c]);
      }
    } else {
      for (std::size_t c = 0; c < nc; ++c) {
        double sumc = 0.0, sumv = 0.0;
        for (const CellFace& cf : cell_faces[c]) {
          sumc += lambda_c[cf.face];
          sumv += lambda_v[cf.face];
        }
        diagv[c] = sumc / cfl + omega_ov * sumc + sumv;
        if (!(diagv[c] > 0.0) || !std::isfinite(diagv[c]))
          fail(ErrCode::InvalidParameter, "invalid implicit diagonal",
               "steady_solve");
        const double dt =
            cfl * mesh.volume[c] / std::fmax(sumc, 1e-300);
        rep.dt_min = std::fmin(rep.dt_min, dt);
        rep.dt_max = std::fmax(rep.dt_max, dt);
      }
    }

    auto forward_point_cell = [&](std::size_t c) {
      double rhs[5] = {-R[c].mass, -R[c].mx, -R[c].my, -R[c].mz,
                       -R[c].energy};
      for (const CellFace& cf : cell_faces[c]) {
        if (!cf.lower || cf.other < 0) continue;
        const s2::FaceGeometry& f =
            mesh.faces[static_cast<std::size_t>(cf.face)];
        const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                             f.s[2] / f.area};
        const double sign =
            (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
        const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
        const std::size_t j = static_cast<std::size_t>(cf.other);
        const Delta& dj = dstar[j];
        Delta F = flux_jacobian(prim[j], no, gas, dj);
        const double ar = f.area;
        F.rho *= ar;
        F.mx *= ar;
        F.my *= ar;
        F.mz *= ar;
        F.E *= ar;
        const double lc = lambda_c[cf.face];
        rhs[0] -= 0.5 * (F.rho - omega_ov * lc * dj.rho);
        rhs[1] -= 0.5 * (F.mx - omega_ov * lc * dj.mx);
        rhs[2] -= 0.5 * (F.my - omega_ov * lc * dj.my);
        rhs[3] -= 0.5 * (F.mz - omega_ov * lc * dj.mz);
        rhs[4] -= 0.5 * (F.E - omega_ov * lc * dj.E);
      }
      const double inv = 1.0 / diagv[c];
      dstar[c].rho = rhs[0] * inv;
      dstar[c].mx = rhs[1] * inv;
      dstar[c].my = rhs[2] * inv;
      dstar[c].mz = rhs[3] * inv;
      dstar[c].E = rhs[4] * inv;
    };
    auto backward_point_cell = [&](std::size_t c) {
      Delta acc = dstar[c];
      for (const CellFace& cf : cell_faces[c]) {
        if (cf.lower || cf.other < 0) continue;
        const s2::FaceGeometry& f =
            mesh.faces[static_cast<std::size_t>(cf.face)];
        const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                             f.s[2] / f.area};
        const double sign =
            (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
        const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
        const std::size_t j = static_cast<std::size_t>(cf.other);
        const Delta& dj = dcell[j];
        Delta F = flux_jacobian(prim[j], no, gas, dj);
        const double ar = f.area;
        F.rho *= ar;
        F.mx *= ar;
        F.my *= ar;
        F.mz *= ar;
        F.E *= ar;
        const double lc = lambda_c[cf.face];
        const double inv = 1.0 / diagv[c];
        acc.rho -= (0.5 * (F.rho - omega_ov * lc * dj.rho)) * inv;
        acc.mx -= (0.5 * (F.mx - omega_ov * lc * dj.mx)) * inv;
        acc.my -= (0.5 * (F.my - omega_ov * lc * dj.my)) * inv;
        acc.mz -= (0.5 * (F.mz - omega_ov * lc * dj.mz)) * inv;
        acc.E -= (0.5 * (F.E - omega_ov * lc * dj.E)) * inv;
      }
      dcell[c] = acc;
    };

    if (line_mode) {
      // The forward/backward line solves retain inter-line dependencies.
      for (int i = 0; i < lnx; ++i) solve_line(i, dstar, true);
      for (int i = lnx - 1; i >= 0; --i) solve_line(i, dcell, false);
    } else if (tile_wavefront) {
      auto sweep_item = [&](int stage, std::size_t item) {
        const int tile_i = static_cast<int>(item %
                                            static_cast<std::size_t>(tiles_x));
        const int tile_j = static_cast<int>(item /
                                            static_cast<std::size_t>(tiles_x));
        const int i_begin = tile_i * sweep_tile_width;
        const int i_end = std::min(tile_nx, i_begin + sweep_tile_width);
        const int j_begin = tile_j * sweep_tile_height;
        const int j_end = std::min(tile_ny, j_begin + sweep_tile_height);
        if (stage == 0) {
          for (int j = j_begin; j < j_end; ++j)
            for (int i = i_begin; i < i_end; ++i)
              forward_point_cell(static_cast<std::size_t>(i) +
                                 static_cast<std::size_t>(tile_nx) * j);
        } else {
          for (int j = j_end; j-- > j_begin;)
            for (int i = i_end; i-- > i_begin;)
              backward_point_cell(static_cast<std::size_t>(i) +
                                  static_cast<std::size_t>(tile_nx) * j);
        }
      };
      detail::parallel_two_wavefronts(forward_schedule, backward_schedule,
                                      threads, 2, sweep_item);
    } else {
      for (std::size_t c = 0; c < nc; ++c) forward_point_cell(c);
      for (std::size_t rev = nc; rev-- > 0;) backward_point_cell(rev);
    }

    // Update-magnitude cap: keep every conserved component's change below
    // `cap` relative to a physical scale for that component (momentum by
    // rho*(|u|+a), not by the component itself, so quiescent components with
    // u_k=0 are not spuriously binding), during the initial transient.  The
    // binding cell sets alpha.  No state clipping is applied.
    const double cap = (rep.steps < 400) ? 0.5 : 2.0;
    double alpha_cap = 1.0;
    if (parallel_cells) {
      detail::parallel_chunks(
          nc, 512, threads,
          [&prim, &states, &dcell, &cell_alpha, cap](
              std::size_t begin, std::size_t end) {
            for (std::size_t c = begin; c < end; ++c) {
              const Prim& w = prim[c];
              const double qmag =
                  std::sqrt(w.u * w.u + w.v * w.v + w.w * w.w);
              const double uscale = std::fmax(qmag, w.a);
              const double s[5] = {std::fabs(states[c].rho), w.rho * uscale,
                                   w.rho * uscale, w.rho * uscale,
                                   std::fabs(states[c].rho_E)};
              const double d[5] = {dcell[c].rho, dcell[c].mx, dcell[c].my,
                                   dcell[c].mz, dcell[c].E};
              double cell_min = 1.0;
              for (int k = 0; k < 5; ++k) {
                const double a =
                    std::fabs(d[k]) / std::fmax(s[k], 1e-300);
                if (a > 0.0) cell_min = std::fmin(cell_min, cap / a);
              }
              cell_alpha[c] = cell_min;
            }
          });
      for (std::size_t c = 0; c < nc; ++c)
        alpha_cap = std::fmin(alpha_cap, cell_alpha[c]);
    } else {
      for (std::size_t c = 0; c < nc; ++c) {
        const Prim& w = prim[c];
        const double qmag = std::sqrt(w.u * w.u + w.v * w.v + w.w * w.w);
        const double uscale = std::fmax(qmag, w.a);
        const double s[5] = {std::fabs(states[c].rho), w.rho * uscale,
                             w.rho * uscale, w.rho * uscale,
                             std::fabs(states[c].rho_E)};
        const double d[5] = {dcell[c].rho, dcell[c].mx, dcell[c].my,
                             dcell[c].mz, dcell[c].E};
        for (int k = 0; k < 5; ++k) {
          const double a = std::fabs(d[k]) / std::fmax(s[k], 1e-300);
          if (a > 0.0) alpha_cap = std::fmin(alpha_cap, cap / a);
        }
      }
    }
    alpha_cap = std::fmax(0.0, std::fmin(1.0, alpha_cap));

    // Under-relaxed update with a positivity line search (no clipping).
    double omega = alpha_cap;
    bool ok = false;
    for (int attempt = 0; attempt < 14; ++attempt) {
      auto make_trial = [&](std::size_t c) {
        trial[c].rho = states[c].rho + omega * dcell[c].rho;
        trial[c].rho_u = states[c].rho_u + omega * dcell[c].mx;
        trial[c].rho_v = states[c].rho_v + omega * dcell[c].my;
        trial[c].rho_w = states[c].rho_w + omega * dcell[c].mz;
        trial[c].rho_E = states[c].rho_E + omega * dcell[c].E;
      };
      if (parallel_cells) {
        detail::parallel_chunks(nc, 512, threads,
                                [&make_trial](std::size_t begin,
                                              std::size_t end) {
                                  for (std::size_t c = begin; c < end; ++c)
                                    make_trial(c);
                                });
      } else {
        for (std::size_t c = 0; c < nc; ++c) make_trial(c);
      }
      if (admissible(trial, gas)) {
        ok = true;
        break;
      }
      omega *= 0.5;
    }
    if (!ok) {
      if (dbg_every > 0) {
        double dmax = 0.0;
        bool finite = true;
        for (std::size_t c = 0; c < nc; ++c) {
          const Delta& d = dcell[c];
          const double vals[5] = {d.rho, d.mx, d.my, d.mz, d.E};
          for (int k = 0; k < 5; ++k) {
            const double a = std::fabs(vals[k]);
            if (!std::isfinite(vals[k])) finite = false;
            dmax = std::fmax(dmax, a);
          }
        }
        std::fprintf(stderr,
                     "LU-SGS abort step=%lld dmax=%.6g finite=%d "
                     "diag_min=%.6g diag_max=%.6g cfl=%.3g\n",
                     rep.steps, dmax, finite ? 1 : 0,
                     *std::min_element(diagv.begin(), diagv.end()),
                     *std::max_element(diagv.begin(), diagv.end()), cfl);
      }
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail =
          "implicit update has no admissible under-relaxation";
      break;
    }

    try {
      Rnext = op.residual(trial, diag);
    } catch (const S5Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail = std::string("implicit post-step residual: ") + e.what();
      break;
    } catch (const s3::S3Error& e) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail =
          std::string("implicit post-step residual (S3): ") + e.what();
      break;
    }
    // Commit only after a successful residual evaluation. Both old buffers
    // become scratch for the next step; an abort never mutates the last state.
    states.swap(trial);
    R.swap(Rnext);
    ++rep.steps;
    norm = residual_norm(mesh, R);
    const double ratio = norm / rep.residual0;

    if (dbg_every > 0 && rep.steps % dbg_every == 0) {
      std::fprintf(stderr, "LU-SGS step=%lld ratio=%.6g omega=%.3g cfl=%.3g\n",
                   rep.steps, ratio, omega, cfl);
      if (std::getenv("S5_STEADY_COMP") != nullptr) {
        double sm = 0.0, sx = 0.0, sy = 0.0, sz = 0.0, se = 0.0;
        for (std::size_t c = 0; c < nc; ++c) {
          const double v = mesh.volume[c];
          const double inv = mesh.inv_volume[c];
          const s2::Flux& q = R[c];
          sm += v * (q.mass * inv) * (q.mass * inv);
          sx += v * (q.mx * inv) * (q.mx * inv);
          sy += v * (q.my * inv) * (q.my * inv);
          sz += v * (q.mz * inv) * (q.mz * inv);
          se += v * (q.energy * inv) * (q.energy * inv);
        }
        std::fprintf(stderr,
                     "  comp m=%.4g x=%.4g y=%.4g z=%.4g E=%.4g\n",
                     std::sqrt(sm), std::sqrt(sx), std::sqrt(sy),
                     std::sqrt(sz), std::sqrt(se));
      }
      if (std::getenv("S5_STEADY_WHERE") != nullptr) {
        std::vector<std::pair<double, long long>> top;
        top.reserve(nc);
        for (std::size_t c = 0; c < nc; ++c) {
          const double v = std::fmax(1e-300, mesh.volume[c]);
          const s2::Flux& q = R[c];
          const double m = std::fabs(q.mass) + std::fabs(q.mx) + std::fabs(q.my) +
                           std::fabs(q.mz) + std::fabs(q.energy);
          top.push_back(std::make_pair(m / v, (long long)c));
        }
        std::partial_sort(top.begin(), top.begin() + 5, top.end(),
                          std::greater<std::pair<double, long long>>());
        std::fprintf(stderr, "  top:");
        for (int k = 0; k < 5; ++k) {
          const long long ci = top[k].second;
          std::fprintf(stderr, " [%.3g@x=%.4f,y=%.5f]", top[k].first,
                       mesh.centroid[3 * ci + 0], mesh.centroid[3 * ci + 1]);
        }
        std::fprintf(stderr, "\n");
      }
    }
    if (control.residual_tol > 0.0 && ratio <= control.residual_tol) {
      rep.converged = true;
      break;
    }
    // Stagnation guard: an approximate Jacobian may stop decreasing; record
    // the plateau honestly instead of burning the whole step cap.  The initial
    // physical transient grows the residual, so only a sustained absence of a
    // new best ratio counts as stagnation.
    if (ratio < 0.999 * best_ratio) {
      best_ratio = ratio;
      stagnant = 0;
    } else {
      ++stagnant;
    }
    prev_ratio = ratio;
    if (stagnant >= 100000) break;
    // Adapt the pseudo-time CFL.  The initial uniform-freestream transient
    // needs a modest CFL (a large step overshoots and the Upwind4 face
    // reconstruction then produces an inadmissible state), so the ramp is held
    // back until the residual has fallen well below its peak; after that the
    // pseudo-time term is dropped (cfl -> cfl_max) and the LU-SGS implicit
    // operator does the work.  A sharp residual growth halves the CFL.
    peak_ratio = std::fmax(peak_ratio, ratio);
    if (ratio > 2.0 * prev_ratio)
      cfl = std::fmax(0.05, 0.5 * cfl);
    else if (ratio < 0.15 * peak_ratio && cfl < cfl_max)
      cfl = std::fmin(cfl_max, 2.0 * cfl);
    prev_prev_ratio = ratio;
  }

  rep.residual_final = norm;
  rep.final_time = 0.0;  // pseudo-time
  rep.walltime = std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - t0)
                     .count();
  return rep;
}

}  // namespace s5
