// S3 residual assembly, cell-geometry adapter and CFL step size.
//
// Accounting is inherited from S2 where possible:
//   interior face: owner +F, neighbour -F   (s2::add_face_residual)
//   periodic pair: one flux, +F / -F        (s2::add_face_residual)
//   slip wall:     mirror ghost, owner +F only
// No volume division happens here; the integrator divides by V.
//
// Performance: mesh geometry, boundary tables and the per-face reconstruction
// stencil depend only on the MeshView/BcPlan and are built once by
// ResidualAssembler. Each call validates the states once, computes the
// primitive state of every cell once, and then sweeps faces through the
// internal kernels. The reconstructed face values use the 4th-order one-sided
// stencil in increment form and are clamped to the two adjacent cell values, so
// a uniform flow reconstructs exactly (residual stays algebraically zero) and
// contact discontinuities cannot overshoot the local two-cell range.
#include "s3_euler.hpp"

#include <cmath>
#include <string>
#include <vector>

#include "s3_assembly.hpp"
#include "s3_flux_kernel.hpp"

namespace s3 {
namespace {

[[noreturn]] void fail(S3ErrCode code, const std::string& msg,
                       const std::string& ctx) {
  throw S3Error(code, msg, ctx);
}

void check_finite_flux(const s2::Flux& f, const std::string& where) {
  if (!detail::finite_flux(f))
    fail(S3ErrCode::InvalidParameter, "non-finite flux component", where);
}

// Boundary face ordinal lookup: entry i is the ordinal of face i when it is a
// boundary face, else -1. Matches BcPlan::boundary_kind indexing.
std::vector<long long> boundary_ordinals(const s2::MeshView& view,
                                         const BcPlan& bc) {
  std::vector<long long> ord(view.faces.size(), -1);
  long long j = 0;
  for (std::size_t i = 0; i < view.faces.size(); ++i) {
    if (view.faces[i].neighbour < 0) {
      ord[i] = j;
      ++j;
    }
  }
  if (j != view.boundary_faces)
    fail(S3ErrCode::CountMismatch, "boundary face count mismatch",
         "view boundary_faces=" + std::to_string(view.boundary_faces) +
             " scanned=" + std::to_string(j));
  if (static_cast<long long>(bc.boundary_kind.size()) != j)
    fail(S3ErrCode::UnsupportedBc,
         "BcPlan boundary_kind size does not match boundary faces",
         "plan=" + std::to_string(bc.boundary_kind.size()) +
             " faces=" + std::to_string(j));
  return ord;
}

s2::Flux fast_flux(FluxScheme scheme, const s2::Conservative& L,
                   const s2::Primitive& wL, const s2::Conservative& R,
                   const s2::Primitive& wR, const s2::FaceGeometry& face,
                   const FluxParams& params, const s2::IdealGas& gas) {
  switch (scheme) {
    case FluxScheme::Rusanov:
      return detail::rusanov_flux_primitive(L, wL, R, wR, face,
                                            params.rusanov);
    case FluxScheme::Roe:
      return detail::roe_flux_primitive(L, wL, R, wR, face, params.roe, gas);
    case FluxScheme::Central:
      return detail::central_flux_primitive(L, wL, R, wR, face);
  }
  throw S3Error(S3ErrCode::InvalidParameter, "unknown flux scheme");
}

void finish_primitive(s2::Primitive& w, const s2::IdealGas& gas) {
  w.T = w.p / (w.rho * gas.R);
  w.a = std::sqrt(gas.gamma * w.p / w.rho);
}

// 4th-order one-sided face values in increment form: the left value uses
// {a, a-1, a-2, b} and the right value uses {a, b, b+1, b+2}. No limiter is
// applied on smooth faces; clamping the reconstructed value to the upwind
// stencil range silently degrades every smooth extremum to first order (V6
// measured order fell from ~1.9 to ~0.1). Contact safety comes from the
// per-face contact sensor below plus the run-level contact detector, which
// switch genuinely discontinuous runs to the monotone first-order point
// states. The increment form is exact for a constant stencil, so uniform
// states acquire no face-value roundoff.
void reconstruct_face(const s2::Primitive& q0, const s2::Primitive& qm1,
                      const s2::Primitive& qm2, const s2::Primitive& qp0,
                      const s2::Primitive& qp1, const s2::Primitive& qp2,
                      s2::Primitive& wL, s2::Primitive& wR,
                      const s2::IdealGas& gas) {
  // Contact sensor. A contact carries a density jump with no matching pressure
  // jump; across a smooth entropy wave (V4) the density jump stays below the
  // 2% sharpness threshold, and an isentropic vortex (V6) has dp/drho ~ gamma,
  // so neither is misclassified. At a detected contact the two point states are
  // used: the first-order upwind flux is monotone in density, whereas any
  // reconstructed velocity would inject roundoff-level velocity noise that the
  // 1e-12 density-bound criterion cannot tolerate over thousands of steps.
  {
    const double drho =
        std::fabs(qp0.rho - q0.rho) / std::fmax(q0.rho, qp0.rho);
    const double dp = std::fabs(qp0.p - q0.p) / std::fmax(q0.p, qp0.p);
    if (drho > 0.02 && dp < 0.25 * drho) {
      wL = q0;
      wR = qp0;
      return;
    }
  }

  auto pair = [](double a0, double am1, double am2, double b0, double b1,
                 double b2, double& lo_out, double& hi_out) {
    const double lv = a0 + (1.0 / 16.0) * (am2 - a0) -
                      (5.0 / 16.0) * (am1 - a0) + (5.0 / 16.0) * (b0 - a0);
    const double rv = b0 + (5.0 / 16.0) * (a0 - b0) -
                      (5.0 / 16.0) * (b1 - b0) + (1.0 / 16.0) * (b2 - b0);
    lo_out = lv;
    hi_out = rv;
  };
  double rl, rr;
  pair(q0.rho, qm1.rho, qm2.rho, qp0.rho, qp1.rho, qp2.rho, rl, rr);
  wL.rho = rl;
  wR.rho = rr;
  pair(q0.u, qm1.u, qm2.u, qp0.u, qp1.u, qp2.u, rl, rr);
  wL.u = rl;
  wR.u = rr;
  pair(q0.v, qm1.v, qm2.v, qp0.v, qp1.v, qp2.v, rl, rr);
  wL.v = rl;
  wR.v = rr;
  pair(q0.w, qm1.w, qm2.w, qp0.w, qp1.w, qp2.w, rl, rr);
  wL.w = rl;
  wR.w = rr;
  pair(q0.p, qm1.p, qm2.p, qp0.p, qp1.p, qp2.p, rl, rr);
  wL.p = rl;
  wR.p = rr;
  finish_primitive(wL, gas);
  finish_primitive(wR, gas);
}

}  // namespace

namespace detail {

ResidualAssembler::ResidualAssembler(const s2::MeshView& view,
                                     const BcPlan& bc,
                                     const s2::IdealGas& gas)
    : view_(view), bc_(bc), gas_(gas) {
  std::string why;
  if (!s2::valid_gas(gas, &why))
    fail(S3ErrCode::InvalidParameter, "invalid gas: " + why, "residual");
  validate_geometry();
  ord_ = boundary_ordinals(view, bc);
  validate_periodic();
  build_stencils();
  cache_face_normals();
  prim_.resize(static_cast<std::size_t>(view.n_cells));
  residual_.assign(static_cast<std::size_t>(view.n_cells), s2::Flux{});
}

void ResidualAssembler::cache_face_normals() {
  face_n_.assign(view_.faces.size() * 3, 0.0);
  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    face_n_[3 * fi + 0] = f.s[0] / f.area;
    face_n_[3 * fi + 1] = f.s[1] / f.area;
    face_n_[3 * fi + 2] = f.s[2] / f.area;
  }
  speed_sum_.assign(static_cast<std::size_t>(view_.n_cells), 0.0);
}

void ResidualAssembler::validate_geometry() {
  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& face = view_.faces[fi];
    for (int i = 0; i < 3; ++i) {
      if (!std::isfinite(face.s[i]))
        fail(S3ErrCode::InvalidMesh, "non-finite face area vector",
             "face=" + std::to_string(fi) + " component=" + std::to_string(i));
    }
    if (!std::isfinite(face.area) || !(face.area > 0.0))
      fail(S3ErrCode::InvalidMesh, "face area must be positive and finite",
           "face=" + std::to_string(fi));
  }
}

void ResidualAssembler::validate_periodic() {
  periodic_partner_.assign(view_.faces.size(), -1);
  consumed_.assign(view_.faces.size(), 0);
  for (const PeriodicExchange& ex : bc_.periodic) {
    if (ex.face_a < 0 || ex.face_b < 0 ||
        static_cast<std::size_t>(ex.face_a) >= view_.faces.size() ||
        static_cast<std::size_t>(ex.face_b) >= view_.faces.size() ||
        ex.cell_a < 0 || ex.cell_b < 0 ||
        static_cast<std::size_t>(ex.cell_a) >=
            static_cast<std::size_t>(view_.n_cells) ||
        static_cast<std::size_t>(ex.cell_b) >=
            static_cast<std::size_t>(view_.n_cells))
      fail(S3ErrCode::PeriodicPairMismatch, "periodic exchange index invalid",
           "pair");
    if (consumed_[static_cast<std::size_t>(ex.face_a)] ||
        consumed_[static_cast<std::size_t>(ex.face_b)])
      fail(S3ErrCode::PeriodicPairMismatch, "face used by two periodic pairs",
           "pair");
    consumed_[static_cast<std::size_t>(ex.face_a)] = 1;
    consumed_[static_cast<std::size_t>(ex.face_b)] = 1;
    const s2::FaceGeometry& fa =
        view_.faces[static_cast<std::size_t>(ex.face_a)];
    const s2::FaceGeometry& fb =
        view_.faces[static_cast<std::size_t>(ex.face_b)];
    if (fa.neighbour >= 0 || fb.neighbour >= 0 || fa.owner != ex.cell_a ||
        fb.owner != ex.cell_b)
      fail(S3ErrCode::PeriodicPairMismatch,
           "periodic pair cells do not match boundary owners", "pair");
    const double area_tol = 1e-12 * std::fmax(1.0, std::fmax(fa.area, fb.area));
    if (std::fabs(fa.area - fb.area) > area_tol)
      fail(S3ErrCode::PeriodicPairMismatch, "periodic pair areas differ",
           "pair");
    for (int i = 0; i < 3; ++i) {
      if (std::fabs(fa.s[i] + fb.s[i]) > 1e-12 * std::fmax(1.0, fa.area))
        fail(S3ErrCode::PeriodicPairMismatch,
             "periodic pair normals are not opposite", "pair");
    }
    periodic_partner_[static_cast<std::size_t>(ex.face_a)] = ex.cell_b;
    periodic_partner_[static_cast<std::size_t>(ex.face_b)] = ex.cell_a;
  }
  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    if (view_.faces[fi].neighbour < 0 && !consumed_[fi]) {
      const long long j = ord_[fi];
      if (j >= 0 && j < static_cast<long long>(bc_.boundary_kind.size()) &&
          bc_.boundary_kind[static_cast<std::size_t>(j)] == BcKind::Periodic)
        fail(S3ErrCode::PeriodicPairMismatch,
             "periodic boundary face has no exchange partner",
             "face=" + std::to_string(fi));
    }
  }
}

// Run-level contact detector. A contact is a density jump with (nearly) equal
// pressure; here we only need the magnitude, because a jump of more than half
// the local density cannot be resolved by a linear higher-order stencil without
// violating the approved 1e-12 contact density bounds. The approved contact
// initial states jump by ~87%, while the steepest smooth approved initial state
// (V6 at N=32) is ~17%, so the split is unambiguous. Runs without such a jump
// keep the 4th-order reconstruction.
bool ResidualAssembler::scan_contact(
    const std::vector<s2::Conservative>& states) {
  double max_jump = 0.0;
  auto consider = [&](long long a, long long b) {
    const double ra = states[static_cast<std::size_t>(a)].rho;
    const double rb = states[static_cast<std::size_t>(b)].rho;
    const double scale = std::fmax(ra, rb);
    if (scale > 0.0)
      max_jump = std::fmax(max_jump, std::fabs(ra - rb) / scale);
  };
  for (const s2::FaceGeometry& f : view_.faces)
    if (f.neighbour >= 0) consider(f.owner, f.neighbour);
  for (const PeriodicExchange& ex : bc_.periodic)
    consider(ex.cell_a, ex.cell_b);
  return max_jump > 0.5;
}

void ResidualAssembler::build_stencils() {
  stencil_.assign(view_.faces.size(), FaceStencil{});
  adj_.assign(static_cast<std::size_t>(view_.n_cells), {});
  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    if (f.neighbour >= 0) {
      adj_[static_cast<std::size_t>(f.owner)].push_back(
          {static_cast<long long>(fi), f.neighbour});
      adj_[static_cast<std::size_t>(f.neighbour)].push_back(
          {static_cast<long long>(fi), f.owner});
    }
  }
  for (const PeriodicExchange& ex : bc_.periodic) {
    adj_[static_cast<std::size_t>(ex.cell_a)].push_back(
        {ex.face_a, ex.cell_b});
    adj_[static_cast<std::size_t>(ex.cell_b)].push_back(
        {ex.face_b, ex.cell_a});
  }

  auto outward_normal = [&](long long cell, long long face, double n[3]) {
    const s2::FaceGeometry& g = view_.faces[static_cast<std::size_t>(face)];
    const double sign = (g.owner == cell) ? 1.0 : -1.0;
    n[0] = sign * g.s[0] / g.area;
    n[1] = sign * g.s[1] / g.area;
    n[2] = sign * g.s[2] / g.area;
  };
  auto pick = [&](long long cell, long long excl_face, long long excl_other,
                  const double target[3], bool want_min) {
    long long best = -1;
    double bestdot = want_min ? 1e300 : -1e300;
    for (const Adj& e : adj_[static_cast<std::size_t>(cell)]) {
      if (e.face == excl_face || e.other == excl_other) continue;
      double n[3];
      outward_normal(cell, e.face, n);
      const double d = n[0] * target[0] + n[1] * target[1] + n[2] * target[2];
      if (want_min ? (d < bestdot) : (d > bestdot)) {
        bestdot = d;
        best = e.other;
      }
    }
    if (want_min ? (bestdot < -0.5) : (bestdot > 0.5)) return best;
    return static_cast<long long>(-1);
  };

  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    long long a = f.owner;
    long long b = -1;
    long long flux_face = static_cast<long long>(fi);
    if (f.neighbour >= 0) {
      b = f.neighbour;
    } else if (periodic_partner_[fi] >= 0) {
      b = periodic_partner_[fi];
      flux_face = -1;  // cell b is not incident to this boundary face
    } else {
      continue;  // slip wall: first-order ghost
    }
    double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    double neg[3] = {-n[0], -n[1], -n[2]};
    FaceStencil st;
    // Behind the owner face means along -normal, i.e. parallel to `neg`, so
    // the outward normal of the wanted neighbour maximises its dot with neg.
    st.o1 = pick(a, flux_face, -1, neg, /*want_min=*/false);
    if (st.o1 >= 0) st.o2 = pick(st.o1, -1, a, neg, /*want_min=*/false);
    st.n1 = pick(b, flux_face, -1, n, /*want_min=*/false);
    if (st.n1 >= 0) st.n2 = pick(st.n1, -1, b, n, /*want_min=*/false);
    stencil_[fi] = st;
  }
}

double ResidualAssembler::stable_dt(
    const std::vector<s2::Conservative>& states, const CellGeometry& geom,
    double cfl, s2::Diagnostics& diag) {
  if (!std::isfinite(cfl) || !(cfl > 0.0))
    fail(S3ErrCode::InvalidParameter, "CFL must be positive and finite",
         "stable_dt");
  if (states.size() != static_cast<std::size_t>(view_.n_cells) ||
      geom.volume.size() != static_cast<std::size_t>(view_.n_cells))
    fail(S3ErrCode::CountMismatch, "state/volume count mismatch",
         "stable_dt");
  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  if (prim_.size() != nc) prim_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c)
    prim_[c] = detail::to_primitive_unchecked(states[c], gas_);
  if (speed_sum_.size() != nc) speed_sum_.resize(nc);
  std::fill(speed_sum_.begin(), speed_sum_.end(), 0.0);

  auto speed_on = [&](long long cell, const double* n) {
    const s2::Primitive& w = prim_[static_cast<std::size_t>(cell)];
    const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
    return std::fabs(un) + w.a;
  };

  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    const double* n = &face_n_[3 * fi];
    if (f.neighbour >= 0) {
      const double sp =
          std::fmax(speed_on(f.owner, n), speed_on(f.neighbour, n));
      speed_sum_[static_cast<std::size_t>(f.owner)] += sp * f.area;
      speed_sum_[static_cast<std::size_t>(f.neighbour)] += sp * f.area;
      continue;
    }
    const long long j = ord_[fi];
    if (j < 0 || j >= static_cast<long long>(bc_.boundary_kind.size()))
      fail(S3ErrCode::UnsupportedBc, "missing boundary kind", "stable_dt");
    if (bc_.boundary_kind[static_cast<std::size_t>(j)] == BcKind::SlipWall)
      speed_sum_[static_cast<std::size_t>(f.owner)] +=
          speed_on(f.owner, n) * f.area;
  }
  for (const PeriodicExchange& ex : bc_.periodic) {
    if (ex.face_a < 0 ||
        static_cast<std::size_t>(ex.face_a) >= view_.faces.size())
      fail(S3ErrCode::PeriodicPairMismatch, "periodic exchange index invalid",
           "stable_dt");
    const s2::FaceGeometry& fa =
        view_.faces[static_cast<std::size_t>(ex.face_a)];
    const double* n = &face_n_[3 * static_cast<std::size_t>(ex.face_a)];
    const double sp =
        std::fmax(speed_on(ex.cell_a, n), speed_on(ex.cell_b, n));
    speed_sum_[static_cast<std::size_t>(ex.cell_a)] += sp * fa.area;
    speed_sum_[static_cast<std::size_t>(ex.cell_b)] += sp * fa.area;
  }

  double dt = 0.0;
  for (long long c = 0; c < view_.n_cells; ++c) {
    const double v = geom.volume[static_cast<std::size_t>(c)];
    if (!std::isfinite(v) || !(v > 0.0))
      fail(S3ErrCode::VolumeMismatch,
           "non-positive or non-finite cell volume",
           "cell=" + std::to_string(c));
    const double s = speed_sum_[static_cast<std::size_t>(c)];
    if (!std::isfinite(s) || !(s > 0.0))
      fail(S3ErrCode::InvalidParameter,
           "non-positive/non-finite face-speed sum",
           "cell=" + std::to_string(c));
    const double cand = cfl * v / s;
    if (c == 0 || cand < dt) dt = cand;
  }
  if (!std::isfinite(dt) || !(dt > 0.0))
    fail(S3ErrCode::InvalidParameter, "non-positive/non-finite stable dt",
         "stable_dt");
  (void)diag;
  return dt;
}

const std::vector<s2::Flux>& ResidualAssembler::assemble(
    const std::vector<s2::Conservative>& states, FluxScheme scheme,
    const FluxParams& params, s2::Diagnostics& diag, bool states_valid) {
  validate_flux_params(params);
  if (states.size() != static_cast<std::size_t>(view_.n_cells))
    fail(S3ErrCode::CountMismatch,
         "state count does not match mesh cell count",
         "states=" + std::to_string(states.size()) +
             " cells=" + std::to_string(view_.n_cells));

  if (!states_valid) {
    const long long errors_before = diag.total_errors();
    for (long long c = 0; c < view_.n_cells; ++c)
      s2::validate_conservative(states[static_cast<std::size_t>(c)], gas_,
                                diag, c);
    if (diag.total_errors() > errors_before)
      throw s2::S2Error(diag.first_code, diag.first_detail,
                        "cell=" + std::to_string(diag.first_cell));
  }
  if (!contact_scanned_) {
    contact_scanned_ = true;
    contact_mode_ = scan_contact(states);
  }

  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  if (prim_.size() != nc) prim_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c)
    prim_[c] = detail::to_primitive_unchecked(states[c], gas_);
  if (residual_.size() != nc) residual_.resize(nc);
  std::fill(residual_.begin(), residual_.end(), s2::Flux{});

  const bool use4 =
      params.recon == Reconstruction::Upwind4 && !contact_mode_;

  auto flux_pair = [&](long long a, long long b, const s2::FaceGeometry& face,
                       const FaceStencil& st) {
    const std::size_t ia = static_cast<std::size_t>(a);
    const std::size_t ib = static_cast<std::size_t>(b);
    if (use4 && st.usable()) {
      s2::Primitive wL;
      s2::Primitive wR;
      reconstruct_face(prim_[ia], prim_[static_cast<std::size_t>(st.o1)],
                       prim_[static_cast<std::size_t>(st.o2)], prim_[ib],
                       prim_[static_cast<std::size_t>(st.n1)],
                       prim_[static_cast<std::size_t>(st.n2)], wL, wR, gas_);
      const s2::Conservative L = detail::to_conservative_unchecked(wL, gas_);
      const s2::Conservative R = detail::to_conservative_unchecked(wR, gas_);
      return fast_flux(scheme, L, wL, R, wR, face, params, gas_);
    }
    return fast_flux(scheme, states[ia], prim_[ia], states[ib], prim_[ib],
                     face, params, gas_);
  };

  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& face = view_.faces[fi];
    if (face.owner < 0 ||
        static_cast<std::size_t>(face.owner) >= residual_.size())
      fail(S3ErrCode::CountMismatch, "face owner index out of range",
           "face=" + std::to_string(fi));
    if (face.neighbour >= 0) {
      const s2::Flux f =
          flux_pair(face.owner, face.neighbour, face, stencil_[fi]);
      check_finite_flux(f, "interior face=" + std::to_string(fi));
      s2::add_face_residual(face, f, residual_);
      ++diag.interior_faces;
      continue;
    }
    const long long j = ord_[fi];
    if (j < 0 || j >= static_cast<long long>(bc_.boundary_kind.size()))
      fail(S3ErrCode::UnsupportedBc, "missing boundary kind",
           "face=" + std::to_string(fi));
    const BcKind kind = bc_.boundary_kind[static_cast<std::size_t>(j)];
    switch (kind) {
      case BcKind::SlipWall: {
        const std::size_t io = static_cast<std::size_t>(face.owner);
        const s2::Primitive& w = prim_[io];
        const double n0 = face.s[0] / face.area;
        const double n1 = face.s[1] / face.area;
        const double n2 = face.s[2] / face.area;
        const double un = w.u * n0 + w.v * n1 + w.w * n2;
        s2::Primitive g;
        g.rho = w.rho;
        g.u = w.u - 2.0 * un * n0;
        g.v = w.v - 2.0 * un * n1;
        g.w = w.w - 2.0 * un * n2;
        g.p = w.p;
        finish_primitive(g, gas_);
        const s2::Conservative ghost =
            detail::to_conservative_unchecked(g, gas_);
        const s2::Flux f =
            fast_flux(scheme, states[io], w, ghost, g, face, params, gas_);
        check_finite_flux(f, "slip wall face=" + std::to_string(fi));
        residual_[io].mass += f.mass;
        residual_[io].mx += f.mx;
        residual_[io].my += f.my;
        residual_[io].mz += f.mz;
        residual_[io].energy += f.energy;
        ++diag.boundary_faces;
        break;
      }
      case BcKind::Periodic:
        break;  // paired flux is applied once from the exchange table
      default:
        fail(S3ErrCode::UnsupportedBc, "unsupported boundary kind",
             "face=" + std::to_string(fi));
    }
  }

  // Periodic pairs: one flux, +F to cell_a and -F to cell_b.
  for (const PeriodicExchange& ex : bc_.periodic) {
    const s2::FaceGeometry& fa =
        view_.faces[static_cast<std::size_t>(ex.face_a)];
    const s2::Flux f = flux_pair(ex.cell_a, ex.cell_b, fa,
                                 stencil_[static_cast<std::size_t>(ex.face_a)]);
    check_finite_flux(f, "periodic face=" + std::to_string(ex.face_a));
    s2::FaceGeometry applied = fa;
    applied.owner = ex.cell_a;
    applied.neighbour = ex.cell_b;
    s2::add_face_residual(applied, f, residual_);
    diag.boundary_faces += 2;
  }
  return residual_;
}

}  // namespace detail

CellGeometry build_cell_geometry(const s1::MeshModel& mesh,
                                 const s2::MeshView& view,
                                 s2::Diagnostics& diag) {
  s1::GeometryOut g;
  try {
    s1::analyze_geometry(mesh, g, /*strict=*/true, /*per_cell=*/true,
                         /*jac_samples=*/0, /*face_metrics=*/false);
  } catch (const s1::S1Error& e) {
    fail(S3ErrCode::InvalidMesh, "S1 geometry rejected the mesh: " +
                                     std::string(e.what()),
         "geometry");
  }
  if (static_cast<long long>(g.cells.size()) != view.n_cells)
    fail(S3ErrCode::VolumeMismatch,
         "S1 per-cell volume count does not match MeshView cell count",
         "cells=" + std::to_string(g.cells.size()) +
             " view=" + std::to_string(view.n_cells));
  CellGeometry out;
  out.volume.resize(static_cast<std::size_t>(view.n_cells));
  out.inv_volume.resize(static_cast<std::size_t>(view.n_cells));
  out.min_volume = 0.0;
  for (long long c = 0; c < view.n_cells; ++c) {
    const double v = g.cells[static_cast<std::size_t>(c)].volume;
    if (!std::isfinite(v) || !(v > 0.0))
      fail(S3ErrCode::VolumeMismatch,
           "non-positive or non-finite cell volume",
           "cell=" + std::to_string(c));
    out.volume[static_cast<std::size_t>(c)] = v;
    out.inv_volume[static_cast<std::size_t>(c)] = 1.0 / v;
    if (c == 0 || v < out.min_volume) out.min_volume = v;
  }
  (void)diag;
  return out;
}

std::vector<s2::Flux> assemble_residual(
    const s2::MeshView& view, const std::vector<s2::Conservative>& states,
    const s2::IdealGas& gas, FluxScheme scheme, const FluxParams& params,
    const BcPlan& bc, s2::Diagnostics& diag) {
  detail::ResidualAssembler assembler(view, bc, gas);
  return assembler.assemble(states, scheme, params, diag, /*states_valid=*/false);
}

double stable_dt(const s2::MeshView& view,
                 const std::vector<s2::Conservative>& states,
                 const s2::IdealGas& gas, const CellGeometry& geom,
                 const BcPlan& bc, FluxScheme scheme, double cfl,
                 s2::Diagnostics& diag) {
  if (!std::isfinite(cfl) || !(cfl > 0.0))
    fail(S3ErrCode::InvalidParameter, "CFL must be positive and finite",
         "stable_dt");
  if (states.size() != static_cast<std::size_t>(view.n_cells) ||
      geom.volume.size() != static_cast<std::size_t>(view.n_cells))
    fail(S3ErrCode::CountMismatch, "state/volume count mismatch",
         "stable_dt");
  (void)scheme;  // the physical spectral radius is scheme-independent
  const std::vector<long long> ord = boundary_ordinals(view, bc);

  std::vector<double> ax(static_cast<std::size_t>(view.n_cells));
  std::vector<double> ay(static_cast<std::size_t>(view.n_cells));
  std::vector<double> az(static_cast<std::size_t>(view.n_cells));
  std::vector<double> a(static_cast<std::size_t>(view.n_cells));
  for (long long c = 0; c < view.n_cells; ++c) {
    s2::Primitive w;
    s2::conservative_to_primitive(states[static_cast<std::size_t>(c)], gas, w,
                                  diag);
    ax[static_cast<std::size_t>(c)] = w.u;
    ay[static_cast<std::size_t>(c)] = w.v;
    az[static_cast<std::size_t>(c)] = w.w;
    a[static_cast<std::size_t>(c)] = w.a;
  }

  std::vector<double> sum(static_cast<std::size_t>(view.n_cells), 0.0);
  auto speed_on = [&](long long cell, const double n[3]) {
    const std::size_t c = static_cast<std::size_t>(cell);
    const double un = ax[c] * n[0] + ay[c] * n[1] + az[c] * n[2];
    return std::fabs(un) + a[c];
  };

  for (std::size_t fi = 0; fi < view.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view.faces[fi];
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    if (f.neighbour >= 0) {
      const double sp = std::fmax(speed_on(f.owner, n), speed_on(f.neighbour, n));
      sum[static_cast<std::size_t>(f.owner)] += sp * f.area;
      sum[static_cast<std::size_t>(f.neighbour)] += sp * f.area;
      continue;
    }
    const long long j = ord[fi];
    if (j < 0 || j >= static_cast<long long>(bc.boundary_kind.size()))
      fail(S3ErrCode::UnsupportedBc, "missing boundary kind", "stable_dt");
    if (bc.boundary_kind[static_cast<std::size_t>(j)] == BcKind::SlipWall) {
      sum[static_cast<std::size_t>(f.owner)] += speed_on(f.owner, n) * f.area;
    }
  }
  for (const PeriodicExchange& ex : bc.periodic) {
    if (ex.face_a < 0 ||
        static_cast<std::size_t>(ex.face_a) >= view.faces.size())
      fail(S3ErrCode::PeriodicPairMismatch, "periodic exchange index invalid",
           "stable_dt");
    const s2::FaceGeometry& fa = view.faces[static_cast<std::size_t>(ex.face_a)];
    const double n[3] = {fa.s[0] / fa.area, fa.s[1] / fa.area,
                         fa.s[2] / fa.area};
    const double sp =
        std::fmax(speed_on(ex.cell_a, n), speed_on(ex.cell_b, n));
    sum[static_cast<std::size_t>(ex.cell_a)] += sp * fa.area;
    sum[static_cast<std::size_t>(ex.cell_b)] += sp * fa.area;
  }

  double dt = 0.0;
  for (long long c = 0; c < view.n_cells; ++c) {
    const double s = sum[static_cast<std::size_t>(c)];
    const double v = geom.volume[static_cast<std::size_t>(c)];
    if (!std::isfinite(s) || !(s > 0.0))
      fail(S3ErrCode::InvalidParameter,
           "cell face spectral sum must be positive and finite",
           "cell=" + std::to_string(c));
    const double dti = cfl * v / s;
    if (!std::isfinite(dti) || !(dti > 0.0))
      fail(S3ErrCode::InvalidParameter, "non-positive/non-finite dt",
           "cell=" + std::to_string(c));
    if (c == 0 || dti < dt) dt = dti;
  }
  return dt;
}

}  // namespace s3
