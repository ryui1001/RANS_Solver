// S3 residual assembly, cell-geometry adapter and CFL step size.
//
// Accounting is inherited from S2 where possible:
//   interior face: owner +F, neighbour -F   (s2::add_face_residual)
//   periodic pair: one flux, +F / -F        (s2::add_face_residual)
//   slip wall:     mirror ghost, owner +F only
// No volume division happens here; the integrator divides by V.
#include "s3_euler.hpp"

#include <cmath>
#include <string>
#include <vector>

namespace s3 {
namespace {

[[noreturn]] void fail(S3ErrCode code, const std::string& msg,
                       const std::string& ctx) {
  throw S3Error(code, msg, ctx);
}

void check_finite_flux(const s2::Flux& f, const std::string& where) {
  const double v[5] = {f.mass, f.mx, f.my, f.mz, f.energy};
  for (int i = 0; i < 5; ++i)
    if (!std::isfinite(v[i]))
      fail(S3ErrCode::InvalidParameter, "non-finite flux component",
           where + " component=" + std::to_string(i));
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

s2::Conservative mirror_ghost(const s2::Conservative& owner,
                              const s2::FaceGeometry& face,
                              const s2::IdealGas& gas,
                              s2::Diagnostics& diag) {
  s2::Primitive w;
  s2::conservative_to_primitive(owner, gas, w, diag);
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
  s2::Conservative out;
  s2::primitive_to_conservative(g, gas, out, diag);
  return out;
}

}  // namespace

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
  validate_flux_params(params);
  if (states.size() != static_cast<std::size_t>(view.n_cells))
    fail(S3ErrCode::CountMismatch,
         "state count does not match mesh cell count",
         "states=" + std::to_string(states.size()) +
             " cells=" + std::to_string(view.n_cells));
  std::string why;
  if (!s2::valid_gas(gas, &why))
    fail(S3ErrCode::InvalidParameter, "invalid gas: " + why, "residual");

  // Validate every cell up front; throw for the first located failure.
  const long long errors_before = diag.total_errors();
  for (long long c = 0; c < view.n_cells; ++c)
    s2::validate_conservative(states[static_cast<std::size_t>(c)], gas, diag, c);
  if (diag.total_errors() > errors_before)
    throw s2::S2Error(diag.first_code, diag.first_detail,
                      "cell=" + std::to_string(diag.first_cell));

  const std::vector<long long> ord = boundary_ordinals(view, bc);

  std::vector<s2::Flux> residual(static_cast<std::size_t>(view.n_cells));
  for (std::size_t fi = 0; fi < view.faces.size(); ++fi) {
    const s2::FaceGeometry& face = view.faces[fi];
    if (face.owner < 0 ||
        static_cast<std::size_t>(face.owner) >= residual.size())
      fail(S3ErrCode::CountMismatch, "face owner index out of range",
           "face=" + std::to_string(fi));
    if (face.neighbour >= 0) {
      const s2::Conservative& L =
          states[static_cast<std::size_t>(face.owner)];
      const s2::Conservative& R =
          states[static_cast<std::size_t>(face.neighbour)];
      const s2::Flux f = numerical_flux(scheme, L, R, face, gas, params, diag);
      s2::add_face_residual(face, f, residual);
      ++diag.interior_faces;
      continue;
    }
    const long long j = ord[fi];
    if (j < 0 || j >= static_cast<long long>(bc.boundary_kind.size()))
      fail(S3ErrCode::UnsupportedBc, "missing boundary kind",
           "face=" + std::to_string(fi));
    const BcKind kind = bc.boundary_kind[static_cast<std::size_t>(j)];
    switch (kind) {
      case BcKind::SlipWall: {
        const s2::Conservative& U =
            states[static_cast<std::size_t>(face.owner)];
        const s2::Conservative ghost = mirror_ghost(U, face, gas, diag);
        const s2::Flux f =
            numerical_flux(scheme, U, ghost, face, gas, params, diag);
        residual[static_cast<std::size_t>(face.owner)].mass += f.mass;
        residual[static_cast<std::size_t>(face.owner)].mx += f.mx;
        residual[static_cast<std::size_t>(face.owner)].my += f.my;
        residual[static_cast<std::size_t>(face.owner)].mz += f.mz;
        residual[static_cast<std::size_t>(face.owner)].energy += f.energy;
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
  std::vector<char> consumed(view.faces.size(), 0);
  for (const PeriodicExchange& ex : bc.periodic) {
    if (ex.face_a < 0 || ex.face_b < 0 ||
        static_cast<std::size_t>(ex.face_a) >= view.faces.size() ||
        static_cast<std::size_t>(ex.face_b) >= view.faces.size() ||
        ex.cell_a < 0 || ex.cell_b < 0 ||
        static_cast<std::size_t>(ex.cell_a) >= residual.size() ||
        static_cast<std::size_t>(ex.cell_b) >= residual.size())
      fail(S3ErrCode::PeriodicPairMismatch, "periodic exchange index invalid",
           "pair");
    if (consumed[static_cast<std::size_t>(ex.face_a)] ||
        consumed[static_cast<std::size_t>(ex.face_b)])
      fail(S3ErrCode::PeriodicPairMismatch, "face used by two periodic pairs",
           "pair");
    consumed[static_cast<std::size_t>(ex.face_a)] = 1;
    consumed[static_cast<std::size_t>(ex.face_b)] = 1;
    const s2::FaceGeometry& fa = view.faces[static_cast<std::size_t>(ex.face_a)];
    const s2::FaceGeometry& fb = view.faces[static_cast<std::size_t>(ex.face_b)];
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
    const s2::Conservative& A =
        states[static_cast<std::size_t>(ex.cell_a)];
    const s2::Conservative& B =
        states[static_cast<std::size_t>(ex.cell_b)];
    const s2::Flux f = numerical_flux(scheme, A, B, fa, gas, params, diag);
    s2::FaceGeometry applied = fa;
    applied.owner = ex.cell_a;
    applied.neighbour = ex.cell_b;
    s2::add_face_residual(applied, f, residual);
    diag.boundary_faces += 2;
  }
  for (std::size_t fi = 0; fi < view.faces.size(); ++fi) {
    if (view.faces[fi].neighbour < 0 && !consumed[fi]) {
      const long long j = ord[fi];
      if (j >= 0 && j < static_cast<long long>(bc.boundary_kind.size()) &&
          bc.boundary_kind[static_cast<std::size_t>(j)] == BcKind::Periodic)
        fail(S3ErrCode::PeriodicPairMismatch,
             "periodic boundary face has no exchange partner",
             "face=" + std::to_string(fi));
    }
  }
  return residual;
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
