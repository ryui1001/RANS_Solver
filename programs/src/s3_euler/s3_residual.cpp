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
// internal kernels. The reconstructed face values use the unclamped 4th-order
// one-sided stencil in increment form, so a uniform flow reconstructs exactly
// (residual stays algebraically zero); contact discontinuities are handled by
// the per-face sensor in s3_reconstruct.hpp plus the run-level initial-state
// contact detector, never by clamping to the two adjacent cell values.
#include "s3_euler.hpp"

#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

#include "s3_assembly.hpp"
#include "s3_flux_kernel.hpp"
#include "s3_reconstruct.hpp"

namespace s3 {
namespace {

[[noreturn]] void fail(S3ErrCode code, const std::string& msg,
                       const std::string& ctx) {
  throw S3Error(code, msg, ctx);
}

// Thread count for the per-cell sweeps of the residual assembly (primitive
// conversion in assemble() and the primitive-gradient sweep in
// compute_primitive_gradients()). Those loops write one distinct element per
// iteration and only read immutable inputs, so they contain no reduction and
// the result is bitwise independent of the thread count. The face/residual
// sweep keeps its serial accumulation order, which *is* bitwise relevant.
//
// Default: 1 -> the historical serial behaviour, so the S3/S4 gate runs and the
// recorded checksums are unaffected. Override with the environment variable
// S3_THREADS=<n>; it is parsed once (function-local static), a malformed value
// falls back to 1, and the result is clamped to [1, hardware_concurrency].
// Deliberately not omp_get_max_threads()/OMP_NUM_THREADS, so an unrelated
// OpenMP-aware environment cannot change the numerical output. Without OpenMP
// (-fopenmp absent) the pragmas below are compiled out and this is serial.
int cell_threads() {
  static const int threads = [] {
    long long want = 1;
    if (const char* env = std::getenv("S3_THREADS")) {
      char* end = nullptr;
      errno = 0;
      const long long parsed = std::strtoll(env, &end, 10);
      if (end != env && errno == 0) want = parsed;
    }
    const unsigned hw = std::thread::hardware_concurrency();
    const long long upper = hw > 0 ? static_cast<long long>(hw) : 1LL;
    if (want < 1) want = 1;
    if (want > upper) want = upper;
    return static_cast<int>(want);
  }();
  return threads;
}

void check_finite_flux(const s2::Flux& f, const char* where, long long index) {
  const int comp = detail::first_nonfinite_flux_component(f);
  if (comp >= 0)
    fail(S3ErrCode::InvalidParameter,
         "non-finite flux component=" + std::to_string(comp) + " (" +
             detail::flux_component_name(comp) + ")",
         std::string(where) + std::to_string(index));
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
  // Zero-filled distance caches keep the face loop free of per-face emptiness
  // tests for callers without geometry (the S3 residual CLI). A zero distance
  // makes the MUSCL2 increment return the cell value bitwise, exactly as the
  // previous explicit 0.0 argument did.
  d_owner_.assign(view_.faces.size(), 0.0);
  d_same_.assign(view_.faces.size(), 0.0);
  d_periodic_.assign(bc_.periodic.size(), 0.0);
  prim_.resize(static_cast<std::size_t>(view.n_cells));
  residual_.assign(static_cast<std::size_t>(view.n_cells), s2::Flux{});
  threads_ = cell_threads();
}

ResidualAssembler::ResidualAssembler(const s2::MeshView& view,
                                     const BcPlan& bc,
                                     const s2::IdealGas& gas,
                                     const CellGeometry& geom)
    : ResidualAssembler(view, bc, gas) {
  geom_ = &geom;
  // Signed centroid distances depend only on geometry; building them here also
  // keeps the face loop free of per-face index arithmetic for every scheme.
  build_face_distances();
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

// Initial-state-only contact detector (the run-level details live in
// s3_reconstruct.hpp). Called once, before the first assembly.
bool ResidualAssembler::scan_contact(
    const std::vector<s2::Conservative>& states) {
  return detail::scan_contact(view_, bc_, states);
}

void ResidualAssembler::build_stencils() {
  stencil_.assign(view_.faces.size(), FaceStencil{});
  adj_.assign(static_cast<std::size_t>(view_.n_cells), {});
  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    if (f.neighbour >= 0) {
      adj_[static_cast<std::size_t>(f.owner)].push_back(
          {static_cast<long long>(fi), f.neighbour,
           static_cast<long long>(fi)});
      adj_[static_cast<std::size_t>(f.neighbour)].push_back(
          {static_cast<long long>(fi), f.owner,
           static_cast<long long>(fi)});
    }
  }
  for (const PeriodicExchange& ex : bc_.periodic) {
    adj_[static_cast<std::size_t>(ex.cell_a)].push_back(
        {ex.face_a, ex.cell_b, ex.face_b});
    adj_[static_cast<std::size_t>(ex.cell_b)].push_back(
        {ex.face_b, ex.cell_a, ex.face_a});
  }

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
    st.o1 = detail::pick_stencil_cell(adj_[static_cast<std::size_t>(a)], view_,
                                      a, flux_face, -1, neg,
                                      /*want_min=*/false);
    if (st.o1 >= 0)
      st.o2 = detail::pick_stencil_cell(adj_[static_cast<std::size_t>(st.o1)],
                                        view_, st.o1, -1, a, neg,
                                        /*want_min=*/false);
    st.n1 = detail::pick_stencil_cell(adj_[static_cast<std::size_t>(b)], view_,
                                      b, flux_face, -1, n,
                                      /*want_min=*/false);
    if (st.n1 >= 0)
      st.n2 = detail::pick_stencil_cell(adj_[static_cast<std::size_t>(st.n1)],
                                        view_, st.n1, -1, b, n,
                                        /*want_min=*/false);
    stencil_[fi] = st;
  }
}

// Least-squares stencils depend only on geometry. Periodic pairs use the face
// incident to each cell, so the translation is (face_a - cell_a) +
// (cell_b - face_b), matching the periodic image exactly.
void ResidualAssembler::build_gradient_stencils() {
  if (!geom_ || geom_->centroid.size() !=
                    static_cast<std::size_t>(3 * view_.n_cells) ||
      geom_->face_centroid.size() !=
          static_cast<std::size_t>(3 * view_.faces.size()))
    return;
  grad_stencil_.assign(static_cast<std::size_t>(view_.n_cells), {});
  for (long long c = 0; c < view_.n_cells; ++c) {
    std::vector<long long> cells;
    std::vector<std::array<double, 3>> offsets;
    for (const StencilAdj& e : adj_[static_cast<std::size_t>(c)]) {
      const long long other_face = e.other_face >= 0 ? e.other_face : e.face;
      std::array<double, 3> d{};
      for (int k = 0; k < 3; ++k) {
        const std::size_t ic = static_cast<std::size_t>(3 * c + k);
        const std::size_t io = static_cast<std::size_t>(3 * e.other + k);
        const std::size_t fi = static_cast<std::size_t>(3 * e.face + k);
        const std::size_t fo = static_cast<std::size_t>(3 * other_face + k);
        d[static_cast<std::size_t>(k)] =
            (geom_->face_centroid[fi] - geom_->centroid[ic]) +
            (geom_->centroid[io] - geom_->face_centroid[fo]);
      }
      cells.push_back(e.other);
      offsets.push_back(d);
    }
    grad_stencil_[static_cast<std::size_t>(c)] =
        make_gradient_stencil(cells, offsets);
  }
  // usable() is fixed once the stencils are built; the face loop then needs one
  // byte test per side instead of reading two vector sizes.
  grad_usable_.resize(grad_stencil_.size());
  for (std::size_t c = 0; c < grad_stencil_.size(); ++c)
    grad_usable_[c] = grad_stencil_[c].usable() ? 1 : 0;
}

void ResidualAssembler::build_face_distances() {
  if (!geom_) return;
  const std::size_t nf = view_.faces.size();
  d_owner_.assign(nf, 0.0);
  d_same_.assign(nf, 0.0);
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    const double* n = &face_n_[3 * fi];
    const std::size_t f3 = 3 * fi;
    if (f.owner >= 0) {
      const std::size_t c3 = 3 * static_cast<std::size_t>(f.owner);
      d_owner_[fi] =
          (geom_->face_centroid[f3] - geom_->centroid[c3]) * n[0] +
          (geom_->face_centroid[f3 + 1] - geom_->centroid[c3 + 1]) * n[1] +
          (geom_->face_centroid[f3 + 2] - geom_->centroid[c3 + 2]) * n[2];
    }
    if (f.neighbour >= 0) {
      const std::size_t c3 = 3 * static_cast<std::size_t>(f.neighbour);
      d_same_[fi] =
          (geom_->face_centroid[f3] - geom_->centroid[c3]) * n[0] +
          (geom_->face_centroid[f3 + 1] - geom_->centroid[c3 + 1]) * n[1] +
          (geom_->face_centroid[f3 + 2] - geom_->centroid[c3 + 2]) * n[2];
    }
  }
  d_periodic_.resize(bc_.periodic.size());
  for (std::size_t ei = 0; ei < bc_.periodic.size(); ++ei) {
    const PeriodicExchange& ex = bc_.periodic[ei];
    const double* n = &face_n_[3 * static_cast<std::size_t>(ex.face_a)];
    const std::size_t f3 = 3 * static_cast<std::size_t>(ex.face_b);
    const std::size_t c3 = 3 * static_cast<std::size_t>(ex.cell_b);
    d_periodic_[ei] =
        (geom_->face_centroid[f3] - geom_->centroid[c3]) * n[0] +
        (geom_->face_centroid[f3 + 1] - geom_->centroid[c3 + 1]) * n[1] +
        (geom_->face_centroid[f3 + 2] - geom_->centroid[c3 + 2]) * n[2];
  }
  face_distances_built_ = true;
}

void ResidualAssembler::compute_primitive_gradients(const FluxParams& params) {
  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  // Zero-filling every stage is unnecessary: unusable stencils keep stale
  // values that no face reads (the face loop checks usable()).
  if (prim_grad_.size() != nc) prim_grad_.assign(nc, {});
  auto init_h = [this](long long c) {
    h_cell_[static_cast<std::size_t>(c)] =
        std::cbrt(geom_->volume[static_cast<std::size_t>(c)]);
  };
  if (h_cell_.size() != nc) {
    h_cell_.resize(nc);
    for (long long c = 0; c < view_.n_cells; ++c) init_h(c);
  }
  // Validate the limiter configuration once, before the sweep, so the common
  // per-cell path cannot throw: build_cell_geometry() has already rejected
  // non-positive volumes, so cbrt(V) > 0 there. The threaded sweep additionally
  // guards its per-cell body (a caller can still supply a CellGeometry whose
  // volumes violate that), see compute_primitive_gradients_parallel().
  (void)make_cell_limiter(params.limiter, params.limiter_k, 1.0);
  cell_lim_.resize(nc);
  auto make_lim = [this, &params](long long c) {
    cell_lim_[static_cast<std::size_t>(c)] = make_cell_limiter(
        params.limiter, params.limiter_k,
        h_cell_[static_cast<std::size_t>(c)]);
  };
  // One stencil sweep producing all five primitive gradients. The per-component
  // accumulation order (k ascending, then the inv row product) is identical to
  // apply_gradient_stencil, so the result is bitwise unchanged. Self entries
  // (a periodic pair whose image is the cell itself) have dq == 0 by
  // construction; skipping them cannot change the sum, while their geometric
  // offsets still contribute to the precomputed A^T A inverse. Cells are
  // independent (each writes only prim_grad_[c]), so the sweep is bitwise
  // independent of the thread count.
  auto grad_cell = [this](long long c) {
    const GradientStencil& st = grad_stencil_[static_cast<std::size_t>(c)];
    if (!st.usable()) return;
    const s2::Primitive& qc = prim_[static_cast<std::size_t>(c)];
    double b[3][5] = {{0.0, 0.0, 0.0, 0.0, 0.0},
                      {0.0, 0.0, 0.0, 0.0, 0.0},
                      {0.0, 0.0, 0.0, 0.0, 0.0}};
    for (std::size_t k = 0; k < st.cells.size(); ++k) {
      if (st.cells[k] == c) continue;
      const s2::Primitive& qn = prim_[static_cast<std::size_t>(st.cells[k])];
      const double dq[5] = {qn.rho - qc.rho, qn.u - qc.u, qn.v - qc.v,
                            qn.w - qc.w, qn.p - qc.p};
      const std::array<double, 3>& d = st.offsets[k];
      for (int i = 0; i < 3; ++i) {
        const double di = d[static_cast<std::size_t>(i)];
        for (int q = 0; q < 5; ++q)
          b[i][q] += di * dq[q];
      }
    }
    PrimitiveGradient& g = prim_grad_[static_cast<std::size_t>(c)];
    double* gv[5] = {g.rho.data(), g.u.data(), g.v.data(), g.w.data(),
                     g.p.data()};
    for (int q = 0; q < 5; ++q)
      for (int i = 0; i < 3; ++i)
        gv[q][i] = st.inv[static_cast<std::size_t>(3 * i + 0)] * b[0][q] +
                   st.inv[static_cast<std::size_t>(3 * i + 1)] * b[1][q] +
                   st.inv[static_cast<std::size_t>(3 * i + 2)] * b[2][q];
  };
  // Threaded sweep, per-cell independent (s3_parallel.cpp). Every cell writes
  // only its own prim_grad_/cell_lim_ entry, so the result is bitwise
  // independent of the thread count.
  if (threads_ > 1 && !limiter_diag_enabled()) {
    compute_primitive_gradients_parallel(params);
    return;
  }
  for (long long c = 0; c < view_.n_cells; ++c) {
    make_lim(c);
    grad_cell(c);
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
  // Validate through the checked conversion, exactly as the public stable_dt
  // does. Skipping this let a non-positive pressure turn into a NaN sound
  // speed and then a generic "face-speed sum" error instead of the located
  // S2Error that identifies the bad cell.
  for (std::size_t c = 0; c < nc; ++c)
    s2::conservative_to_primitive(states[c], gas_, prim_[c], diag);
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
  if (!initial_contact_scanned_) {
    initial_contact_scanned_ = true;
    initial_contact_mode_ = scan_contact(states);
  }
  if (params.recon == Reconstruction::MUSCL2 && !gradient_stencils_built_) {
    build_gradient_stencils();
    gradient_stencils_built_ = true;
  }
  if (params.recon == Reconstruction::MUSCL2 && grad_stencil_.empty())
    fail(S3ErrCode::InvalidParameter,
         "MUSCL2 requires non-empty cell and face centroids in CellGeometry",
         "reconstruction");

  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  if (prim_.size() != nc) prim_.resize(nc);
  if (residual_.size() != nc) residual_.resize(nc);
  // Two-pass parallel assembly (S3_THREADS > 1 and no limiter diagnostics): it
  // redoes the primitive conversion, the residual reset and the gradient sweep
  // itself, under threads, then accumulates in the serial order. The serial
  // path below is unchanged and stays bitwise identical (the equivalence is
  // documented in build_accumulation_links(), s3_parallel.cpp).
  if (threads_ > 1 && !limiter_diag_enabled())
    return assemble_two_pass(states, scheme, params, diag);
  // Per-cell conversion: each iteration writes only prim_[c] and reads the
  // shared, already-validated `states` plus the immutable gas.
  for (long long c = 0; c < view_.n_cells; ++c)
    prim_[static_cast<std::size_t>(c)] = detail::to_primitive_unchecked(
        states[static_cast<std::size_t>(c)], gas_);
  std::fill(residual_.begin(), residual_.end(), s2::Flux{});

  const bool use4 =
      params.recon == Reconstruction::Upwind4 && !initial_contact_mode_;
  const bool use_muscl2 =
      params.recon == Reconstruction::MUSCL2 && !initial_contact_mode_;
  if (use_muscl2) {
    compute_primitive_gradients(params);
    if (!face_distances_built_) build_face_distances();
  }

  auto flux_pair = [&](long long a, long long b, const s2::FaceGeometry& face,
                       const FaceStencil& st, const double* nrm, double d0,
                       double dp) {
    const std::size_t ia = static_cast<std::size_t>(a);
    const std::size_t ib = static_cast<std::size_t>(b);
    if (use_muscl2 && !grad_stencil_.empty() &&
        grad_usable_[ia] && grad_usable_[ib]) {
      const s2::Primitive* q0u =
          st.o1 >= 0 ? &prim_[static_cast<std::size_t>(st.o1)] : nullptr;
      const s2::Primitive* qpu =
          st.n1 >= 0 ? &prim_[static_cast<std::size_t>(st.n1)] : nullptr;
      s2::Primitive wL;
      s2::Primitive wR;
      reconstruct_face_muscl2_pre(prim_[ia], prim_[ib], prim_grad_[ia],
                                  prim_grad_[ib], q0u, qpu, d0, dp, nrm,
                                  cell_lim_[ia], cell_lim_[ib],
                                  params.muscl2_upwind_bound, wL, wR, gas_);
      const s2::Conservative L = detail::to_conservative_unchecked(wL, gas_);
      const s2::Conservative R = detail::to_conservative_unchecked(wR, gas_);
      return fast_flux(scheme, L, wL, R, wR, face, params, gas_);
    }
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

  const double* const fn = face_n_.data();
  const double* const d_own = d_owner_.data();
  const double* const d_same = d_same_.data();
  const double* const d_per = d_periodic_.data();
  const FaceStencil* const stencils = stencil_.data();

  for (std::size_t fi = 0; fi < view_.faces.size(); ++fi) {
    const s2::FaceGeometry& face = view_.faces[fi];
    if (face.owner < 0 ||
        static_cast<std::size_t>(face.owner) >= residual_.size())
      fail(S3ErrCode::CountMismatch, "face owner index out of range",
           "face=" + std::to_string(fi));
    if (face.neighbour >= 0) {
      const s2::Flux f = flux_pair(face.owner, face.neighbour, face,
                                   stencils[fi], fn + 3 * fi, d_own[fi],
                                   d_same[fi]);
      check_finite_flux(f, "interior face=", fi);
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
        check_finite_flux(f, "slip wall face=", fi);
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
  for (std::size_t ei = 0; ei < bc_.periodic.size(); ++ei) {
    const PeriodicExchange& ex = bc_.periodic[ei];
    const s2::FaceGeometry& fa =
        view_.faces[static_cast<std::size_t>(ex.face_a)];
    const std::size_t fa_i = static_cast<std::size_t>(ex.face_a);
    const s2::Flux f = flux_pair(ex.cell_a, ex.cell_b, fa, stencils[fa_i],
                                 fn + 3 * fa_i, d_own[fa_i], d_per[ei]);
    check_finite_flux(f, "periodic face=", ex.face_a);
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

  // Centroid geometry for MUSCL2. The cell centroid is the mean of the cell's
  // vertices (exact for the parallelepiped cells used by the S4 verification
  // grids). The face centroid uses the exact parallelepiped relation
  // centre + 0.5 * (volume/area) * n. All S4 gated cases are Cartesian hexes;
  // no other cell kind is silently assumed to be a parallelepiped.
  bool all_hex = true;
  long long seen = 0;
  for (const s1::Zone& z : mesh.zones) {
    for (const s1::Section& sec : z.sections) {
      if (!s1::kind_is_volume(sec.kind)) continue;
      if (sec.kind != s1::Kind::Hex) all_hex = false;
      const int nn = s1::kind_nodes(sec.kind);
      for (std::int64_t e = 0; e < sec.n_elem(); ++e) ++seen;
      (void)nn;
    }
  }
  if (seen != view.n_cells)
    fail(S3ErrCode::CountMismatch,
         "volume element count does not match MeshView cell count",
         "centroid");
  if (all_hex) {
    out.centroid.assign(static_cast<std::size_t>(3 * view.n_cells), 0.0);
    long long cell = 0;
    for (const s1::Zone& z : mesh.zones) {
      const std::size_t nnodes = static_cast<std::size_t>(z.n_node);
      for (const s1::Section& sec : z.sections) {
        if (!s1::kind_is_volume(sec.kind)) continue;
        const int nn = s1::kind_nodes(sec.kind);
        for (std::int64_t e = 0; e < sec.n_elem(); ++e, ++cell) {
          const std::size_t base = static_cast<std::size_t>(e) * nn;
          for (int k = 0; k < nn; ++k) {
            const std::int64_t conn = sec.conn[base + static_cast<std::size_t>(k)];
            if (conn < 1 ||
                static_cast<std::uint64_t>(conn) > nnodes)
              fail(S3ErrCode::InvalidMesh,
                   "connectivity index out of range", "centroid");
            const std::size_t id = static_cast<std::size_t>(conn - 1);
            out.centroid[static_cast<std::size_t>(3 * cell + 0)] +=
                z.coords[id] / static_cast<double>(nn);
            out.centroid[static_cast<std::size_t>(3 * cell + 1)] +=
                z.coords[nnodes + id] / static_cast<double>(nn);
            out.centroid[static_cast<std::size_t>(3 * cell + 2)] +=
                z.coords[2 * nnodes + id] / static_cast<double>(nn);
          }
        }
      }
    }
    out.face_centroid.assign(
        static_cast<std::size_t>(3 * view.faces.size()), 0.0);
    for (std::size_t fi = 0; fi < view.faces.size(); ++fi) {
      const s2::FaceGeometry& f = view.faces[fi];
      const std::size_t c = static_cast<std::size_t>(f.owner);
      const double half_h = 0.5 * out.volume[c] / f.area;
      for (int d = 0; d < 3; ++d)
        out.face_centroid[3 * fi + static_cast<std::size_t>(d)] =
            out.centroid[3 * c + static_cast<std::size_t>(d)] +
            half_h * (f.s[d] / f.area);
    }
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

std::vector<s2::Flux> assemble_residual(
    const s2::MeshView& view, const CellGeometry& geom,
    const std::vector<s2::Conservative>& states, const s2::IdealGas& gas,
    FluxScheme scheme, const FluxParams& params, const BcPlan& bc,
    s2::Diagnostics& diag) {
  detail::ResidualAssembler assembler(view, bc, gas, geom);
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
