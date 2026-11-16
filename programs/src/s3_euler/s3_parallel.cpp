// Threaded half of the S4 residual assembler.
//
// This is the only translation unit compiled with OpenMP (`-fopenmp` is set per
// source in programs/CMakeLists.txt). Keeping the pragmas out of
// s3_residual.cpp is deliberate: with -fopenmp applied to the serial TU as
// well, the default single-threaded path measured 2.8-3.5% slower (V5_256,
// V6_64, V6_128; round-robin medians) although its hot body was unchanged, so
// the threaded code was moved here and the serial TU is compiled without
// OpenMP. Without -fopenmp the `#ifdef _OPENMP` guards below keep this file
// compiling to the same serial loops, which are bitwise identical anyway.
//
// Everything here runs only when S3_THREADS > 1 and the limiter diagnostics are
// off; the serial path in s3_residual.cpp is the default and is untouched.
#include <algorithm>
#include <array>
#include <exception>
#include <limits>
#include <string>
#include <vector>

#include "s3_assembly.hpp"
#include "s3_flux_kernel.hpp"
#include "s3_reconstruct.hpp"

namespace s3::detail {
namespace {

// Copies of s3_residual.cpp's anonymous-namespace helpers. They are duplicated
// on purpose: a helper shared between the two translation units (a header
// inline function with two callers) made GCC inline the hot serial face loop
// differently and cost the default path 1.5% (measured, V6_128). With one
// caller per TU each copy is inlined exactly as before; the s4-bench checksum
// triple pins that both copies compute the same numbers.
[[noreturn]] void fail(S3ErrCode code, const std::string& msg,
                       const std::string& ctx) {
  throw S3Error(code, msg, ctx);
}

void check_finite_flux(const s2::Flux& f, const char* where, long long index) {
  const int comp = first_nonfinite_flux_component(f);
  if (comp >= 0)
    fail(S3ErrCode::InvalidParameter,
         "non-finite flux component=" + std::to_string(comp) + " (" +
             flux_component_name(comp) + ")",
         std::string(where) + std::to_string(index));
}

s2::Flux fast_flux(FluxScheme scheme, const s2::Conservative& L,
                   const s2::Primitive& wL, const s2::Conservative& R,
                   const s2::Primitive& wR, const s2::FaceGeometry& face,
                   const FluxParams& params, const s2::IdealGas& gas) {
  switch (scheme) {
    case FluxScheme::Rusanov:
      return rusanov_flux_primitive(L, wL, R, wR, face, params.rusanov);
    case FluxScheme::Roe:
      return roe_flux_primitive(L, wL, R, wR, face, params.roe, gas);
    case FluxScheme::Central:
      return central_flux_primitive(L, wL, R, wR, face);
  }
  throw S3Error(S3ErrCode::InvalidParameter, "unknown flux scheme");
}

// One cell of the least-squares primitive-gradient sweep: identical arithmetic
// and accumulation order to the serial lambda in compute_primitive_gradients()
// (s3_residual.cpp), so the result is bitwise equal; only the cells are shared
// out between threads.
void gradient_cell(const std::vector<s2::Primitive>& prim,
                   const GradientStencil& st, long long c,
                   PrimitiveGradient& g) {
  if (!st.usable()) return;
  const s2::Primitive& qc = prim[static_cast<std::size_t>(c)];
  double b[3][5] = {{0.0, 0.0, 0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0, 0.0, 0.0},
                    {0.0, 0.0, 0.0, 0.0, 0.0}};
  for (std::size_t k = 0; k < st.cells.size(); ++k) {
    if (st.cells[k] == c) continue;  // self entry: dq == 0 by construction
    const s2::Primitive& qn = prim[static_cast<std::size_t>(st.cells[k])];
    const double dq[5] = {qn.rho - qc.rho, qn.u - qc.u, qn.v - qc.v,
                          qn.w - qc.w, qn.p - qc.p};
    const std::array<double, 3>& d = st.offsets[k];
    for (int i = 0; i < 3; ++i) {
      const double di = d[static_cast<std::size_t>(i)];
      for (int q = 0; q < 5; ++q) b[i][q] += di * dq[q];
    }
  }
  double* gv[5] = {g.rho.data(), g.u.data(), g.v.data(), g.w.data(),
                   g.p.data()};
  for (int q = 0; q < 5; ++q)
    for (int i = 0; i < 3; ++i)
      gv[q][i] = st.inv[static_cast<std::size_t>(3 * i + 0)] * b[0][q] +
                 st.inv[static_cast<std::size_t>(3 * i + 1)] * b[1][q] +
                 st.inv[static_cast<std::size_t>(3 * i + 2)] * b[2][q];
}

}  // namespace

void ResidualAssembler::build_accumulation_links() {
  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  const std::size_t nf = view_.faces.size();
  // The link arrays index faces, cells and exchanges as int; the serial loop
  // uses size_t. Refuse the (unreachable in practice) mesh that would overflow
  // them: each interior face contributes two links, so nf and nc each bound the
  // cumulative offsets, and an exchange index is stored negated.
  if (nf >= static_cast<std::size_t>(std::numeric_limits<int>::max()) / 2 ||
      nc >= static_cast<std::size_t>(std::numeric_limits<int>::max()) / 4 ||
      bc_.periodic.size() >=
          static_cast<std::size_t>(std::numeric_limits<int>::max()) / 2)
    fail(S3ErrCode::CountMismatch,
         "mesh too large for the parallel accumulation links",
         "faces=" + std::to_string(nf) + " cells=" + std::to_string(nc) +
             " exchanges=" + std::to_string(bc_.periodic.size()));
  // CSR links, one list per cell, in the exact order the serial face loop
  // accumulates: regular faces in ascending face index, then periodic pairs in
  // ascending exchange index. Only faces that the serial loop fluxes get a
  // link: an interior face once per side, a slip wall for its owner, nothing
  // for a periodic boundary face (the exchange table applies that flux once).
  auto boundary_kind = [this](std::size_t fi) -> int {
    const long long j = ord_[fi];
    if (j < 0 || j >= static_cast<long long>(bc_.boundary_kind.size()))
      return -1;  // invalid: the face loop reports it with the same message
    return static_cast<int>(bc_.boundary_kind[static_cast<std::size_t>(j)]);
  };
  std::vector<int> count(nc, 0);
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    if (f.owner < 0) continue;
    // Report the same error the serial loop reports, and report it before any
    // flux is computed, exactly as the serial loop does: a bad owner is the
    // face loop's S3Error(CountMismatch), a bad neighbour (which the face loop
    // only reaches in s2::add_face_residual) is S2Error(IndexOutOfRange).
    if (static_cast<std::size_t>(f.owner) >= nc)
      fail(S3ErrCode::CountMismatch, "face owner index out of range",
           "face=" + std::to_string(fi));
    if (f.neighbour >= 0 && static_cast<std::size_t>(f.neighbour) >= nc)
      throw s2::S2Error(s2::ErrCode::IndexOutOfRange,
                        "residual face index out of range");
    if (f.neighbour >= 0) {
      ++count[static_cast<std::size_t>(f.owner)];
      ++count[static_cast<std::size_t>(f.neighbour)];
    } else if (boundary_kind(fi) == static_cast<int>(BcKind::SlipWall)) {
      ++count[static_cast<std::size_t>(f.owner)];
    }
  }
  for (const PeriodicExchange& ex : bc_.periodic) {
    ++count[static_cast<std::size_t>(ex.cell_a)];
    ++count[static_cast<std::size_t>(ex.cell_b)];
  }
  link_start_.assign(nc + 1, 0);
  for (std::size_t c = 0; c < nc; ++c)
    link_start_[c + 1] = link_start_[c] + count[c];
  link_index_.assign(static_cast<std::size_t>(link_start_[nc]), 0);
  link_sign_.assign(link_index_.size(), 1);
  std::vector<int> at(link_start_.begin(), link_start_.end() - 1);
  auto link = [&](long long cell, int index, signed char sign) {
    const std::size_t c = static_cast<std::size_t>(cell);
    const int slot = at[c]++;
    link_index_[static_cast<std::size_t>(slot)] = index;
    link_sign_[static_cast<std::size_t>(slot)] = sign;
  };
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const s2::FaceGeometry& f = view_.faces[fi];
    if (f.owner < 0) continue;
    if (f.neighbour >= 0) {
      link(f.owner, static_cast<int>(fi), 1);
      link(f.neighbour, static_cast<int>(fi), -1);
    } else if (boundary_kind(fi) == static_cast<int>(BcKind::SlipWall)) {
      link(f.owner, static_cast<int>(fi), 1);
    }
  }
  for (std::size_t ei = 0; ei < bc_.periodic.size(); ++ei) {
    const PeriodicExchange& ex = bc_.periodic[ei];
    link(ex.cell_a, -static_cast<int>(ei) - 1, 1);
    link(ex.cell_b, -static_cast<int>(ei) - 1, -1);
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (at[c] != link_start_[c + 1])
      fail(S3ErrCode::CountMismatch,
           "accumulation link count does not match its CSR reservation",
           "cell=" + std::to_string(c));
  }
  links_built_ = true;
}

void ResidualAssembler::compute_primitive_gradients_parallel(
    const FluxParams& params) {
  // The caller (compute_primitive_gradients, s3_residual.cpp) has already sized
  // prim_grad_/h_cell_/cell_lim_ and validated the limiter configuration for a
  // generic h. make_cell_limiter() can still reject a *per-cell* h (non-finite
  // or non-positive), and a caller may hand the geometry-taking constructor a
  // CellGeometry whose volumes violate that. An exception escaping an OpenMP
  // worker would call std::terminate, so the per-cell body is guarded and the
  // first exception is rethrown after the join, exactly like the face passes.
  // The message is identical to the serial one; only *which* bad cell is named
  // can differ when several are bad (same caveat as the parallel face pass).
  std::exception_ptr error;
  auto make_lim = [this, &params](long long c) {
    cell_lim_[static_cast<std::size_t>(c)] = make_cell_limiter(
        params.limiter, params.limiter_k,
        h_cell_[static_cast<std::size_t>(c)]);
  };
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
  for (long long c = 0; c < view_.n_cells; ++c) {
    try {
      make_lim(c);
      gradient_cell(prim_, grad_stencil_[static_cast<std::size_t>(c)], c,
                    prim_grad_[static_cast<std::size_t>(c)]);
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical(s3_gradient_error)
#endif
      {
        if (!error) error = std::current_exception();
      }
    }
  }
  if (error) std::rethrow_exception(error);
}

const std::vector<s2::Flux>& ResidualAssembler::assemble_two_pass(
    const std::vector<s2::Conservative>& states, FluxScheme scheme,
    const FluxParams& params, s2::Diagnostics& diag) {
  // Per-face evaluation: same text as the serial loop's flux_pair lambda.
  // Deliberately not shared - see the declaration in s3_assembly.hpp.
  const bool use4 =
      params.recon == Reconstruction::Upwind4 && !initial_contact_mode_;
  const bool use_muscl2 =
      params.recon == Reconstruction::MUSCL2 && !initial_contact_mode_;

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

  const std::size_t nc = static_cast<std::size_t>(view_.n_cells);
  if (prim_.size() != nc) prim_.resize(nc);
  if (residual_.size() != nc) residual_.resize(nc);
  // Per-cell conversion: each iteration writes only prim_[c] and reads the
  // shared, already-validated `states` plus the immutable gas.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
  for (long long c = 0; c < view_.n_cells; ++c)
    prim_[static_cast<std::size_t>(c)] =
        detail::to_primitive_unchecked(states[static_cast<std::size_t>(c)],
                                       gas_);
  std::fill(residual_.begin(), residual_.end(), s2::Flux{});
  if (use_muscl2) {
    compute_primitive_gradients(params);  // dispatches back to the sweep above
    if (!face_distances_built_) build_face_distances();
  }
  // Raw pointers are taken only now: build_face_distances() may (re)assign the
  // distance vectors, and the serial path captures its pointers after it too.
  const double* const fn = face_n_.data();
  const double* const d_own = d_owner_.data();
  const double* const d_same = d_same_.data();
  const double* const d_per = d_periodic_.data();
  const FaceStencil* const stencils = stencil_.data();

  if (!links_built_) build_accumulation_links();
  const std::size_t nf = view_.faces.size();
  if (face_flux_.size() != nf) face_flux_.assign(nf, s2::Flux{});
  if (exchange_flux_.size() != bc_.periodic.size())
    exchange_flux_.assign(bc_.periodic.size(), s2::Flux{});
  std::exception_ptr first_error;
  long long interior = 0;
  long long walls = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_) reduction(+ : interior, walls)
#endif
  for (long long fi = 0; fi < static_cast<long long>(nf); ++fi) {
    try {
      const std::size_t fz = static_cast<std::size_t>(fi);
      const s2::FaceGeometry& face = view_.faces[fz];
      if (face.owner < 0 ||
          static_cast<std::size_t>(face.owner) >= residual_.size())
        fail(S3ErrCode::CountMismatch, "face owner index out of range",
             "face=" + std::to_string(fi));
      if (face.neighbour >= 0) {
        const s2::Flux f =
            flux_pair(face.owner, face.neighbour, face, stencils[fz],
                      fn + 3 * fz, d_own[fz], d_same[fz]);
        check_finite_flux(f, "interior face=", fi);
        face_flux_[fz] = f;
        ++interior;
        continue;
      }
      const long long j = ord_[fz];
      if (j < 0 || j >= static_cast<long long>(bc_.boundary_kind.size()))
        fail(S3ErrCode::UnsupportedBc, "missing boundary kind",
             "face=" + std::to_string(fi));
      switch (bc_.boundary_kind[static_cast<std::size_t>(j)]) {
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
          face_flux_[fz] = f;
          ++walls;
          break;
        }
        case BcKind::Periodic:
          face_flux_[fz] = s2::Flux{};  // applied through the exchange table
          break;
        default:
          fail(S3ErrCode::UnsupportedBc, "unsupported boundary kind",
               "face=" + std::to_string(fi));
      }
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical(s3_face_flux_error)
#endif
      {
        if (!first_error) first_error = std::current_exception();
      }
    }
  }
  if (first_error) std::rethrow_exception(first_error);

  std::exception_ptr exchange_error;
  long long periodic_ok = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_) reduction(+ : periodic_ok)
#endif
  for (long long ei = 0; ei < static_cast<long long>(bc_.periodic.size());
       ++ei) {
    try {
      const std::size_t ez = static_cast<std::size_t>(ei);
      const PeriodicExchange& ex = bc_.periodic[ez];
      const std::size_t fa_i = static_cast<std::size_t>(ex.face_a);
      const s2::FaceGeometry& fa = view_.faces[fa_i];
      const s2::Flux f =
          flux_pair(ex.cell_a, ex.cell_b, fa, stencils[fa_i],
                    fn + 3 * fa_i, d_own[fa_i], d_per[ez]);
      check_finite_flux(f, "periodic face=", ex.face_a);
      exchange_flux_[ez] = f;
      ++periodic_ok;
    } catch (...) {
#ifdef _OPENMP
#pragma omp critical(s3_face_flux_error)
#endif
      {
        if (!exchange_error) exchange_error = std::current_exception();
      }
    }
  }
  if (exchange_error) std::rethrow_exception(exchange_error);

  diag.interior_faces += interior;
  diag.boundary_faces += walls + 2 * periodic_ok;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads_)
#endif
  for (long long c = 0; c < view_.n_cells; ++c) {
    s2::Flux r;
    const std::size_t cz = static_cast<std::size_t>(c);
    const int begin = link_start_[cz];
    const int end = link_start_[cz + 1];
    for (int k = begin; k < end; ++k) {
      const int idx = link_index_[static_cast<std::size_t>(k)];
      const s2::Flux& f =
          idx >= 0 ? face_flux_[static_cast<std::size_t>(idx)]
                   : exchange_flux_[static_cast<std::size_t>(-idx - 1)];
      const double sgn =
          static_cast<double>(link_sign_[static_cast<std::size_t>(k)]);
      r.mass += sgn * f.mass;
      r.mx += sgn * f.mx;
      r.my += sgn * f.my;
      r.mz += sgn * f.mz;
      r.energy += sgn * f.energy;
    }
    residual_[cz] = r;
  }
  return residual_;
}

}  // namespace s3::detail
