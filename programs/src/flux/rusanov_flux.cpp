// ============================================================================
// ① 役割 (Role):
//    Rusanov 数値流束および中心流束の面一括ループ（ループ内分岐ゼロ）の実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - RusanovFlux::compute_faces(), RusanovFlux::evaluate_single()
//    - CentralFlux::compute_faces(), CentralFlux::evaluate_single()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.2, §7.1
//    - docs/refactoring_implementation_plan.md Task 2
// ============================================================================
#include "rans/flux/rusanov_flux.hpp"

#include <atomic>
#include <cmath>
#include <exception>

#include "rans/core/parallel_for.hpp"

namespace rans {
namespace {

// wL/wR は Reconstructor が finish 済みの面基本状態量（docs/s5_perf_design.md §5 A4）。
inline Flux5 rusanov_kernel(const IdealGas& gas, const Conservative& L,
                            const Conservative& R, const Primitive& wL,
                            const Primitive& wR, const double normal[3],
                            double area, double speed_safety,
                            double* spec_rad_out) {
  const double area_vec[3] = {normal[0] * area, normal[1] * area, normal[2] * area};
  const double spec = face_convective_spec_rad(wL, wR, normal, area);
  if (spec_rad_out) *spec_rad_out = spec;

  const Flux5 fL = physical_inviscid_flux(L, wL, area_vec);
  const Flux5 fR = physical_inviscid_flux(R, wR, area_vec);
  const double scale = 0.5 * speed_safety * spec;
  Flux5 f{
      0.5 * (fL.mass + fR.mass) - scale * (R.rho - L.rho),
      0.5 * (fL.mx + fR.mx) - scale * (R.rho_u - L.rho_u),
      0.5 * (fL.my + fR.my) - scale * (R.rho_v - L.rho_v),
      0.5 * (fL.mz + fR.mz) - scale * (R.rho_w - L.rho_w),
      0.5 * (fL.energy + fR.energy) - scale * (R.rho_E - L.rho_E),
  };
  check_finite_flux(f);
  return f;
}

inline Flux5 central_kernel(const IdealGas& gas, const Conservative& L,
                            const Conservative& R, const Primitive& wL,
                            const Primitive& wR, const double normal[3],
                            double area, double* spec_rad_out) {
  const double area_vec[3] = {normal[0] * area, normal[1] * area, normal[2] * area};
  if (spec_rad_out) *spec_rad_out = face_convective_spec_rad(wL, wR, normal, area);
  const Flux5 fL = physical_inviscid_flux(L, wL, area_vec);
  const Flux5 fR = physical_inviscid_flux(R, wR, area_vec);
  Flux5 f{
      0.5 * (fL.mass + fR.mass),
      0.5 * (fL.mx + fR.mx),
      0.5 * (fL.my + fR.my),
      0.5 * (fL.mz + fR.mz),
      0.5 * (fL.energy + fR.energy),
  };
  check_finite_flux(f);
  return f;
}

void check_batch_sizes(const Mesh& mesh, std::span<const Conservative> qL,
                       std::span<const Conservative> qR,
                       std::span<const Primitive> wL, std::span<const Primitive> wR,
                       const ResidualWorkspace& ws) {
  if (qL.size() != mesh.faces.size() || qR.size() != mesh.faces.size() ||
      wL.size() != mesh.faces.size() || wR.size() != mesh.faces.size() ||
      ws.face_flux.size() != mesh.faces.size() ||
      static_cast<long long>(ws.residual.size()) != mesh.n_cells ||
      ws.face_spec_rad.size() != mesh.faces.size()) {
    throw SolverError(ErrCode::CountMismatch,
                      "inviscid flux workspace/state span size mismatch");
  }
}

}  // namespace

RusanovFlux::RusanovFlux(double speed_safety) : speed_safety_(speed_safety) {
  if (!std::isfinite(speed_safety_) || !(speed_safety_ >= 1.0)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "Rusanov speed_safety must be finite and >= 1.0");
  }
}

void RusanovFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
                                std::span<const Conservative> qL,
                                std::span<const Conservative> qR,
                                std::span<const Primitive> wL,
                                std::span<const Primitive> wR,
                                ResidualWorkspace& ws) const {
  check_batch_sizes(mesh, qL, qR, wL, wR, ws);

  // 2-pass: 面ごとの独立評価は face_flux にのみ書く（並列可）。セル集約は
  // accumulate_interior_to_cells（各セルの加算順 = 従来の面優先順 → ビット一致）。
  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    double spec = 0.0;
    try {
      const Flux5 f = rusanov_kernel(gas, qL[idx], qR[idx], wL[idx], wR[idx],
                                     face.normal, face.area, speed_safety_, &spec);
      ws.face_flux[idx] = f;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
    ws.face_spec_rad[idx] = spec;
  });
  if (eptr) std::rethrow_exception(eptr);

  // 周期ペア（互いに素な face へ書くため並列化可・値は同一）。
  {
    std::atomic_flag failed_p = ATOMIC_FLAG_INIT;
    std::exception_ptr eptr_p;
    parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
      const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
      const std::size_t ia = static_cast<std::size_t>(pp.face_a);
      const std::size_t ib = static_cast<std::size_t>(pp.face_b);
      const FaceGeom& fa = mesh.faces[ia];
      double spec = 0.0;
      try {
        const Flux5 f = rusanov_kernel(gas, qL[ia], qR[ia], wL[ia], wR[ia],
                                       fa.normal, fa.area, speed_safety_, &spec);
        ws.face_flux[ia] = f;
      } catch (...) {
        if (!failed_p.test_and_set()) eptr_p = std::current_exception();
      }
      ws.face_spec_rad[ia] = spec;
      ws.face_spec_rad[ib] = spec;
    });
    if (eptr_p) std::rethrow_exception(eptr_p);
  }
  ws.accumulate_interior_to_cells(mesh);
}

Flux5 RusanovFlux::evaluate_single(const IdealGas& gas, const Conservative& qL,
                                   const Conservative& qR, const double n[3],
                                   double area, double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  return rusanov_kernel(gas, qL, qR, wL, wR, n, area, speed_safety_, spec_rad_out);
}

void CentralFlux::compute_faces(const Mesh& mesh, const IdealGas& gas,
                                std::span<const Conservative> qL,
                                std::span<const Conservative> qR,
                                std::span<const Primitive> wL,
                                std::span<const Primitive> wR,
                                ResidualWorkspace& ws) const {
  check_batch_sizes(mesh, qL, qR, wL, wR, ws);

  std::atomic_flag failed = ATOMIC_FLAG_INIT;
  std::exception_ptr eptr;
  parallel_for(0, mesh.n_interior_faces, [&](long long fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const FaceGeom& face = mesh.faces[idx];
    double spec = 0.0;
    try {
      const Flux5 f = central_kernel(gas, qL[idx], qR[idx], wL[idx], wR[idx],
                                     face.normal, face.area, &spec);
      ws.face_flux[idx] = f;
    } catch (...) {
      if (!failed.test_and_set()) eptr = std::current_exception();
    }
    ws.face_spec_rad[idx] = spec;
  });
  if (eptr) std::rethrow_exception(eptr);

  // 周期ペア（互いに素な face へ書くため並列化可・値は同一）。
  {
    std::atomic_flag failed_p = ATOMIC_FLAG_INIT;
    std::exception_ptr eptr_p;
    parallel_for(0, static_cast<long long>(mesh.periodic_pairs.size()), [&](long long pi) {
      const PeriodicPair& pp = mesh.periodic_pairs[static_cast<std::size_t>(pi)];
      const std::size_t ia = static_cast<std::size_t>(pp.face_a);
      const std::size_t ib = static_cast<std::size_t>(pp.face_b);
      const FaceGeom& fa = mesh.faces[ia];
      double spec = 0.0;
      try {
        const Flux5 f = central_kernel(gas, qL[ia], qR[ia], wL[ia], wR[ia],
                                       fa.normal, fa.area, &spec);
        ws.face_flux[ia] = f;
      } catch (...) {
        if (!failed_p.test_and_set()) eptr_p = std::current_exception();
      }
      ws.face_spec_rad[ia] = spec;
      ws.face_spec_rad[ib] = spec;
    });
    if (eptr_p) std::rethrow_exception(eptr_p);
  }
  ws.accumulate_interior_to_cells(mesh);
}

Flux5 CentralFlux::evaluate_single(const IdealGas& gas, const Conservative& qL,
                                   const Conservative& qR, const double n[3],
                                   double area, double* spec_rad_out) const {
  const Primitive wL = gas.to_primitive(qL);
  const Primitive wR = gas.to_primitive(qR);
  return central_kernel(gas, qL, qR, wL, wR, n, area, spec_rad_out);
}

}  // namespace rans
