// ============================================================================
// ① 役割 (Role):
//    ScalarTransport の入力検証・残差評価・セル別収支診断アクセサ群。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - validate_inputs() / make_context()
//    - cell_balance() / residual_cells() / net_boundary_flux_sum() / residual_l2()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-02
// ============================================================================
#include "rans/turb/scalar_transport.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

#include "rans/core/state.hpp"

namespace rans {

void ScalarTransport::validate_inputs(const TurbField& field,
                                      std::span<const Primitive> prim,
                                      std::span<const double> mu_mol) const {
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  if (field.n_cells() != nc || prim.size() != nc || mu_mol.size() != nc) {
    throw SolverError(ErrCode::CountMismatch, "ScalarTransport: 入力配列長がメッシュと一致しない");
  }
  if (field.n_scalars() < 1) {
    throw SolverError(ErrCode::CountMismatch, "ScalarTransport: 乱流スカラーが 0 本");
  }
  for (std::size_t c = 0; c < nc; ++c) {
    if (!std::isfinite(prim[c].rho) || !(prim[c].rho > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarTransport: 密度が正でない", std::to_string(c));
    }
  }
}

TransportCellContext ScalarTransport::make_context(std::size_t c, std::span<const double> phi,
                                                   std::span<const Primitive> prim) const {
  TransportCellContext ctx{phi[c], dist_.at(static_cast<long long>(c)), nu_[c], prim[c].rho,
                           omega_[c],
                           grad_nu_[3 * c] * grad_nu_[3 * c] +
                               grad_nu_[3 * c + 1] * grad_nu_[3 * c + 1] +
                               grad_nu_[3 * c + 2] * grad_nu_[3 * c + 2]};
  ctx.cell = static_cast<long long>(c);
  return ctx;
}

ScalarTransport::CellBalance ScalarTransport::cell_balance(
    const TurbField& field, std::span<const Primitive> prim,
    std::span<const double> mu_mol) const {
  const ScalarTransportSpec default_spec;
  prepare(field, prim, mu_mol, default_spec);
  const std::span<const double> phi = field.scalar(0);
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);

  CellBalance out;
  out.convection.assign(nc, 0.0);
  out.diffusion.assign(nc, 0.0);
  out.source_explicit.assign(nc, 0.0);
  out.source_implicit.assign(nc, 0.0);
  out.omega.assign(nc, 0.0);
  out.residual.assign(nc, 0.0);
  out.terms.assign(nc, TransportSourceTerms{});

  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double mdot = face_mdot_[fi];
    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    const double a = f.active;
    const double h = face_bc_[fi];
    const double active_bc = a + (1.0 - a) * h;
    const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
    const double conv_e = active_bc * wneg;
    const double diff_coef = active_bc * face_coef_[fi];
    const double other_phi = a * phi[n] + (1.0 - a) * face_ext_[fi];
    const double conv_flux = conv_o * phi[o] + conv_e * other_phi + face_conv_corr_[fi];
    const double diff_flux = diff_coef * (phi[o] - other_phi);

    out.convection[o] += conv_flux;
    out.convection[n] += -a * conv_flux;
    out.diffusion[o] += diff_flux;
    out.diffusion[n] += -a * diff_flux;
  }

  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh_.cell_volume[c];
    out.source_explicit[c] = vol * s_src_[c];
    out.source_implicit[c] = vol * lam_src_[c] * phi[c];
    out.omega[c] = omega_[c];
    out.residual[c] = out.convection[c] + out.diffusion[c] + out.source_implicit[c] -
                      out.source_explicit[c];
    if (src_ != nullptr) {
      src_->evaluate_terms(make_context(c, phi, prim), out.terms[c]);
    }
  }
  return out;
}

std::vector<double> ScalarTransport::residual_cells(const TurbField& field,
                                                    std::span<const Primitive> prim,
                                                    std::span<const double> mu_mol,
                                                    int scalar_idx) const {
  const ScalarTransportSpec default_spec;
  if (multi_src_ != nullptr) {
    if (scalar_idx < 0 || scalar_idx >= 2) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarTransport::residual_cells: scalar_idx out of range");
    }
    prepare_multi_fields(field, prim, mu_mol);
    prepare_multi_scalar(scalar_idx, field, prim, default_spec);
    std::vector<double> residual(static_cast<std::size_t>(mesh_.n_cells), 0.0);
    accumulate_residual(field.scalar(scalar_idx), residual);
    return residual;
  }
  prepare(field, prim, mu_mol, default_spec);
  std::vector<double> residual(static_cast<std::size_t>(mesh_.n_cells), 0.0);
  accumulate_residual(field.scalar(0), residual);
  return residual;
}

double ScalarTransport::net_boundary_flux_sum(const TurbField& field,
                                              std::span<const Primitive> prim,
                                              std::span<const double> mu_mol,
                                              int scalar_idx) const {
  const ScalarTransportSpec default_spec;
  if (multi_src_ != nullptr) {
    if (scalar_idx < 0 || scalar_idx >= 2) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarTransport::net_boundary_flux_sum: scalar_idx out of range");
    }
    prepare_multi_fields(field, prim, mu_mol);
    prepare_multi_scalar(scalar_idx, field, prim, default_spec);
    const std::span<const double> phi = field.scalar(scalar_idx);
    double sum = 0.0;
    for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
      sum += (1.0 - faces_[fi].active) * face_flux_at(fi, phi);
    }
    return sum;
  }
  prepare(field, prim, mu_mol, default_spec);
  const std::span<const double> phi = field.scalar(0);
  double sum = 0.0;
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    sum += (1.0 - faces_[fi].active) * face_flux_at(fi, phi);
  }
  return sum;
}

std::vector<double> ScalarTransport::residual_l2(const TurbField& field,
                                                 std::span<const Primitive> prim,
                                                 std::span<const double> mu_mol) const {
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  if (multi_src_ != nullptr) {
    const ScalarTransportSpec default_spec;
    prepare_multi_fields(field, prim, mu_mol);
    std::vector<double> out(2, 0.0);
    std::vector<double> residual(nc, 0.0);
    for (int s = 0; s < 2; ++s) {
      prepare_multi_scalar(s, field, prim, default_spec);
      accumulate_residual(field.scalar(s), residual);
      double sum = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double vol = mesh_.cell_volume[c];
        const double per_volume = residual[c] / vol;
        sum += vol * per_volume * per_volume;
      }
      out[static_cast<std::size_t>(s)] = std::sqrt(sum);
    }
    return out;
  }
  const std::vector<double> residual = residual_cells(field, prim, mu_mol);
  std::vector<double> out(static_cast<std::size_t>(field.n_scalars()), 0.0);
  double sum = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh_.cell_volume[c];
    const double per_volume = residual[c] / vol;
    sum += vol * per_volume * per_volume;
  }
  out[0] = std::sqrt(sum);
  return out;
}

}  // namespace rans
