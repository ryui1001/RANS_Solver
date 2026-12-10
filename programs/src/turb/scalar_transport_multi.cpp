// ============================================================================
// ① 役割 (Role):
//    ScalarTransport の 2 変数（k-ω SST 等）乱流輸送フィールド準備・スカラー別係数組立。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarTransport::prepare_multi_fields()
//    - ScalarTransport::prepare_multi_scalar()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-02
// ============================================================================
#include "rans/turb/scalar_transport.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "rans/core/parallel_for.hpp"
#include "rans/core/state.hpp"
#include "rans/turb/turb_bc.hpp"

namespace rans {

void ScalarTransport::prepare_multi_fields(const TurbField& field,
                                           std::span<const Primitive> prim,
                                           std::span<const double> mu_mol) const {
  validate_inputs(field, prim, mu_mol);
  if (multi_src_ == nullptr || field.n_scalars() != multi_src_->n_scalars() ||
      field.n_scalars() != 2) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 2 変数輸送には n_scalars==2 と MultiTransportSource が必要");
  }
  const std::span<const double> phi0 = field.scalar(0);
  const std::span<const double> phi1 = field.scalar(1);
  const bool use_shared_grad =
      (shared_grad_ != nullptr && shared_grad_->n_cells() == mesh_.n_cells);

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    if (!use_shared_grad) {
      u_scalar_[c] = prim[c].u;
      v_scalar_[c] = prim[c].v;
      w_scalar_[c] = prim[c].w;
    }
    nu_[c] = mu_mol[c] / prim[c].rho;
    rho_buf_[c] = prim[c].rho;
  });
  grad_.compute_scalar_gradients(phi0, grad_nu_);
  grad_.compute_scalar_gradients(phi1, grad_phi1_);
  if (!use_shared_grad) {
    grad_.compute_scalar_gradients(u_scalar_, grad_u_);
    grad_.compute_scalar_gradients(v_scalar_, grad_v_);
    grad_.compute_scalar_gradients(w_scalar_, grad_w_);
  }
  grad_.compute_scalar_gradients(rho_buf_, grad_rho_);
  const std::span<const double> gu_ref =
      use_shared_grad ? shared_grad_->grad_u() : std::span<const double>(grad_u_);
  const std::span<const double> gv_ref =
      use_shared_grad ? shared_grad_->grad_v() : std::span<const double>(grad_v_);
  const std::span<const double> gw_ref =
      use_shared_grad ? shared_grad_->grad_w() : std::span<const double>(grad_w_);

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double gu[3] = {gu_ref[3 * c], gu_ref[3 * c + 1], gu_ref[3 * c + 2]};
    const double gv[3] = {gv_ref[3 * c], gv_ref[3 * c + 1], gv_ref[3 * c + 2]};
    const double gw[3] = {gw_ref[3 * c], gw_ref[3 * c + 1], gw_ref[3 * c + 2]};
    omega_[c] = vorticity_magnitude_3d(gu, gv, gw);
    const double g0_dot_g1 = grad_nu_[3 * c] * grad_phi1_[3 * c] +
                             grad_nu_[3 * c + 1] * grad_phi1_[3 * c + 1] +
                             grad_nu_[3 * c + 2] * grad_phi1_[3 * c + 2];
    const double g1_sq = grad_phi1_[3 * c] * grad_phi1_[3 * c] +
                         grad_phi1_[3 * c + 1] * grad_phi1_[3 * c + 1] +
                         grad_phi1_[3 * c + 2] * grad_phi1_[3 * c + 2];
    const MultiTransportCellContext ctx{
        .phi = {phi0[c], phi1[c]},
        .d_wall = dist_.at(ci),
        .nu = nu_[c],
        .mu_mol = mu_mol[c],
        .rho = prim[c].rho,
        .du_dx = gu[0], .du_dy = gu[1], .dv_dx = gv[0], .dv_dy = gv[1],
        .omega_vort = omega_[c],
        .grad_phi0_dot_grad_phi1 = g0_dot_g1,
        .cell = ci,
        .du_dz = gu[2], .dv_dz = gv[2], .dw_dx = gw[0], .dw_dy = gw[1], .dw_dz = gw[2],
        .grad_phi1_sq = g1_sq};
    MultiTransportCellResult res;
    multi_src_->evaluate_cell(ctx, res);
    for (int s = 0; s < 2; ++s) {
      multi_diff_[s][c] = res.diffusivity[s];
      multi_s_[s][c] = res.s_explicit[s];
      multi_lam_[s][c] = res.d_implicit[s];
    }
  });
}

void ScalarTransport::prepare_multi_scalar(int s, const TurbField& field,
                                           std::span<const Primitive> prim,
                                           const ScalarTransportSpec& spec) const {
  const std::span<const double> phi = field.scalar(s);
  const std::vector<double>& grad_s = (s == 0) ? grad_nu_ : grad_phi1_;
  const std::vector<double>& diff_c = multi_diff_[s];
  const TurbBcSet* bc_set = bc_per_scalar_[s];

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    diag_spatial_[c] = 0.0;
    lam_sum_[c] = 0.0;
    dt_c_[c] = 0.0;
    dt_denom_[c] = 0.0;
  });
  std::fill(off_coef_.begin(), off_coef_.end(), 0.0);
  std::fill(lam_off_.begin(), lam_off_.end(), 0.0);

  const long long n_faces = static_cast<long long>(faces_.size());
  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    const std::size_t o = static_cast<std::size_t>(faces_[fi].owner);
    face_ext_[fi] = (1.0 - faces_[fi].active) * phi[o];
    face_bc_[fi] = 0.0;
  });
  static const TurbPreserveBc kPreserve;
  for (const BoundaryPatch& patch : mesh_.patches) {
    const TurbBc* resolved = (bc_set != nullptr) ? bc_set->find(patch.name) : nullptr;
    const TurbBc& effective = (resolved != nullptr) ? *resolved : kPreserve;
    const double flag = (resolved != nullptr) ? 1.0 : 0.0;
    const long long npf = static_cast<long long>(patch.face_ids.size());
    parallel_for(0, npf, [&](long long k) {
      const long long fid = patch.face_ids[static_cast<std::size_t>(k)];
      const std::size_t ci = bnd_face_conn_[static_cast<std::size_t>(fid)];
      const std::size_t o = static_cast<std::size_t>(faces_[ci].owner);
      face_ext_[ci] = effective.face_value(phi[o], nu_[o], dist_.at(static_cast<long long>(o)));
      face_bc_[ci] = flag;
    });
  }

  grad_.compute_scalar_gradients(diff_c, grad_diff_);
  const bool use_shared_grad =
      (shared_grad_ != nullptr && shared_grad_->n_cells() == mesh_.n_cells);
  const std::span<const double> gu_ref =
      use_shared_grad ? shared_grad_->grad_u() : std::span<const double>(grad_u_);
  const std::span<const double> gv_ref =
      use_shared_grad ? shared_grad_->grad_v() : std::span<const double>(grad_v_);
  const std::span<const double> gw_ref =
      use_shared_grad ? shared_grad_->grad_w() : std::span<const double>(grad_w_);

  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double a = f.active;
    const double dx_of = face_geom_[fi].centroid[0] - mesh_.cell_centroid[3 * o + 0];
    const double dy_of = face_geom_[fi].centroid[1] - mesh_.cell_centroid[3 * o + 1];
    const double dz_of = face_geom_[fi].centroid[2] - mesh_.cell_centroid[3 * o + 2];
    const double rho_bnd = std::max(
        prim[o].rho + grad_rho_[3 * o + 0] * dx_of + grad_rho_[3 * o + 1] * dy_of +
            grad_rho_[3 * o + 2] * dz_of,
        1e-12);
    const double u_bnd = prim[o].u + gu_ref[3 * o + 0] * dx_of +
                         gu_ref[3 * o + 1] * dy_of + gu_ref[3 * o + 2] * dz_of;
    const double v_bnd = prim[o].v + gv_ref[3 * o + 0] * dx_of +
                         gv_ref[3 * o + 1] * dy_of + gv_ref[3 * o + 2] * dz_of;
    const double w_bnd = prim[o].w + gw_ref[3 * o + 0] * dx_of +
                         gw_ref[3 * o + 1] * dy_of + gw_ref[3 * o + 2] * dz_of;
    const double rho_f = a * 0.5 * (prim[o].rho + prim[n].rho) + (1.0 - a) * rho_bnd;
    const double u_f = a * 0.5 * (prim[o].u + prim[n].u) + (1.0 - a) * u_bnd;
    const double v_f = a * 0.5 * (prim[o].v + prim[n].v) + (1.0 - a) * v_bnd;
    const double w_f = a * 0.5 * (prim[o].w + prim[n].w) + (1.0 - a) * w_bnd;
    const double udotn = u_f * f.area_vec[0] + v_f * f.area_vec[1] + w_f * f.area_vec[2];
    face_mdot_[fi] = rho_f * udotn;

    const double diff_bnd = std::max(
        diff_c[o] + grad_diff_[3 * o + 0] * dx_of + grad_diff_[3 * o + 1] * dy_of +
            grad_diff_[3 * o + 2] * dz_of,
        1e-30);
    const double diff_f = a * 0.5 * (diff_c[o] + diff_c[n]) + (1.0 - a) * diff_bnd;
    face_coef_[fi] = diff_f * f.area / (f.d_owner + f.d_neighbour);
  });

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const std::size_t pb = cell_face_ptr_[c];
    const std::size_t pe = cell_face_ptr_[c + 1];
    double dt_den = 0.0, diag_s = 0.0, l_sum = 0.0;
    for (std::size_t p = pb; p < pe; ++p) {
      const std::size_t fi = cell_face_idx_[p];
      const FaceConn& f = faces_[fi];
      const double mdot = face_mdot_[fi];
      const double coef = face_coef_[fi];
      const double a = f.active;
      const double h = face_bc_[fi];
      const double wpos = std::max(mdot, 0.0);
      const double wneg = std::min(mdot, 0.0);
      const double active_bc = a + (1.0 - a) * h;
      const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
      const double conv_e = active_bc * wneg;
      const double diff_coef = active_bc * coef;
      const double face_dt = std::abs(mdot) + coef;
      const double lam_f = std::abs(mdot) + 2.0 * coef;
      if (cell_face_is_owner_[p]) {
        dt_den += face_dt;
        diag_s += conv_o + diff_coef;
        if (a > 0.0) {
          off_coef_[f.owner_k] += conv_e - diff_coef;
          l_sum += lam_f;
          lam_off_[f.owner_k] += lam_f;
        }
      } else {
        dt_den += a * face_dt;
        diag_s += a * (-conv_e + diff_coef);
        if (a > 0.0) {
          off_coef_[f.neighbour_k] += -conv_o - diff_coef;
          l_sum += lam_f;
          lam_off_[f.neighbour_k] += lam_f;
        }
      }
    }
    dt_denom_[c] = dt_den;
    diag_spatial_[c] = diag_s;
    lam_sum_[c] = l_sum;
    dt_c_[c] = spec.cfl * mesh_.cell_volume[c] * prim[c].rho /
               std::max(dt_den, std::numeric_limits<double>::min());
  });

  recon_->reconstruct(mesh_, face_geom_, phi, grad_s, face_ext_, face_bc_, phi_L_, phi_R_);

  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double mdot = face_mdot_[fi];
    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    const double a = f.active;
    const double h = face_bc_[fi];
    const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
    const double conv_e = (a + (1.0 - a) * h) * wneg;
    const double other_phi = a * phi[n] + (1.0 - a) * face_ext_[fi];
    face_conv_corr_[fi] = (wpos * phi_L_[fi] + wneg * phi_R_[fi]) -
                          (conv_o * phi[o] + conv_e * other_phi);
  });

  std::copy(multi_s_[s].begin(), multi_s_[s].end(), s_src_.begin());
  std::copy(multi_lam_[s].begin(), multi_lam_[s].end(), lam_src_.begin());
}

}  // namespace rans
