// ============================================================================
// ① 役割 (Role):
//    ScalarTransport のコア実装（平坦 CSR 構造構築・係数組立・増分量陰時間進行）。
//    診断・残差アクセサ群は scalar_transport_diagnostics.cpp へ分離している。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - ScalarTransport::ScalarTransport(): 平坦 CSR ステンシル・面接続・作業領域構築
//    - prepare() / prepare_multi_fields() / prepare_multi_scalar(): 3D 勾配・面流束組立
//    - assemble_system() / step(): 平坦 CSR 陰行列 A = D − L − U と増分量 LU-SGS/Line-SGS
// ③ 対応する設計書セクション (Design Reference):
//    - docs/redesign_traceability.md W3-02
// ============================================================================
#include "rans/turb/scalar_transport.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>

#include "rans/core/parallel_for.hpp"
#include "rans/core/profiler.hpp"
#include "rans/core/state.hpp"
#include "rans/turb/turb_bc.hpp"

namespace rans {
namespace {

constexpr double kSigma = 2.0 / 3.0;
constexpr std::size_t kNoSlot = static_cast<std::size_t>(-1);

}  // namespace

ScalarTransport::ScalarTransport(const Mesh& mesh, const IdealGas& gas,
                                 const WallDistanceField& dist,
                                 std::unique_ptr<ScalarReconstructor> recon)
    : mesh_(mesh), gas_(gas), dist_(dist), grad_(mesh), sgs_(mesh), recon_(std::move(recon)) {
  if (!recon_) {
    throw SolverError(ErrCode::InvalidParameter, "ScalarTransport: 再構成部品が null");
  }
  mesh.validate();
  if (dist.n_cells != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 壁距離場のセル数がメッシュと一致しない");
  }
  dist.check_all_defined("ScalarTransport");

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  stencil_csr_ = build_ls_stencils_csr(mesh);
  const std::size_t nnz = stencil_csr_.neighbours.size();
  bnd_face_conn_.assign(mesh.faces.size(), kNoSlot);

  std::vector<unsigned char> periodic_face(mesh.faces.size(), 0);
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    periodic_face[static_cast<std::size_t>(pp.face_a)] = 1;
    periodic_face[static_cast<std::size_t>(pp.face_b)] = 1;
  }

  faces_.reserve(mesh.faces.size() + mesh.periodic_pairs.size());
  face_geom_.reserve(faces_.capacity());
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    FaceConn c;
    c.owner = f.owner;
    c.neighbour = f.neighbour;
    c.owner_k = stencil_slot(f.owner, f.neighbour);
    c.neighbour_k = stencil_slot(f.neighbour, f.owner);
    std::copy_n(f.area_vec, 3, c.area_vec);
    c.area = f.area;
    c.d_owner = f.d_owner;
    c.d_neighbour = f.d_neighbour;
    c.active = 1.0;
    faces_.push_back(c);
    ScalarFaceGeom g;
    g.owner = c.owner;
    g.neighbour = c.neighbour;
    std::copy_n(f.centroid, 3, g.centroid);
    std::copy_n(f.centroid, 3, g.centroid_nb);
    g.active = c.active;
    face_geom_.push_back(g);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    FaceConn c;
    c.owner = pp.cell_a;
    c.neighbour = pp.cell_b;
    c.owner_k = stencil_slot(pp.cell_a, pp.cell_b);
    c.neighbour_k = stencil_slot(pp.cell_b, pp.cell_a);
    std::copy_n(fa.area_vec, 3, c.area_vec);
    c.area = fa.area;
    c.d_owner = fa.d_owner;
    c.d_neighbour = fb.d_owner;
    c.active = 1.0;
    faces_.push_back(c);
    ScalarFaceGeom g;
    g.owner = c.owner;
    g.neighbour = c.neighbour;
    std::copy_n(fa.centroid, 3, g.centroid);
    std::copy_n(fb.centroid, 3, g.centroid_nb);
    g.active = c.active;
    face_geom_.push_back(g);
  }
  for (long long fi = mesh.n_interior_faces;
       fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    if (periodic_face[static_cast<std::size_t>(fi)]) continue;
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    FaceConn c;
    c.owner = f.owner;
    c.neighbour = f.owner;
    c.owner_k = kNoSlot;
    c.neighbour_k = kNoSlot;
    std::copy_n(f.area_vec, 3, c.area_vec);
    c.area = f.area;
    c.d_owner = f.d_owner;
    c.d_neighbour = 0.0;
    c.active = 0.0;
    bnd_face_conn_[static_cast<std::size_t>(fi)] = faces_.size();
    faces_.push_back(c);
    ScalarFaceGeom g;
    g.owner = c.owner;
    g.neighbour = c.neighbour;
    std::copy_n(f.centroid, 3, g.centroid);
    std::copy_n(f.centroid, 3, g.centroid_nb);
    g.active = c.active;
    face_geom_.push_back(g);
  }

  diag_spatial_.assign(nc, 0.0);
  lam_sum_.assign(nc, 0.0);
  dt_c_.assign(nc, 0.0);
  face_mdot_.assign(faces_.size(), 0.0);
  face_coef_.assign(faces_.size(), 0.0);
  face_ext_.assign(faces_.size(), 0.0);
  face_bc_.assign(faces_.size(), 0.0);
  off_coef_.assign(nnz, 0.0);
  lam_off_.assign(nnz, 0.0);
  u_scalar_.assign(nc, 0.0);
  v_scalar_.assign(nc, 0.0);
  w_scalar_.assign(nc, 0.0);
  nu_.assign(nc, 0.0);
  omega_.assign(nc, 0.0);
  grad_nu_.assign(3 * nc, 0.0);
  grad_phi1_.assign(3 * nc, 0.0);
  grad_u_.assign(3 * nc, 0.0);
  grad_v_.assign(3 * nc, 0.0);
  grad_w_.assign(3 * nc, 0.0);
  grad_rho_.assign(3 * nc, 0.0);
  grad_diff_.assign(3 * nc, 0.0);
  s_src_.assign(nc, 0.0);
  lam_src_.assign(nc, 0.0);
  multi_diff_[0].assign(nc, 0.0);
  multi_diff_[1].assign(nc, 0.0);
  multi_s_[0].assign(nc, 0.0);
  multi_s_[1].assign(nc, 0.0);
  multi_lam_[0].assign(nc, 0.0);
  multi_lam_[1].assign(nc, 0.0);
  rho_buf_.assign(nc, 1.0);
  face_conv_corr_.assign(faces_.size(), 0.0);
  phi_L_.assign(faces_.size(), 0.0);
  phi_R_.assign(faces_.size(), 0.0);
  dt_denom_.assign(nc, 0.0);
  face_flux_buf_.assign(faces_.size(), 0.0);

  cell_face_ptr_.assign(nc + 1, 0);
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    ++cell_face_ptr_[static_cast<std::size_t>(f.owner) + 1];
    if (f.active > 0.0) ++cell_face_ptr_[static_cast<std::size_t>(f.neighbour) + 1];
  }
  for (std::size_t c = 0; c < nc; ++c) cell_face_ptr_[c + 1] += cell_face_ptr_[c];
  const std::size_t cf_nnz = cell_face_ptr_[nc];
  cell_face_idx_.resize(cf_nnz);
  cell_face_is_owner_.resize(cf_nnz);
  std::vector<std::size_t> cf_cur(cell_face_ptr_.begin(), cell_face_ptr_.begin() + nc);
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    const std::size_t po = cf_cur[static_cast<std::size_t>(f.owner)]++;
    cell_face_idx_[po] = fi;
    cell_face_is_owner_[po] = 1;
    if (f.active > 0.0) {
      const std::size_t pn = cf_cur[static_cast<std::size_t>(f.neighbour)]++;
      cell_face_idx_[pn] = fi;
      cell_face_is_owner_[pn] = 0;
    }
  }
  step_diag_.assign(nc, 0.0);
  step_residual_.assign(nc, 0.0);
  step_lower_.assign(nnz, 0.0);
  step_upper_.assign(nnz, 0.0);
}

void ScalarTransport::set_bc(int scalar_idx, const TurbBcSet* bc) {
  if (scalar_idx < 0 || scalar_idx >= 2) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarTransport::set_bc: scalar_idx out of range",
                      std::to_string(scalar_idx));
  }
  bc_per_scalar_[scalar_idx] = bc;
  if (scalar_idx == 0) bc_ = bc;
}

std::size_t ScalarTransport::stencil_slot(long long cell, long long other) const {
  const std::size_t c = static_cast<std::size_t>(cell);
  const std::size_t pb = stencil_csr_.row_ptr[c];
  const std::size_t pe = stencil_csr_.row_ptr[c + 1];
  for (std::size_t p = pb; p < pe; ++p) {
    if (stencil_csr_.neighbours[p] == other) return p;
  }
  throw SolverError(ErrCode::CountMismatch, "ScalarTransport: 隣接セルがステンシルに無い",
                    std::to_string(cell) + " -> " + std::to_string(other));
}

void ScalarTransport::prepare(const TurbField& field, std::span<const Primitive> prim,
                              std::span<const double> mu_mol,
                              const ScalarTransportSpec& spec) const {
  validate_inputs(field, prim, mu_mol);
  const std::span<const double> phi = field.scalar(0);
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
    diag_spatial_[c] = 0.0;
    lam_sum_[c] = 0.0;
    dt_c_[c] = 0.0;
    dt_denom_[c] = 0.0;
  });
  std::fill(off_coef_.begin(), off_coef_.end(), 0.0);
  std::fill(lam_off_.begin(), lam_off_.end(), 0.0);

  grad_.compute_scalar_gradients(phi, grad_nu_);
  if (!use_shared_grad) {
    grad_.compute_scalar_gradients(u_scalar_, grad_u_);
    grad_.compute_scalar_gradients(v_scalar_, grad_v_);
    grad_.compute_scalar_gradients(w_scalar_, grad_w_);
  }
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
  });

  const long long n_faces = static_cast<long long>(faces_.size());
  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    const std::size_t o = static_cast<std::size_t>(faces_[fi].owner);
    face_ext_[fi] = (1.0 - faces_[fi].active) * phi[o];
    face_bc_[fi] = 0.0;
  });
  static const TurbPreserveBc kPreserve;
  for (const BoundaryPatch& patch : mesh_.patches) {
    const TurbBc* resolved = (bc_ != nullptr) ? bc_->find(patch.name) : nullptr;
    const TurbBc& effective = (resolved != nullptr) ? *resolved : kPreserve;
    const double flag = (resolved != nullptr) ? 1.0 : 0.0;
    for (long long fid : patch.face_ids) {
      const std::size_t ci = bnd_face_conn_[static_cast<std::size_t>(fid)];
      const std::size_t o = static_cast<std::size_t>(faces_[ci].owner);
      face_ext_[ci] = effective.face_value(phi[o], nu_[o]);
      face_bc_[ci] = flag;
    }
  }

  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double a = f.active;
    const double dx_of = face_geom_[fi].centroid[0] - mesh_.cell_centroid[3 * o + 0];
    const double dy_of = face_geom_[fi].centroid[1] - mesh_.cell_centroid[3 * o + 1];
    const double dz_of = face_geom_[fi].centroid[2] - mesh_.cell_centroid[3 * o + 2];
    const double u_bnd = prim[o].u + gu_ref[3 * o + 0] * dx_of +
                         gu_ref[3 * o + 1] * dy_of + gu_ref[3 * o + 2] * dz_of;
    const double v_bnd = prim[o].v + gv_ref[3 * o + 0] * dx_of +
                         gv_ref[3 * o + 1] * dy_of + gv_ref[3 * o + 2] * dz_of;
    const double w_bnd = prim[o].w + gw_ref[3 * o + 0] * dx_of +
                         gw_ref[3 * o + 1] * dy_of + gw_ref[3 * o + 2] * dz_of;
    const double u_f = a * 0.5 * (prim[o].u + prim[n].u) + (1.0 - a) * u_bnd;
    const double v_f = a * 0.5 * (prim[o].v + prim[n].v) + (1.0 - a) * v_bnd;
    const double w_f = a * 0.5 * (prim[o].w + prim[n].w) + (1.0 - a) * w_bnd;
    const double mdot = u_f * f.area_vec[0] + v_f * f.area_vec[1] + w_f * f.area_vec[2];
    face_mdot_[fi] = mdot;

    const double h = face_bc_[fi];
    const double nu_f = 0.5 * (nu_[o] + nu_[n]);
    const double nu_hat_f = a * 0.5 * (phi[o] + phi[n]) + (1.0 - a) * face_ext_[fi];
    const double fn_f = (src_ != nullptr) ? src_->diffusion_factor(nu_hat_f, nu_f) : 1.0;
    const double delta = f.d_owner + f.d_neighbour;
    const double coef = (nu_f + fn_f * nu_hat_f) / kSigma * f.area / delta;
    face_coef_[fi] = coef;

    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    const double active_bc = a + (1.0 - a) * h;
    const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
    const double conv_e = active_bc * wneg;
    const double diff_coef = active_bc * coef;
    const double face_dt = std::abs(mdot) + coef;

    dt_denom_[o] += face_dt;
    dt_denom_[n] += a * face_dt;
    diag_spatial_[o] += conv_o + diff_coef;
    if (a > 0.0) {
      off_coef_[f.owner_k] += conv_e - diff_coef;
      diag_spatial_[n] += -conv_e + diff_coef;
      off_coef_[f.neighbour_k] += -conv_o - diff_coef;
      const double lam_f = std::abs(mdot) + 2.0 * coef;
      lam_sum_[o] += lam_f;
      lam_sum_[n] += lam_f;
      lam_off_[f.owner_k] += lam_f;
      lam_off_[f.neighbour_k] += lam_f;
    }
  }

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    dt_c_[c] = spec.cfl * mesh_.cell_volume[c] /
               std::max(dt_denom_[c], std::numeric_limits<double>::min());
  });

  recon_->reconstruct(mesh_, face_geom_, phi, grad_nu_, face_ext_, face_bc_, phi_L_, phi_R_);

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

  if (src_ != nullptr) {
    parallel_for(0, mesh_.n_cells, [&](long long ci) {
      const std::size_t c = static_cast<std::size_t>(ci);
      src_->evaluate(make_context(c, phi, prim), s_src_[c], lam_src_[c]);
    });
  } else {
    std::fill(s_src_.begin(), s_src_.end(), 0.0);
    std::fill(lam_src_.begin(), lam_src_.end(), 0.0);
  }
}

// NOLINTBEGIN(bugprone-easily-swappable-parameters)
void ScalarTransport::assemble_system(std::vector<double>& diag,
                                      std::vector<double>& lower,
                                      std::vector<double>& upper,
                                      std::span<const double> rho_weight) {
  const bool use_rho = !rho_weight.empty();
  const double lam_diag_factor = use_rho ? 2.0 : 1.0;
  const std::size_t nnz = stencil_csr_.neighbours.size();
  if (lower.size() != nnz) lower.resize(nnz);
  if (upper.size() != nnz) upper.resize(nnz);
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double vol = mesh_.cell_volume[c];
    const double inv_dt = 1.0 / dt_c_[c];
    const double rho_w = use_rho ? rho_weight[c] : 1.0;
    diag[c] = vol * rho_w * inv_dt + diag_spatial_[c] +
              lam_diag_factor * vol * lam_src_[c] + 0.5 * lam_sum_[c];
    const std::size_t pb = stencil_csr_.row_ptr[c];
    const std::size_t pe = stencil_csr_.row_ptr[c + 1];
    for (std::size_t p = pb; p < pe; ++p) {
      const double lu = 0.5 * lam_off_[p] - off_coef_[p];
      const double is_lower = static_cast<double>(stencil_csr_.neighbours[p] < ci);
      lower[p] = is_lower * lu;
      upper[p] = (1.0 - is_lower) * lu;
    }
  });
}
// NOLINTEND(bugprone-easily-swappable-parameters)

void ScalarTransport::step(TurbField& field, std::span<const Primitive> prim,
                           std::span<const double> mu_mol,
                           const ScalarTransportSpec& spec) {
  if (multi_src_ != nullptr) {
    {
      ScopedPhaseTimer t("turb.prepare_fields");
      prepare_multi_fields(field, prim, mu_mol);
    }
    std::size_t clipped = 0;
    for (int s = 0; s < 2; ++s) {
      {
        ScopedPhaseTimer t("turb.prepare_scalar");
        prepare_multi_scalar(s, field, prim, spec);
      }
      {
        ScopedPhaseTimer t("turb.assemble");
        assemble_system(step_diag_, step_lower_, step_upper_, rho_buf_);
      }
      {
        ScopedPhaseTimer t("turb.residual");
        accumulate_residual(field.scalar(s), step_residual_);
        parallel_for(0, mesh_.n_cells, [&](long long ci) {
          step_residual_[static_cast<std::size_t>(ci)] =
              -step_residual_[static_cast<std::size_t>(ci)];
        });
      }
      {
        ScopedPhaseTimer t("turb.sgs_solve");
        if (spec.line_implicit) {
          sgs_.solve_line(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(s),
                          spec.line_implicit_sweeps);
        } else {
          sgs_.solve(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(s), 1);
        }
      }
      const double floor_val = multi_src_->clip_floor(s);
      for (const double value : field.scalar(s)) {
        clipped += static_cast<std::size_t>(value < floor_val);
      }
      field.clip_min(s, floor_val);
    }
    clip_cells_last_step_ = clipped;
    clip_cells_total_ += clipped;
    clip_steps_ += static_cast<std::size_t>(clipped > 0);
    return;
  }

  validate_inputs(field, prim, mu_mol);
  prepare(field, prim, mu_mol, spec);
  assemble_system(step_diag_, step_lower_, step_upper_);
  accumulate_residual(field.scalar(0), step_residual_);
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    step_residual_[static_cast<std::size_t>(ci)] =
        -step_residual_[static_cast<std::size_t>(ci)];
  });
  if (spec.line_implicit) {
    sgs_.solve_line(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(0),
                    spec.line_implicit_sweeps);
  } else {
    sgs_.solve(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(0), 1);
  }
  const double floor_val = (src_ != nullptr) ? src_->clip_floor() : 0.0;
  std::size_t clipped = 0;
  if (std::isfinite(floor_val)) {
    for (const double value : field.scalar(0)) {
      clipped += static_cast<std::size_t>(value < floor_val);
    }
    field.clip_min(0, floor_val);
  }
  clip_cells_last_step_ = clipped;
  clip_cells_total_ += clipped;
  clip_steps_ += static_cast<std::size_t>(clipped > 0);
}

double ScalarTransport::face_flux_at(std::size_t fi, std::span<const double> phi) const {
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
  return (conv_o + diff_coef) * phi[o] + (conv_e - diff_coef) * other_phi +
         face_conv_corr_[fi];
}

void ScalarTransport::accumulate_residual(std::span<const double> phi,
                                          std::span<double> residual) const {
  const long long n_faces = static_cast<long long>(faces_.size());
  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    face_flux_buf_[fi] = face_flux_at(fi, phi);
  });
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const std::size_t pb = cell_face_ptr_[c];
    const std::size_t pe = cell_face_ptr_[c + 1];
    double r = 0.0;
    for (std::size_t p = pb; p < pe; ++p) {
      const std::size_t fi = cell_face_idx_[p];
      if (cell_face_is_owner_[p]) r += face_flux_buf_[fi];
      else r += -faces_[fi].active * face_flux_buf_[fi];
    }
    const double vol = mesh_.cell_volume[c];
    residual[c] = r + vol * (lam_src_[c] * phi[c] - s_src_[c]);
  });
}

}  // namespace rans
