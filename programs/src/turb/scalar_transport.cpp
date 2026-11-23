// ============================================================================
// ① 役割 (Role):
//    ScalarTransport の実装。ν̂_old から係数を 1 回だけ作り、対流・拡散・源項を
//    各 1 本のループで組み立ててスカラー LU-SGS で陰 Euler を進める。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - prepare(): ∇ν̂, Ω=|∂v/∂x−∂u/∂y|, ν=μ_mol/ρ、面 mdot と拡散係数、
//      dt_c と陰化係数を step 入口で 1 回だけ計算（sweep 中は凍結）。
//      拡散は 2 点面差分 coef·(ν̂_n−ν̂_o)（LU-SGS 線形化と同一作用素）。
//      LS 勾配は源項の c_b2/σ·|∇ν̂|² にだけ使う。
//    - step(): (V/dt + A + VΛ)ν̂_new = V/dt·ν̂_old + V·s、A のオフ行列を
//      lower/upper へ分割して ScalarLineSgs::solve を呼び、最後に clip_min(0)。
//    - residual_l2(): √(Σ_c V_c·(R_c/V_c)²)（workspace.cpp:137-156 と同じ重み）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include "rans/turb/scalar_transport.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "rans/core/state.hpp"

namespace rans {
namespace {

// SA の拡散係数 σ（temp1.tex）。SST は別タスクで別係数を渡す口を設ける。
constexpr double kSigma = 2.0 / 3.0;

}  // namespace

ScalarTransport::ScalarTransport(const Mesh& mesh, const IdealGas& gas,
                                 const WallDistanceField& dist)
    : mesh_(mesh), gas_(gas), dist_(dist), grad_(mesh), sgs_(mesh) {
  mesh.validate();
  if (dist.n_cells != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 壁距離場のセル数がメッシュと一致しない");
  }
  // sentinel (-1.0) を源項へ渡さない。組立前の 1 回だけ検査する。
  dist.check_all_defined("ScalarTransport");

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  stencils_ = build_ls_stencils(mesh);

  // 周期面は faces 配列内で neighbour=-1 だが、周期ペアとして接続を張る。
  std::vector<unsigned char> periodic_face(mesh.faces.size(), 0);
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    periodic_face[static_cast<std::size_t>(pp.face_a)] = 1;
    periodic_face[static_cast<std::size_t>(pp.face_b)] = 1;
  }

  faces_.reserve(static_cast<std::size_t>(mesh.faces.size()) + mesh.periodic_pairs.size());
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    FaceConn c;
    c.owner = f.owner;
    c.neighbour = f.neighbour;
    c.owner_k = stencil_index(f.owner, f.neighbour);
    c.neighbour_k = stencil_index(f.neighbour, f.owner);
    std::copy_n(f.area_vec, 3, c.area_vec);
    c.area = f.area;
    c.d_owner = f.d_owner;
    c.d_neighbour = f.d_neighbour;
    c.active = 1.0;
    faces_.push_back(c);
  }
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    if (pp.cell_a == pp.cell_b) continue;  // 自己隣接は正味流束が 0
    const FaceGeom& fa = mesh.faces[static_cast<std::size_t>(pp.face_a)];
    const FaceGeom& fb = mesh.faces[static_cast<std::size_t>(pp.face_b)];
    FaceConn c;
    c.owner = pp.cell_a;
    c.neighbour = pp.cell_b;
    c.owner_k = stencil_index(pp.cell_a, pp.cell_b);
    c.neighbour_k = stencil_index(pp.cell_b, pp.cell_a);
    std::copy_n(fa.area_vec, 3, c.area_vec);
    c.area = fa.area;
    c.d_owner = fa.d_owner;
    c.d_neighbour = fb.d_owner;
    c.active = 1.0;
    faces_.push_back(c);
  }
  for (long long fi = mesh.n_interior_faces;
       fi < static_cast<long long>(mesh.faces.size()); ++fi) {
    if (periodic_face[static_cast<std::size_t>(fi)]) continue;
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    FaceConn c;
    c.owner = f.owner;
    c.neighbour = f.owner;  // preserve: 外部値 = owner 値。寄与は active=0 で消す。
    c.owner_k = stencils_[static_cast<std::size_t>(f.owner)].neighbours.size();
    c.neighbour_k = c.owner_k;  // セル末尾のダミースロット
    std::copy_n(f.area_vec, 3, c.area_vec);
    c.area = f.area;
    c.d_owner = f.d_owner;
    c.d_neighbour = 0.0;
    c.active = 0.0;
    faces_.push_back(c);
  }

  diag_spatial_.assign(nc, 0.0);
  lam_sum_.assign(nc, 0.0);
  dt_c_.assign(nc, 0.0);
  face_mdot_.assign(faces_.size(), 0.0);
  face_coef_.assign(faces_.size(), 0.0);
  off_coef_.resize(nc);
  lam_off_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t n = stencils_[c].neighbours.size() + 1;  // +1 はダミー
    off_coef_[c].assign(n, 0.0);
    lam_off_[c].assign(n, 0.0);
  }
  u_scalar_.assign(nc, 0.0);
  v_scalar_.assign(nc, 0.0);
  nu_.assign(nc, 0.0);
  omega_.assign(nc, 0.0);
  grad_nu_.assign(3 * nc, 0.0);
  grad_u_.assign(3 * nc, 0.0);
  grad_v_.assign(3 * nc, 0.0);
  s_src_.assign(nc, 0.0);
  lam_src_.assign(nc, 0.0);
}

std::size_t ScalarTransport::stencil_index(long long cell, long long other) const {
  const auto& neighbours = stencils_[static_cast<std::size_t>(cell)].neighbours;
  for (std::size_t k = 0; k < neighbours.size(); ++k) {
    if (neighbours[k] == other) return k;
  }
  throw SolverError(ErrCode::InvalidMesh,
                    "ScalarTransport: 面の両セルが最小二乗ステンシルに無い",
                    std::to_string(cell) + " -> " + std::to_string(other));
}

void ScalarTransport::validate_inputs(const TurbField& field,
                                      std::span<const Primitive> prim,
                                      std::span<const double> mu_mol) const {
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  if (field.n_cells() != nc || field.n_scalars() < 1 || prim.size() != nc ||
      mu_mol.size() != nc) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 場・原始変数・分子粘性のサイズが不一致");
  }
}

void ScalarTransport::prepare(const TurbField& field, std::span<const Primitive> prim,
                              std::span<const double> mu_mol,
                              const ScalarTransportSpec& spec) const {
  validate_inputs(field, prim, mu_mol);
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  const std::span<const double> phi = field.scalar(0);

  // スカラー勾配は既存 LeastSquaresGradient と同じステンシル・同じ丸め順。
  for (std::size_t c = 0; c < nc; ++c) {
    u_scalar_[c] = prim[c].u;
    v_scalar_[c] = prim[c].v;
    nu_[c] = mu_mol[c] / prim[c].rho;
  }
  grad_.compute_scalar_gradients(phi, grad_nu_);
  grad_.compute_scalar_gradients(u_scalar_, grad_u_);
  grad_.compute_scalar_gradients(v_scalar_, grad_v_);
  std::fill(diag_spatial_.begin(), diag_spatial_.end(), 0.0);
  std::fill(lam_sum_.begin(), lam_sum_.end(), 0.0);
  std::fill(dt_c_.begin(), dt_c_.end(), 0.0);
  std::vector<double> dt_denom(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    omega_[c] = std::abs(grad_v_[3 * c] - grad_u_[3 * c + 1]);
  }

  // 面ループ 1 本: 対流・拡散係数、dt 分母、ヤコビアンのオフ要素を同時に溜める。
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double rho_f = 0.5 * (prim[o].rho + prim[n].rho);
    const double u_f = 0.5 * (prim[o].u + prim[n].u);
    const double v_f = 0.5 * (prim[o].v + prim[n].v);
    const double w_f = 0.5 * (prim[o].w + prim[n].w);
    const double udotn = u_f * f.area_vec[0] + v_f * f.area_vec[1] + w_f * f.area_vec[2];
    const double mdot = rho_f * udotn;
    face_mdot_[fi] = mdot;

    const double nu_f = 0.5 * (nu_[o] + nu_[n]);
    const double nu_hat_f = 0.5 * (phi[o] + phi[n]);
    const double delta = f.d_owner + f.d_neighbour;
    const double coef = (nu_f + nu_hat_f) / kSigma * f.area / delta;
    face_coef_[fi] = coef;

    const double a = f.active;
    const double b = 1.0 - a;
    const double ceff = a * coef;
    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    // dt_c の対流寄与は |u_f·n_f|A_f（ρ は掛けない）。流束 mdot_f は ρ_f を保持する。
    const double face_dt = std::abs(udotn) + coef;

    // dt_c の分母には境界面も 1 回だけ計上する（preserve の拡散流束は 0 だが、
    // 係数そのものは安全側の時間刻み下限として残す）。面の項は owner 側へ入れ、
    // neighbour 側は active が 0 の境界面では加えない。
    dt_denom[o] += face_dt;
    dt_denom[n] += a * face_dt;

    diag_spatial_[o] += wpos + b * wneg + ceff;
    off_coef_[o][f.owner_k] += a * (wneg - ceff);
    diag_spatial_[n] += a * (-wneg + ceff);
    off_coef_[n][f.neighbour_k] += a * (-wpos - ceff);

    const double lam_f = std::abs(mdot) + 2.0 * coef;
    lam_sum_[o] += a * lam_f;
    lam_sum_[n] += a * lam_f;
    lam_off_[o][f.owner_k] += a * lam_f;
    lam_off_[n][f.neighbour_k] += a * lam_f;
  }

  for (std::size_t c = 0; c < nc; ++c) {
    dt_c_[c] = spec.cfl * mesh_.cell_volume[c] /
               std::max(dt_denom[c], std::numeric_limits<double>::min());
  }

  // 源項のモデル選択はループ外で 1 回だけ解決する（ループ内は evaluate のみ）。
  if (src_ != nullptr) {
    for (std::size_t c = 0; c < nc; ++c) {
      const TransportCellContext ctx{phi[c], dist_.at(static_cast<long long>(c)), nu_[c],
                                     prim[c].rho, omega_[c],
                                     grad_nu_[3 * c] * grad_nu_[3 * c] +
                                         grad_nu_[3 * c + 1] * grad_nu_[3 * c + 1] +
                                         grad_nu_[3 * c + 2] * grad_nu_[3 * c + 2]};
      src_->evaluate(ctx, s_src_[c], lam_src_[c]);
    }
  } else {
    std::fill(s_src_.begin(), s_src_.end(), 0.0);
    std::fill(lam_src_.begin(), lam_src_.end(), 0.0);
  }
}

// diag と rhs は役割が異なり、計画書 Task 2 固定の並びを維持する。
// NOLINTBEGIN(bugprone-easily-swappable-parameters)
void ScalarTransport::assemble_system(std::span<const double> phi,
                                      std::vector<double>& diag, std::vector<double>& rhs,
                                      std::vector<std::vector<double>>& lower,
                                      std::vector<std::vector<double>>& upper) {
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh_.cell_volume[c];
    const double inv_dt = 1.0 / dt_c_[c];
    rhs[c] = vol * inv_dt * phi[c] + vol * s_src_[c];
    // 陰 Euler の時間項 V/dt を対角へ入れる（lusgs_integrator の cell_diag_add 相当）。
    diag[c] = vol * inv_dt + diag_spatial_[c] + vol * lam_src_[c] + 0.5 * lam_sum_[c];
    const std::size_t n = stencils_[c].neighbours.size();
    lower[c].assign(n, 0.0);
    upper[c].assign(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
      const double lu = 0.5 * lam_off_[c][k] - off_coef_[c][k];
      const double is_lower = static_cast<double>(stencils_[c].neighbours[k] <
                                                  static_cast<long long>(c));
      lower[c][k] = is_lower * lu;
      upper[c][k] = (1.0 - is_lower) * lu;
    }
  }
}
// NOLINTEND(bugprone-easily-swappable-parameters)

void ScalarTransport::step(TurbField& field, std::span<const Primitive> prim,
                           std::span<const double> mu_mol,
                           const ScalarTransportSpec& spec) {
  validate_inputs(field, prim, mu_mol);
  prepare(field, prim, mu_mol, spec);
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  std::vector<double> diag(nc), rhs(nc);
  std::vector<std::vector<double>> lower(nc), upper(nc);
  assemble_system(field.scalar(0), diag, rhs, lower, upper);
  sgs_.solve(diag, rhs, lower, upper, field.scalar(0), spec.line_sweeps);
  field.clip_min(0, 0.0);  // クリップ形のみ（D4）
}

std::vector<double> ScalarTransport::residual_l2(const TurbField& field,
                                                 std::span<const Primitive> prim,
                                                 std::span<const double> mu_mol) const {
  const ScalarTransportSpec default_spec;
  prepare(field, prim, mu_mol, default_spec);
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  const std::span<const double> phi = field.scalar(0);
  std::vector<double> residual(nc, 0.0);

  // 面ループ 1 本: 準備済みの凍結係数から空間残差を組み立てる。
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    const std::size_t o = static_cast<std::size_t>(f.owner);
    const std::size_t n = static_cast<std::size_t>(f.neighbour);
    const double mdot = face_mdot_[fi];
    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    const double a = f.active;
    const double ceff = a * face_coef_[fi];
    const double conv = wpos * phi[o] + wneg * phi[n];
    const double diff = ceff * (phi[o] - phi[n]);
    residual[o] += conv + diff;
    residual[n] += a * (-conv - diff);
  }
  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh_.cell_volume[c];
    residual[c] += vol * (lam_src_[c] * phi[c] - s_src_[c]);
  }
  std::vector<double> out(static_cast<std::size_t>(field.n_scalars()), 0.0);
  double sum = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh_.cell_volume[c];
    const double per_volume = residual[c] / vol;
    sum += vol * per_volume * per_volume;  // workspace.cpp:137-156 と同じ重み
  }
  out[0] = std::sqrt(sum);
  return out;
}

}  // namespace rans
