// ============================================================================
// ① 役割 (Role):
//    ScalarTransport の実装。ν̂_old から係数を 1 回だけ作り、対流・拡散・源項を
//    各 1 本のループで組み立ててスカラー LU-SGS（増分量形）で陰 Euler を進める。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - prepare(): ∇ν̂, Ω=|∂v/∂x−∂u/∂y|, ν=μ_mol/ρ、面 mdot と拡散係数、
//      dt_c と陰化係数を step 入口で 1 回だけ計算（sweep 中は凍結）。
//      面係数確定後に ScalarReconstructor::reconstruct を 1 回呼び、
//      ΔF = F2_conv − F1_conv を面ごとに求めて右辺と残差へ載せる（陰行列は不変）。
//      境界面の外部 ν̂ は patch 名 → find() → face_value() をこの入口でだけ解決し、
//      面ループ内には find()・文字列比較・if 分岐を置かない。拡散は外部値を使った
//      2 点面差分（LU-SGS 線形化と同一作用素）で、係数の ν̂_f は内面が両セル中心の
//      算術平均、境界面が face_value() の面上値とし、双方とも 2 次精度で評価する。
//      LS 勾配は源項の c_b2/σ·|∇ν̂|² のみ。
//    - validate_inputs(): 場サイズに加えて全セル ρ>0 を検査（ν=μ_mol/ρ の inf 化と
//      入口 BC の TurbInletRatioBc 汚染を防ぐ）。ループ外の step 入口検証のみ。
//    - step(): (V/dt + A + VΛ)ν̂_new = V/dt·ν̂_old + V·s + 境界既知流束、A のオフ行列を
//      lower/upper へ分割し、accumulate_residual() が返す −R₂ を増分量 LU-SGS へ渡す。
//      陰行列の対角安定化 ½Σλ は右辺のラグ項 ½Σλ(φ_o−φ_nb) で打ち消し、
//      線形系残差 R = rhs − Aφ = −R₂ になる（R=0 ⇒ 増分 0 ⇒ 場は動かない）。
//      最後に clip_min(0)。クリップ発動数は直前にブール加算で数えるだけで、
//      解・係数・収束判定は不変。
//    - residual_l2(): √(Σ_c V_c·(R_c/V_c)²)（workspace.cpp:137-156 と同じ重み）。
//      residual_cells() を再利用するため L2 の数式・丸め順は不変。
//    - residual_cells() / net_boundary_flux_sum(): 診断・検証専用のアクセサ。
//      前者はセル別残差、後者は境界面流束の符号付き合計（内部面は寄与しない）。
//      両者は face_flux_at()（prepare() 後の凍結係数から 1 面の流束を計算）を共有する。
//      accumulate_residual() は step() と residual_cells() の共通経路で、
//      LU-SGS が解く線形系残差はこの 2 次残差の符号反転とビット一致する。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2 / Task 3
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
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

// SA の拡散係数 σ（temp1.tex）。SST は別タスクで別係数を渡す口を設ける。
constexpr double kSigma = 2.0 / 3.0;

}  // namespace

ScalarTransport::ScalarTransport(const Mesh& mesh, const IdealGas& gas,
                                 const WallDistanceField& dist,
                                 std::unique_ptr<ScalarReconstructor> recon)
    : mesh_(mesh),
      gas_(gas),
      dist_(dist),
      grad_(mesh),
      sgs_(mesh),
      recon_(std::move(recon)) {
  if (!recon_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "ScalarTransport: 再構成部品が null");
  }
  mesh.validate();
  if (dist.n_cells != mesh.n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 壁距離場のセル数がメッシュと一致しない");
  }
  // sentinel (-1.0) を源項へ渡さない。組立前の 1 回だけ検査する。
  dist.check_all_defined("ScalarTransport");

  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  stencils_ = build_ls_stencils(mesh);
  // 境界面の mesh 面 ID → faces_ 添字。prepare() の BC 解決で patch の face_ids を引く。
  bnd_face_conn_.assign(mesh.faces.size(), static_cast<std::size_t>(-1));

  // 周期面は faces 配列内で neighbour=-1 だが、周期ペアとして接続を張る。
  std::vector<unsigned char> periodic_face(mesh.faces.size(), 0);
  for (const PeriodicPair& pp : mesh.periodic_pairs) {
    periodic_face[static_cast<std::size_t>(pp.face_a)] = 1;
    periodic_face[static_cast<std::size_t>(pp.face_b)] = 1;
  }

  faces_.reserve(static_cast<std::size_t>(mesh.faces.size()) + mesh.periodic_pairs.size());
  face_geom_.reserve(faces_.capacity());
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
    ScalarFaceGeom g;
    g.owner = c.owner;
    g.neighbour = c.neighbour;
    std::copy_n(f.centroid, 3, g.centroid);
    std::copy_n(f.centroid, 3, g.centroid_nb);  // 内面は両中心が同一
    g.active = c.active;
    face_geom_.push_back(g);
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
    ScalarFaceGeom g;
    g.owner = c.owner;
    g.neighbour = c.neighbour;
    // 周期面は owner 側が face_a・neighbour 側が face_b の面中心を見る
    // （既存 MusclReconstructor::compute_faces の周期ペア処理と同じ対応）。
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
    c.neighbour = f.owner;  // preserve: 外部値 = owner 値。寄与は active=0 で消す。
    c.owner_k = stencils_[static_cast<std::size_t>(f.owner)].neighbours.size();
    c.neighbour_k = c.owner_k;  // セル末尾のダミースロット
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
    std::copy_n(f.centroid, 3, g.centroid_nb);  // 境界面は両中心が同一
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
  off_coef_.resize(nc);
  lam_off_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t n = stencils_[c].neighbours.size() + 1;  // +1 はダミー
    off_coef_[c].assign(n, 0.0);
    lam_off_[c].assign(n, 0.0);
  }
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
  // セル→隣接面 CSR を faces_ 添字昇順で構築（直列面ループと同一の加算順を保持）。
  cell_face_ptr_.assign(nc + 1, 0);
  for (std::size_t fi = 0; fi < faces_.size(); ++fi) {
    const FaceConn& f = faces_[fi];
    ++cell_face_ptr_[static_cast<std::size_t>(f.owner) + 1];
    if (f.active > 0.0) {
      ++cell_face_ptr_[static_cast<std::size_t>(f.neighbour) + 1];
    }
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
  step_lower_.resize(nc);
  step_upper_.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const std::size_t n = stencils_[c].neighbours.size();
    step_lower_[c].assign(n, 0.0);
    step_upper_[c].assign(n, 0.0);
  }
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
  // ν = μ_mol/ρ が inf 化すると入口 BC (ν̂_ext = ratio·ν) まで汚染される。
  // 計算ループの前で 1 回だけ検査する（NaN も >0 の否定で拾う）。
  for (std::size_t c = 0; c < nc; ++c) {
    if (!(prim[c].rho > 0.0)) {
      throw SolverError(ErrCode::InvalidParameter,
                        "ScalarTransport: 密度が正でない", std::to_string(c));
    }
  }
}

void ScalarTransport::prepare(const TurbField& field, std::span<const Primitive> prim,
                              std::span<const double> mu_mol,
                              const ScalarTransportSpec& spec) const {
  validate_inputs(field, prim, mu_mol);
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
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
    // 係数は毎ステップ作り直す。ここを忘れるとオフ行列がステップ間で累積し、
    // 対角（毎回ゼロに戻す）との対応が崩れて対流優勢で発散する（fix round 2）。
    std::fill(off_coef_[c].begin(), off_coef_[c].end(), 0.0);
    std::fill(lam_off_[c].begin(), lam_off_[c].end(), 0.0);
  });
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

  // 境界面の外部 ν̂ を step 入口で 1 回だけ確定する。
  // まず全面を preserve（境界は owner 値、内部は未使用の 0）で埋め（分岐なし）、
  // 登録済み patch だけ BC の face_value で上書きする。find() と文字列比較は
  // パッチ数回だけ呼び、内側の面ループには置かない。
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

  // 面ループ 1 本: 対流・拡散係数、dt 分母、ヤコビアンのオフ要素を同時に溜める。
  // ループ内には find()・文字列比較・if 分岐が無い（BC は上流で解決済み）。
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
    const double udotn = u_f * f.area_vec[0] + v_f * f.area_vec[1] + w_f * f.area_vec[2];
    // SA (単一スカラー) は非保存形 ∂ν̂/∂t + u·∇ν̂ = 拡散 + 源項（ρ なし）で定式化しているため、
    // 対流流束も ρ を掛けない u·n·A を使う（拡散・源項・dt_c と次元整合）。
    const double mdot = udotn;
    face_mdot_[fi] = mdot;

    const double h = face_bc_[fi];
    // 対流の相手側値は従前どおり（内面 = φ_nb、境界面 = 外部値）。
    const double other_phi = a * phi[n] + (1.0 - a) * face_ext_[fi];
    const double nu_f = 0.5 * (nu_[o] + nu_[n]);
    // 拡散係数は「面での ν̂」で評価する。内面は両セル中心の算術平均が面中心値
    // （直交格子で 2 次精度）。境界面の face_ext_ は BC の face_value() が返す
    // 面上の Dirichlet 値なので、これをそのまま ν̂_f に使う。0.5(φ_o+φ_ext) と
    // 平均すると評価点が面から h/4 内側へずれ、境界流束に O(h) 誤差が出る。
    // 内面・境界面を a の重みだけで切り替え、ループ内に分岐を置かない。
    const double nu_hat_f = a * 0.5 * (phi[o] + phi[n]) + (1.0 - a) * face_ext_[fi];
    const double delta = f.d_owner + f.d_neighbour;
    const double coef = (nu_f + nu_hat_f) / kSigma * f.area / delta;
    face_coef_[fi] = coef;

    const double wpos = std::max(mdot, 0.0);
    const double wneg = std::min(mdot, 0.0);
    // 内部は a=1、BC 登録境界は a=0,h=1、preserve は a=0,h=0。
    // 分岐なしで「拡散・上流 ext の有効」「owner の対流係数」を切り替える。
    const double active_bc = a + (1.0 - a) * h;
    const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
    const double conv_e = active_bc * wneg;
    const double diff_coef = active_bc * coef;
    // dt_c の対流寄与は |u_f·n_f|A_f（ρ は掛けない）。流束 mdot_f は ρ_f を保持する。
    const double face_dt = std::abs(udotn) + coef;

    // dt_c の分母には境界面も 1 回だけ計上する（preserve の拡散流束は 0 だが、
    // 係数そのものは安全側の時間刻み下限として残す）。面の項は owner 側へ入れ、
    // neighbour 側は active が 0 の境界面では加えない。
    dt_denom_[o] += face_dt;
    dt_denom_[n] += a * face_dt;

    diag_spatial_[o] += conv_o + diff_coef;
    off_coef_[o][f.owner_k] += conv_e - diff_coef;
    // 登録済み境界の ext 既知流束は face_ext_ に残し、face_flux_at() 経由で
    // 2 次残差（＝増分量系の右辺）へ入る。内部・preserve は係数 0 で無影響。

    diag_spatial_[n] += a * (-conv_e + diff_coef);
    off_coef_[n][f.neighbour_k] += a * (-conv_o - diff_coef);

    const double lam_f = std::abs(mdot) + 2.0 * coef;
    lam_sum_[o] += a * lam_f;
    lam_sum_[n] += a * lam_f;
    lam_off_[o][f.owner_k] += a * lam_f;
    lam_off_[n][f.neighbour_k] += a * lam_f;
  }

  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    dt_c_[c] = spec.cfl * mesh_.cell_volume[c] /
               std::max(dt_denom_[c], std::numeric_limits<double>::min());
  });

  // 対流の 2 次化: 面値再構成は全面 1 括り・仮想呼び出し 1 回（面ループ外）。
  // grad_nu_ は先頭で計算済みの LS 勾配（grad3[3c+k] layout）をそのまま渡す。
  recon_->reconstruct(mesh_, face_geom_, phi, grad_nu_, face_ext_, face_bc_, phi_L_, phi_R_);

  // ΔF = F2_conv − F1_conv（拡散項は 1 次のまま変更しない）。
  //   F1_conv = conv_o·φ_o + conv_e·other
  //   F2_conv = wpos·phi_L + wneg·phi_R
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
    const double f1_conv = conv_o * phi[o] + conv_e * other_phi;
    const double f2_conv = wpos * phi_L_[fi] + wneg * phi_R_[fi];
    face_conv_corr_[fi] = f2_conv - f1_conv;
  });

  // 源項のモデル選択はループ外で 1 回だけ解決する（ループ内は evaluate のみ）。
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

// 陰行列 A = D − lower − upper のみを組み立てる。右辺は残差アクセサから得るため、
// ここでは phi も rhs も受け取らない（Task 6b で増分量形へ変更）。
// lower / upper は前進・後退で役割が異なるが同一型なので誤 swap を明示的に抑制する。
// NOLINTBEGIN(bugprone-easily-swappable-parameters)
void ScalarTransport::assemble_system(std::vector<double>& diag,
                                      std::vector<std::vector<double>>& lower,
                                      std::vector<std::vector<double>>& upper,
                                      std::span<const double> rho_weight) {
  const bool use_rho = !rho_weight.empty();
  const double lam_diag_factor = use_rho ? 2.0 : 1.0;
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const double vol = mesh_.cell_volume[c];
    const double inv_dt = 1.0 / dt_c_[c];
    const double rho_w = use_rho ? rho_weight[c] : 1.0;
    // 陰 Euler の時間項 V·ρ/dt（SA は ρ_w=1、SST は ρ_c）を対角へ入れる。
    // SST（use_rho=true）では ω 破壊項 βρω² の厳密ヤコビアン ∂/∂ω(βρω²)=2βρω に合わせて
    // 対角へ 2·V·Λ を入れ、増分量形 A·Δφ = −R の不動点を変えずに負値オーバーシュートを防ぐ。
    diag[c] = vol * rho_w * inv_dt + diag_spatial_[c] +
              lam_diag_factor * vol * lam_src_[c] + 0.5 * lam_sum_[c];
    const std::size_t n = stencils_[c].neighbours.size();
    if (lower[c].size() != n) lower[c].resize(n);
    if (upper[c].size() != n) upper[c].resize(n);
    for (std::size_t k = 0; k < n; ++k) {
      const double lu = 0.5 * lam_off_[c][k] - off_coef_[c][k];
      const double is_lower = static_cast<double>(stencils_[c].neighbours[k] < ci);
      lower[c][k] = is_lower * lu;
      upper[c][k] = (1.0 - is_lower) * lu;
    }
  });
}
// NOLINTEND(bugprone-easily-swappable-parameters)

void ScalarTransport::prepare_multi_fields(const TurbField& field,
                                           std::span<const Primitive> prim,
                                           std::span<const double> mu_mol) const {
  validate_inputs(field, prim, mu_mol);
  if (multi_src_ == nullptr || field.n_scalars() != multi_src_->n_scalars() ||
      field.n_scalars() != 2) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarTransport: 2 変数輸送には n_scalars==2 と MultiTransportSource が必要");
  }
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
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
    const MultiTransportCellContext ctx{
        .phi = {phi0[c], phi1[c]},
        .d_wall = dist_.at(ci),
        .nu = nu_[c],
        .mu_mol = mu_mol[c],
        .rho = prim[c].rho,
        .du_dx = gu[0],
        .du_dy = gu[1],
        .dv_dx = gv[0],
        .dv_dy = gv[1],
        .omega_vort = omega_[c],
        .grad_phi0_dot_grad_phi1 = g0_dot_g1,
        .cell = ci,
        .du_dz = gu[2],
        .dv_dz = gv[2],
        .dw_dx = gw[0],
        .dw_dy = gw[1],
        .dw_dz = gw[2]};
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
    std::fill(off_coef_[c].begin(), off_coef_[c].end(), 0.0);
    std::fill(lam_off_[c].begin(), lam_off_[c].end(), 0.0);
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

  // Pass 1: 面ごとの質量流束・拡散係数を並列計算（面別に一意）。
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
    const double delta = f.d_owner + f.d_neighbour;
    face_coef_[fi] = diff_f * f.area / delta;
  });

  // Pass 2: セル並列集約（faces_ 添字昇順 → 直列面ループとビット同一）＋局所時間刻み。
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const std::size_t pb = cell_face_ptr_[c];
    const std::size_t pe = cell_face_ptr_[c + 1];
    double dt_den = 0.0;
    double diag_s = 0.0;
    double l_sum = 0.0;
    auto& off_c = off_coef_[c];
    auto& lam_c = lam_off_[c];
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
        off_c[f.owner_k] += conv_e - diff_coef;
        l_sum += a * lam_f;
        lam_c[f.owner_k] += a * lam_f;
      } else {
        dt_den += a * face_dt;
        diag_s += a * (-conv_e + diff_coef);
        off_c[f.neighbour_k] += a * (-conv_o - diff_coef);
        l_sum += a * lam_f;
        lam_c[f.neighbour_k] += a * lam_f;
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
    const double f1_conv = conv_o * phi[o] + conv_e * other_phi;
    const double f2_conv = wpos * phi_L_[fi] + wneg * phi_R_[fi];
    face_conv_corr_[fi] = f2_conv - f1_conv;
  });

  std::copy(multi_s_[s].begin(), multi_s_[s].end(), s_src_.begin());
  std::copy(multi_lam_[s].begin(), multi_lam_[s].end(), lam_src_.begin());
}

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
  // 線形系残差 R = rhs − Aφ は補正込み 2 次残差の符号反転（−R₂）。
  // residual_cells() と同じ accumulate_residual() 経路なのでビット単位で一致する。
  accumulate_residual(field.scalar(0), step_residual_);
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    step_residual_[static_cast<std::size_t>(ci)] =
        -step_residual_[static_cast<std::size_t>(ci)];
  });
  // 1 sweep 固定。旧 line_sweeps>=2 は前進・後退とも前 sweep の解を読まないため
  // 数学的に no-op（2 回目以降は 1 回目と同一）で、API から削除した（5 章 Step 6）。
  if (spec.line_implicit) {
    sgs_.solve_line(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(0),
                    spec.line_implicit_sweeps);
  } else {
    sgs_.solve(step_diag_, step_residual_, step_lower_, step_upper_, field.scalar(0), 1);
  }
  // クリップ発動数を既存 clip_min に対して非分岐で計測する（D4: クリップ形は 1 種類のみ）。
  // ブール加算なのでセルループ内に if 分岐を置かない。値は書き換えず、解への影響はない。
  std::size_t clipped = 0;
  for (const double value : field.scalar(0)) {
    clipped += static_cast<std::size_t>(value < 0.0);
  }
  clip_cells_last_step_ = clipped;
  clip_cells_total_ += clipped;
  clip_steps_ += static_cast<std::size_t>(clipped > 0);
  field.clip_min(0, 0.0);  // クリップ形のみ（D4）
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
  // 1 次流束 + 対流の 2 次補正。residual_cells / residual_l2 /
  // net_boundary_flux_sum はすべてこの補正込み流束を読む。
  return (conv_o + diff_coef) * phi[o] + (conv_e - diff_coef) * other_phi +
         face_conv_corr_[fi];
}

void ScalarTransport::accumulate_residual(std::span<const double> phi,
                                          std::span<double> residual) const {
  const long long n_faces = static_cast<long long>(faces_.size());
  // Pass 1: 面流束を並列評価（面別に一意）。
  parallel_for(0, n_faces, [&](long long fi_ll) {
    const std::size_t fi = static_cast<std::size_t>(fi_ll);
    face_flux_buf_[fi] = face_flux_at(fi, phi);
  });
  // Pass 2: セル並列集約（faces_ 添字昇順 → 直列版とビット同一）＋体積源項。
  parallel_for(0, mesh_.n_cells, [&](long long ci) {
    const std::size_t c = static_cast<std::size_t>(ci);
    const std::size_t pb = cell_face_ptr_[c];
    const std::size_t pe = cell_face_ptr_[c + 1];
    double r = 0.0;
    for (std::size_t p = pb; p < pe; ++p) {
      const std::size_t fi = cell_face_idx_[p];
      if (cell_face_is_owner_[p]) {
        r += face_flux_buf_[fi];
      } else {
        r += -faces_[fi].active * face_flux_buf_[fi];
      }
    }
    const double vol = mesh_.cell_volume[c];
    r += vol * (lam_src_[c] * phi[c] - s_src_[c]);
    residual[c] = r;
  });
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

  // face_flux_at() の流束を対流と拡散へ分ける。face_flux_at() は
  //   (conv_o+diff)·φ_o + (conv_e−diff)·other + ΔF
  // なので、対流 = conv_o·φ_o + conv_e·other + ΔF、拡散 = diff·(φ_o − other)。
  // 合計は face_flux_at() と数学的に同一（結合法則の違いのみ）。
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
  // 診断専用。流束の組み立ては face_flux_at() の 1 本だけを使い、
  // 境界面（active=0）の正味流束を足す。内部面は active=1 で寄与しない。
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
    sum += vol * per_volume * per_volume;  // workspace.cpp:137-156 と同じ重み
  }
  out[0] = std::sqrt(sum);
  return out;
}

}  // namespace rans
