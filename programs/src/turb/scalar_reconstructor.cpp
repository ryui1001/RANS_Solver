// ============================================================================
// ① 役割 (Role):
//    スカラー 1 成分の面値再構成（既存 1 次上流流束と等価な退化形と一般化
//    κ-MUSCL）の実装。面接続は呼び出し側から受け取る。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - FirstOrderScalarReconstructor::reconstruct():
//      phi_L = q[owner]、phi_R = a·q[neighbour] + (1−a)(h·external + (1−h)·q[owner])。
//      これにより wpos·phi_L + wneg·phi_R = conv_o·φ_o + conv_e·other が機械精度で成立。
//    - MusclScalarReconstructor::reconstruct():
//      q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]
//      q_{f,R} = q_R + φ_R[(1−κ)(∇q)_R·r_R + (κ/2)(q_L − q_R)]
//      r_L = centroid − x_L、r_R = centroid_nb − x_R（周期面では両面中心が異なる）。
//      面の active 重みで内面・周期面 (a=1) と境界面 (a=0) を分岐なしに切り替える。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 2
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.1
//    - 立石敦 博士論文 (2015) 第4章 §4.1.2 (van Leer / Blazek 一般化 κ-スキーム)
// ============================================================================
#include "rans/turb/scalar_reconstructor.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

#include "rans/core/state.hpp"

namespace rans {
namespace {

// ループ外で 1 回だけ呼ぶ入力検査。全配列は faces.size() 長（phi 含む）。
// NOLINTBEGIN(bugprone-easily-swappable-parameters): 統一 API の固定署名。
void validate_spans(const Mesh& mesh, std::span<const ScalarFaceGeom> faces,
                    std::span<const double> q, std::span<const double> grad3,
                    std::span<const double> external, std::span<const double> bc_flag,
                    std::span<double> phi_L, std::span<double> phi_R) {
  const auto nc = static_cast<std::size_t>(mesh.n_cells);
  const auto nf = faces.size();
  if (q.size() != nc || grad3.size() != 3 * nc || external.size() != nf ||
      bc_flag.size() != nf || phi_L.size() != nf || phi_R.size() != nf) {
    throw SolverError(ErrCode::CountMismatch,
                      "ScalarReconstructor: セル値・勾配・面配列の長さが不一致");
  }
}
// NOLINTEND(bugprone-easily-swappable-parameters)

}  // namespace

// NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
void FirstOrderScalarReconstructor::reconstruct(
    const Mesh& mesh, std::span<const ScalarFaceGeom> faces, std::span<const double> q,
    std::span<const double> grad3, std::span<const double> external,
    std::span<const double> bc_flag, std::span<double> phi_L,
    std::span<double> phi_R) const {
  validate_spans(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
  const std::size_t nf = faces.size();
  // 既存 1 次流束の conv_o = wpos + (1−a)(1−h)wneg、conv_e = (a+(1−a)h)wneg に
  // 対応する両側値。内面は neighbour、BC 登録は external、preserve は owner を読む。
  // 面ループ内には分岐が無く、重み a / h だけで切り替える。
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const ScalarFaceGeom& f = faces[fi];
    const double a = f.active;
    const double h = bc_flag[fi];
    const double qo = q[static_cast<std::size_t>(f.owner)];
    const double qn = q[static_cast<std::size_t>(f.neighbour)];
    const double ext = external[fi];
    phi_L[fi] = qo;
    phi_R[fi] = a * qn + (1.0 - a) * (h * ext + (1.0 - h) * qo);
  }
}
// NOLINTEND(bugprone-easily-swappable-parameters)

MusclScalarReconstructor::MusclScalarReconstructor(
    std::unique_ptr<ScalarSlopeLimiter> limiter, double kappa)
    : limiter_(std::move(limiter)), kappa_(kappa) {
  if (!limiter_) {
    throw SolverError(ErrCode::InvalidParameter,
                      "MusclScalarReconstructor requires a non-null ScalarSlopeLimiter");
  }
  if (!std::isfinite(kappa_)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "MusclScalarReconstructor requires finite kappa");
  }
}

// Dirichlet 登録面について、境界セルから領域内部へ 2 セル離れた添字を 1 回だけ探索する。
// 面中心 − セル中心 の逆向きが内側で、その方向の内面が最も近い内側隣接を与える。
// 厚み 1 の z 面のように内側 2 セルが無い面は重み 0 で補外を無効化する。
void MusclScalarReconstructor::ensure_boundary_cache(
    const Mesh& mesh, std::span<const ScalarFaceGeom> faces) const {
  if (bnd_mesh_ == &mesh && bnd_nfaces_ == faces.size()) return;
  bnd_mesh_ = &mesh;
  bnd_nfaces_ = faces.size();
  bnd_nb1_.assign(faces.size(), 0);
  bnd_nb2_.assign(faces.size(), 0);
  bnd_w_.assign(faces.size(), 0.0);
  auto find_inward = [&](long long cell, const double inward[3], long long exclude) {
    long long best = -1;
    double best_dot = 0.5;  // 内側成分が 0.5 未満なら採用しない
    const double cx = mesh.cell_centroid[3 * static_cast<std::size_t>(cell) + 0];
    const double cy = mesh.cell_centroid[3 * static_cast<std::size_t>(cell) + 1];
    const double cz = mesh.cell_centroid[3 * static_cast<std::size_t>(cell) + 2];
    const double len = std::sqrt(inward[0] * inward[0] + inward[1] * inward[1] +
                                 inward[2] * inward[2]);
    const double inv_len = 1.0 / std::max(len, std::numeric_limits<double>::min());
    for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      if (f.owner != cell && f.neighbour != cell) continue;
      const long long other = (f.owner == cell) ? f.neighbour : f.owner;
      if (other == exclude) continue;
      const double fx = f.centroid[0] - cx, fy = f.centroid[1] - cy, fz = f.centroid[2] - cz;
      const double dot = (fx * inward[0] + fy * inward[1] + fz * inward[2]) * inv_len /
                         std::max(f.d_owner, std::numeric_limits<double>::min());
      if (dot > best_dot) { best_dot = dot; best = other; }
    }
    return best;
  };
  for (std::size_t fi = 0; fi < faces.size(); ++fi) {
    if (faces[fi].active != 0.0) continue;
    const long long o = faces[fi].owner;
    const double inward[3] = {-(faces[fi].centroid[0] -
                                mesh.cell_centroid[3 * static_cast<std::size_t>(o) + 0]),
                              -(faces[fi].centroid[1] -
                                mesh.cell_centroid[3 * static_cast<std::size_t>(o) + 1]),
                              -(faces[fi].centroid[2] -
                                mesh.cell_centroid[3 * static_cast<std::size_t>(o) + 2])};
    const long long n1 = find_inward(o, inward, o);
    if (n1 < 0) continue;
    const long long n2 = find_inward(n1, inward, o);
    if (n2 < 0) continue;
    bnd_nb1_[fi] = n1;
    bnd_nb2_[fi] = n2;
    bnd_w_[fi] = 1.0;
  }
}

// NOLINTBEGIN(bugprone-easily-swappable-parameters): 基底クラスと同じ統一 API。
void MusclScalarReconstructor::reconstruct(
    const Mesh& mesh, std::span<const ScalarFaceGeom> faces, std::span<const double> q,
    std::span<const double> grad3, std::span<const double> external,
    std::span<const double> bc_flag, std::span<double> phi_L,
    std::span<double> phi_R) const {
  validate_spans(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  const std::size_t nf = faces.size();
  ensure_boundary_cache(mesh, faces);

  // 制限関数は全セル一括でループ外 1 回だけ呼ぶ（面ループ内では φ を読むだけ）。
  phi_.assign(nc, 0.0);
  limiter_->compute_limiters(mesh, q, grad3, phi_);

  const double one_minus_kappa = 1.0 - kappa_;
  const double half_kappa = 0.5 * kappa_;

  for (std::size_t fi = 0; fi < nf; ++fi) {
    const ScalarFaceGeom& f = faces[fi];
    // a: 内面・周期面 = 1、境界面 = 0（呼び出し側の active をそのまま重みとして読む）。
    const double a = f.active;
    // h: BC 登録面 = 1、preserve 面 = 0（境界面以外は未使用）。
    const double h = bc_flag[fi];

    const std::size_t io = static_cast<std::size_t>(f.owner);
    const std::size_t in = static_cast<std::size_t>(f.neighbour);
    const double* xo = &mesh.cell_centroid[3 * io];
    const double* xn = &mesh.cell_centroid[3 * in];
    // r_L は owner 側の面中心から、r_R は neighbour 側の面中心から各セル中心への
    // ベクトル（符号は既存 MusclReconstructor::compute_faces の周期ペア処理と同じ）。
    // 周期面では face_a / face_b の面中心が異なるため centroid_nb を使う。
    const double rL[3] = {f.centroid[0] - xo[0], f.centroid[1] - xo[1],
                          f.centroid[2] - xo[2]};
    const double rR[3] = {f.centroid_nb[0] - xn[0], f.centroid_nb[1] - xn[1],
                          f.centroid_nb[2] - xn[2]};

    const double qo = q[io];
    const double qn = q[in];
    const double ext = external[fi];
    // 相手側の値: 内面・周期面は隣接セル値、境界面は外部値（preserve では φ 側を 0 にする）。
    const double other_o = a * qn + (1.0 - a) * ext;
    const double other_n = a * qo + (1.0 - a) * ext;

    const std::size_t go = 3 * io;
    const std::size_t gn = 3 * in;
    const double gL = grad3[go] * rL[0] + grad3[go + 1] * rL[1] + grad3[go + 2] * rL[2];
    const double gR = grad3[gn] * rR[0] + grad3[gn + 1] * rR[1] + grad3[gn + 2] * rR[2];

    // 内面・BC 登録では φ を効かせ、preserve では φ = 0 として補正を消す。
    const double phi_o_eff = (a + (1.0 - a) * h) * phi_[io];
    const double phi_n_eff = a * phi_[in];
    const double recon_o =
        qo + phi_o_eff * (one_minus_kappa * gL + half_kappa * (other_o - qo));
    const double recon_n =
        qn + phi_n_eff * (one_minus_kappa * gR + half_kappa * (other_n - qn));

    phi_L[fi] = recon_o;
    // 内面・周期面は鏡像、BC 登録は外部値、preserve は owner 値（分岐なしの重みで選択）。
    phi_R[fi] = a * recon_n + (1.0 - a) * (h * ext + (1.0 - h) * qo);

    // Dirichlet 登録面の流出側 phi_L を内側 3 セルの二次補外へ置き換える。
    // 片側 LS 勾配由来の O(h²) を除く。流入側 phi_R は BC 規定の外部値を保持する。
    // 内面・preserve 面は重み 0 で不変（面ループ内に分岐を置かない）。
    const double w = h * bnd_w_[fi];
    const std::size_t i1 = static_cast<std::size_t>(bnd_nb1_[fi]);
    const std::size_t i2 = static_cast<std::size_t>(bnd_nb2_[fi]);
    const double d2 = q[i2] - 2.0 * q[i1] + q[io];
    // t = −0.5（面は内側ステンシルの反対側）。p(−0.5) − d2/12 が面上点値。
    const double quad = q[io] - 0.5 * (q[i1] - q[io]) + 0.375 * d2 - d2 / 12.0;
    phi_L[fi] = w * quad + (1.0 - w) * phi_L[fi];
  }
}
// NOLINTEND(bugprone-easily-swappable-parameters)

}  // namespace rans
