// ============================================================================
// ① 役割 (Role):
//    速度場・圧力場を既知の製造解へ固定した SA スカラー輸送の MMS 検証ドライバ。
//    3 格子系列で ν̂ 場の L2 / L∞ 誤差と空間収束次数 p_obs を実測する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - 製造解 ν̂ = ν0 + αx + βy + γ(x²+y²)（勾配が零にならない滑らかな正値場）、
//      速度 u = U0 + S y, v = V0 − S x（発散零・Ω = 2S）、ρ と ν は一定、
//      壁距離 d(x,y) は滑らかな正値場を WallDistanceField へ直接注入する。
//    - 製造源の導出: コードの定常残差は
//      R_c/V = ∇·(ρuν̂) − ∇·((ν+ν̂)/σ ∇ν̂) + Λν̂ − s_SA（SaModel の s_out）。
//      これを零にする明示源を S = ∇·(ρuν̂) − ∇·((ν+ν̂)/σ∇ν̂) + Λν̂ − s_SA と置き、
//      TransportSource::evaluate で s_out += S、Λ はそのまま返す。
//      「残差の符号反転」とは s_SA − Λν̂ を打ち消す向きに源を足す操作に対応する。
//      ρ 一定・∇·u=0 なので ∇·(ρuν̂) = ρ(u·∂xν̂ + v·∂yν̂)。
//      ∇·((ν+ν̂)/σ∇ν̂) = ((ν+ν̂)/σ)∇²ν̂ + |∇ν̂|²/σ。
//    - Dirichlet 境界: ν̂ は各境界で「セル中心値＋一定のずれ」になるよう設計したため、
//      外部値は face_value(interior) = interior + shift（patch ごとの定数）で与える。
//    - 収束: 検証ファイル内の行列を明示しない Newton–GMRES で residual_cells() を零にする。
//      製品 step() は絶対値 φ を解き LU-SGS の分割誤差が残るため、その不動点は
//      残差零と一致しない（実測は docs/s6_implementation.md に記録）。
//    - 診断: 残差低下桁数、E_L2 / E_L∞、p_obs、クリップ発動数
//      （clip_cells_total / clip_steps と製品 step() のカウンタ）を格子ごとに記録する。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md §7.1
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 6
//    - openspec/changes/s6-turbulence-2d/design.md D4
// ============================================================================
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {

using namespace rans;

// 製造解の定数（無次元）。ν̂ の範囲は [0.10, 0.16] でゼロから十分離れており、
// 勾配は (0.03+0.02x, 0.02+0.02y) で臨界点を持たない（Ruling 7・設計書 6.2）。
// ν̂/ν ≒ 25 として r を 10 のクリップへ乗せない範囲に保ち、SA 源の剛性を抑える。
constexpr double kL = 1.0;
constexpr double kNu0 = 0.10, kAlpha = 0.03, kBeta = 0.02, kGamma = 0.01;
constexpr double kU0 = 2.0, kV0 = 0.5, kShear = 1.0;
constexpr double kRho = 1.0, kNu = 0.004;
constexpr double kSigma = SaModel::kSigma;

double nu_exact(double x, double y) {
  return kNu0 + kAlpha * x + kBeta * y + kGamma * (x * x + y * y);
}

double wall_exact(double x, double y) {
  return 0.5 + 0.1 * (1.0 + std::sin(M_PI * x / kL) * std::cos(M_PI * y / kL));
}

// ν̂ のセル平均（4 点 Gauss のテンソル積）。有限体解はセル平均を近似するため、
// 誤差比較の参照値として点値ではなく平均値を使う。
double nu_cell_average(double cx, double cy, double hx, double hy) {
  static constexpr double xg[4] = {-0.8611363115940526, -0.3399810435848563,
                                    0.3399810435848563, 0.8611363115940526};
  static constexpr double wg[4] = {0.3478548451374538, 0.6521451548625461,
                                    0.6521451548625461, 0.3478548451374538};
  double sum = 0.0;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      sum += wg[i] * wg[j] *
             nu_exact(cx + 0.5 * hx * xg[i], cy + 0.5 * hy * xg[j]);
    }
  }
  return 0.25 * sum;
}

struct AnalyticTerms {
  double conv = 0.0;    // ∇·(ρuν̂)
  double diff = 0.0;    // ∇·((ν+ν̂)/σ∇ν̂)
  double s_sa = 0.0;    // SaModel::evaluate の s_out
  double lam = 0.0;     // SaModel::evaluate の陰係数 Λ
  double s_mms = 0.0;   // 製造源（s_out へ加算する分）
  double residual = 0.0;  // 解析残差 conv − diff + Λν̂ − s_SA − S
};

// 製造源とその自己無撞着性を 1 箇所で計算する。SaModel::evaluate は本番品をそのまま呼ぶ。
// NOLINTBEGIN(bugprone-easily-swappable-parameters): 格子座標とセル添字は用途が異なる。
AnalyticTerms analytic_terms(double x, double y, long long cell, const SaModel& sa) {
  // NOLINTEND(bugprone-easily-swappable-parameters)
  AnalyticTerms t;
  const double nh = nu_exact(x, y);
  const double gx = kAlpha + 2.0 * kGamma * x;
  const double gy = kBeta + 2.0 * kGamma * y;
  const double grad2 = gx * gx + gy * gy;
  const double lap = 4.0 * kGamma;
  const double u = kU0 + kShear * y;
  const double v = kV0 - kShear * x;
  const double omega = std::fabs(-kShear - kShear);  // |∂v/∂x − ∂u/∂y|
  TransportCellContext ctx{nh, wall_exact(x, y), kNu, kRho, omega, grad2, cell};
  ctx.cell = cell;
  sa.evaluate(ctx, t.s_sa, t.lam);

  t.conv = kRho * (u * gx + v * gy);             // ∇·u = 0 より
  t.diff = (kNu + nh) / kSigma * lap + grad2 / kSigma;
  t.s_mms = t.conv - t.diff + t.lam * nh - t.s_sa;
  // 既知解を代入した解析残差。符号規約が正しければ機械精度で零になる。
  t.residual = t.conv - t.diff + t.lam * nh - t.s_sa - t.s_mms;
  return t;
}

// 全 patch を Dirichlet で囲うための外部値部品。ν̂ は各境界で
// 「隣接セル中心値＋一定のずれ」になるので、shift だけを保持すればよい。
class ShiftDirichletBc final : public TurbBc {
 public:
  explicit ShiftDirichletBc(double shift) : shift_(shift) {}
  double face_value(double interior, double) const override { return interior + shift_; }

 private:
  double shift_;
};

// SaModel（本番品）＋格子ごとに事前計算した製造源。陰係数 Λ は SaModel の値を保つ。
class MmsSaSource final : public TransportSource {
 public:
  MmsSaSource(const SaModel& sa, const std::vector<double>& extra) : sa_(sa), extra_(extra) {}

  void evaluate(const TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    sa_.evaluate(ctx, s_out, d_implicit_out);
    s_out += extra_[static_cast<std::size_t>(ctx.cell)];
  }

 private:
  const SaModel& sa_;
  const std::vector<double>& extra_;
};

struct LevelResult {
  int n = 0;
  std::size_t cells = 0;
  int steps_done = 0;
  double res_initial = 0.0;
  double res_final = 0.0;
  double drop_digits = 0.0;
  bool converged = false;
  double e_l2 = 0.0;
  double e_linf = 0.0;
  double e_l2_interior = 0.0;
  double e_linf_interior = 0.0;
  double res_exact = 0.0;
  double analytic_source_err = 0.0;
  double source_component_err = 0.0;
  std::size_t clip_cells_total = 0;
  std::size_t clip_steps = 0;
  std::size_t product_clip_last_step = 0;
  std::size_t product_clip_total = 0;
  std::size_t product_clip_steps = 0;
  double wall_seconds = 0.0;
  bool finite = true;
};

double vec_norm(const std::vector<double>& v) {
  double s = 0.0;
  for (double x : v) s += x * x;
  return std::sqrt(s);
}

// 行列_free GMRES(m)。Jv は有限差分の Jacobian·ベクトル積を渡す。
// 製品コードを触らずに残差方程式を解くための検証専用部品。
// 最小二乗は正規方程式と部分ピボット付きガウス消去で解く（Givens 実装の誤りを避ける）。
// NOLINTBEGIN(bugprone-easily-swappable-parameters): tol / 再起動数 / Krylov 次元は用途が異なる。
std::vector<double> gmres_solve(
    const std::function<std::vector<double>(const std::vector<double>&)>& apply_jv,
    const std::vector<double>& rhs, double tol, int max_restart, int m) {
  // NOLINTEND(bugprone-easily-swappable-parameters)
  const std::size_t n = rhs.size();
  std::vector<double> x(n, 0.0);
  const double rhs_norm = vec_norm(rhs);
  if (rhs_norm == 0.0) return x;
  for (int restart = 0; restart < max_restart; ++restart) {
    const std::vector<double> ax = apply_jv(x);
    std::vector<double> r(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) r[i] = rhs[i] - ax[i];
    const double beta = vec_norm(r);
    if (beta <= tol * rhs_norm) return x;
    std::vector<std::vector<double>> v(m + 1, std::vector<double>(n, 0.0));
    std::vector<std::vector<double>> h(m + 1, std::vector<double>(m, 0.0));
    for (std::size_t i = 0; i < n; ++i) v[0][i] = r[i] / beta;
    int used = 0;
    for (int k = 0; k < m; ++k) {
      const std::size_t kp1 = static_cast<std::size_t>(k) + 1;
      std::vector<double> w = apply_jv(v[static_cast<std::size_t>(k)]);
      for (int j = 0; j <= k; ++j) {
        double dot = 0.0;
        for (std::size_t i = 0; i < n; ++i) dot += v[static_cast<std::size_t>(j)][i] * w[i];
        h[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] = dot;
        for (std::size_t i = 0; i < n; ++i) w[i] -= dot * v[static_cast<std::size_t>(j)][i];
      }
      h[kp1][static_cast<std::size_t>(k)] = vec_norm(w);
      const double hn = h[kp1][static_cast<std::size_t>(k)];
      if (hn > 1.0e-14) {
        for (std::size_t i = 0; i < n; ++i) {
          v[kp1][i] = w[i] / hn;
        }
      }
      used = k + 1;
      if (hn <= 1.0e-14) break;  // happy breakdown
    }
    std::vector<std::vector<double>> ata(static_cast<std::size_t>(used),
                                          std::vector<double>(static_cast<std::size_t>(used), 0.0));
    std::vector<double> atg(static_cast<std::size_t>(used), 0.0);
    for (int i = 0; i < used; ++i) {
      for (int j = 0; j < used; ++j) {
        double sum = 0.0;
        for (int k = 0; k <= used; ++k) {
          sum += h[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] *
                 h[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
        }
        ata[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = sum;
      }
      atg[static_cast<std::size_t>(i)] =
          h[0][static_cast<std::size_t>(i)] * beta;
    }
    // 部分ピボット付きガウス消去で ata·y = atg を解く。
    for (int col = 0; col < used; ++col) {
      int pivot = col;
      for (int row = col + 1; row < used; ++row) {
        if (std::fabs(ata[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)]) >
            std::fabs(ata[static_cast<std::size_t>(pivot)][static_cast<std::size_t>(col)])) {
          pivot = row;
        }
      }
      std::swap(ata[static_cast<std::size_t>(col)], ata[static_cast<std::size_t>(pivot)]);
      std::swap(atg[static_cast<std::size_t>(col)], atg[static_cast<std::size_t>(pivot)]);
      const double d = ata[static_cast<std::size_t>(col)][static_cast<std::size_t>(col)];
      if (std::fabs(d) < 1.0e-14) break;
      for (int row = col + 1; row < used; ++row) {
        const double f = ata[static_cast<std::size_t>(row)][static_cast<std::size_t>(col)] / d;
        for (int j = col; j < used; ++j) {
          ata[static_cast<std::size_t>(row)][static_cast<std::size_t>(j)] -=
              f * ata[static_cast<std::size_t>(col)][static_cast<std::size_t>(j)];
        }
        atg[static_cast<std::size_t>(row)] -= f * atg[static_cast<std::size_t>(col)];
      }
    }
    std::vector<double> y(static_cast<std::size_t>(used), 0.0);
    for (int row = used - 1; row >= 0; --row) {
      double sum = atg[static_cast<std::size_t>(row)];
      for (int j = row + 1; j < used; ++j) {
        sum -= ata[static_cast<std::size_t>(row)][static_cast<std::size_t>(j)] *
               y[static_cast<std::size_t>(j)];
      }
      const double d = ata[static_cast<std::size_t>(row)][static_cast<std::size_t>(row)];
      y[static_cast<std::size_t>(row)] = (std::fabs(d) > 1.0e-14) ? sum / d : 0.0;
    }
    for (int j = 0; j < used; ++j) {
      for (std::size_t i = 0; i < n; ++i) {
        x[i] += v[static_cast<std::size_t>(j)][i] * y[static_cast<std::size_t>(j)];
      }
    }
    const std::vector<double> ax_new = apply_jv(x);
    double err = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      err += (ax_new[i] - rhs[i]) * (ax_new[i] - rhs[i]);
    }
    if (std::sqrt(err) <= tol * rhs_norm) break;
  }
  return x;
}

// NOLINTBEGIN(bugprone-easily-swappable-parameters): 反復上限と収束目標は別の役割。
LevelResult run_level(int n, int max_steps, double target_ratio) {
  // NOLINTEND(bugprone-easily-swappable-parameters)
  LevelResult out;
  out.n = n;
  BoxSpec b{.nx = n, .ny = n, .nz = 1, .lx = kL, .ly = kL, .lz = 1.0};
  const Mesh mesh = BoxMeshGenerator(b).build();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  out.cells = nc;
  const double hx = kL / static_cast<double>(n);
  const double hy = kL / static_cast<double>(n);

  WallDistanceField dist;
  dist.n_cells = mesh.n_cells;
  dist.distance.resize(nc);
  dist.defined.assign(nc, 1);
  dist.n_undefined = 0;
  dist.d_min = 1.0;
  dist.d_max = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c + 0];
    const double y = mesh.cell_centroid[3 * c + 1];
    dist.distance[c] = wall_exact(x, y);
    dist.d_min = std::min(dist.d_min, dist.distance[c]);
    dist.d_max = std::max(dist.d_max, dist.distance[c]);
  }
  dist.check_all_defined("sa_mms_verification");
  dist.check_finite_positive("sa_mms_verification");

  TurbField field;
  field.resize(nc, 1);
  const IdealGas gas(1.4, 287.05, 0.72);
  SaModel sa(field, dist);

  // 製造源をセル中心で 1 回だけ評価し、源部品へ渡す。
  std::vector<double> extra(nc, 0.0);
  double source_err = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const long long cid = static_cast<long long>(c);
    const double x = mesh.cell_centroid[3 * c + 0];
    const double y = mesh.cell_centroid[3 * c + 1];
    const AnalyticTerms t = analytic_terms(x, y, cid, sa);
    extra[c] = t.s_mms;
    source_err = std::max(source_err, std::fabs(t.residual) /
                                          std::max(1.0, std::fabs(t.s_mms)));
  }
  out.analytic_source_err = source_err;
  MmsSaSource mms_src(sa, extra);

  // 源部品そのものを通したときの「有効源 = conv − diff」一致も機械精度で検査する。
  {
    const long long probe = static_cast<long long>(nc / 2);
    const double x = mesh.cell_centroid[3 * static_cast<std::size_t>(probe) + 0];
    const double y = mesh.cell_centroid[3 * static_cast<std::size_t>(probe) + 1];
    const AnalyticTerms t = analytic_terms(x, y, probe, sa);
    TransportCellContext ctx{nu_exact(x, y), wall_exact(x, y), kNu, kRho,
                             std::fabs(-kShear - kShear),
                             std::pow(kAlpha + 2.0 * kGamma * x, 2) +
                                 std::pow(kBeta + 2.0 * kGamma * y, 2),
                             probe};
    ctx.cell = probe;
    double s = 0.0, lam = 0.0;
    mms_src.evaluate(ctx, s, lam);
    const double effective = s - lam * ctx.nu_hat;
    out.source_component_err = std::fabs(effective - (t.conv - t.diff)) /
                               std::max(1.0, std::fabs(t.conv - t.diff));
  }

  // 正確解を入れたときの離散残差（2 次離散なら O(h²) で減るはず）を記録する。
  std::vector<double> exact_avg(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    exact_avg[c] = nu_cell_average(mesh.cell_centroid[3 * c + 0],
                                   mesh.cell_centroid[3 * c + 1], hx, hy);
  }
  for (std::size_t c = 0; c < nc; ++c) field.scalar(0)[c] = exact_avg[c];

  // 平均流は解かず、製造した速度場をそのまま凍結して渡す（線形場の勾配から Ω も決まる）。
  std::vector<Primitive> prim(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    const double x = mesh.cell_centroid[3 * c + 0];
    const double y = mesh.cell_centroid[3 * c + 1];
    prim[c] = Primitive{kRho, kU0 + kShear * y, kV0 - kShear * x, 0.0, 101325.0};
  }
  std::vector<double> mu_mol(nc, kRho * kNu);

  TurbBcSet bcs;
  bcs.add("xmin", std::make_unique<ShiftDirichletBc>(
                      -(kAlpha * hx / 2.0 + kGamma * hx * hx / 4.0)));
  bcs.add("xmax", std::make_unique<ShiftDirichletBc>(
                      kAlpha * hx / 2.0 + kGamma * (kL * hx - hx * hx / 4.0)));
  bcs.add("ymin", std::make_unique<ShiftDirichletBc>(
                      -(kBeta * hy / 2.0 + kGamma * hy * hy / 4.0)));
  bcs.add("ymax", std::make_unique<ShiftDirichletBc>(
                      kBeta * hy / 2.0 + kGamma * (kL * hy - hy * hy / 4.0)));
  bcs.add("zmin", std::make_unique<ShiftDirichletBc>(0.0));
  bcs.add("zmax", std::make_unique<ShiftDirichletBc>(0.0));

  ScalarTransport transport(mesh, gas, dist);
  transport.set_source(&mms_src);
  transport.set_bc(&bcs);
  out.res_exact = transport.residual_l2(field, prim, mu_mol)[0];

  // 検証専用の Newton–GMRES 反復。製品 step() は絶対値 φ を解くため LU-SGS の
  // 分割誤差 ½Σλ_f(φ_o−φ_nb) が残り、残差零の不動点にならない（実測は docs に記録）。
  // ここでは公開 API residual_cells() が返す 2 次空間残差そのものを零にする。
  // 平均流は解かず、prim は製造した速度場のまま凍結する。
  constexpr double kKick = 0.01;
  std::vector<double> phi(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) phi[c] = exact_avg[c] + kKick;
  for (std::size_t c = 0; c < nc; ++c) field.scalar(0)[c] = phi[c];

  auto eval_residual = [&](const std::vector<double>& v) {
    for (std::size_t c = 0; c < nc; ++c) field.scalar(0)[c] = v[c];
    return transport.residual_cells(field, prim, mu_mol);
  };
  auto weighted_norm = [&](const std::vector<double>& r) {
    double sum = 0.0;
    for (std::size_t c = 0; c < nc; ++c) {
      const double per_vol = r[c] / mesh.cell_volume[c];
      sum += mesh.cell_volume[c] * per_vol * per_vol;
    }
    return std::sqrt(sum);
  };
  out.res_initial = weighted_norm(eval_residual(phi));

  const auto t0 = std::chrono::steady_clock::now();
  out.res_final = out.res_initial;
  std::vector<double> residual = eval_residual(phi);
  for (int iter = 1; iter <= max_steps; ++iter) {
    const double norm_r = weighted_norm(residual);
    out.res_final = norm_r;
    out.steps_done = iter;
    if (norm_r <= out.res_initial * target_ratio) break;
    const double scale = std::max(1.0e-3, *std::max_element(phi.begin(), phi.end()));
    const double eps = 1.0e-7 * scale;
    auto apply_jv = [&](const std::vector<double>& dir) {
      const double ndir = vec_norm(dir);
      const double h = eps / std::max(ndir, 1.0e-300);
      std::vector<double> perturbed(nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) perturbed[c] = phi[c] + h * dir[c];
      const auto rp = eval_residual(perturbed);
      std::vector<double> jv(nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) jv[c] = (rp[c] - residual[c]) / h;
      return jv;
    };
    std::vector<double> rhs(nc, 0.0);
    for (std::size_t c = 0; c < nc; ++c) rhs[c] = -residual[c];
    const std::vector<double> delta = gmres_solve(apply_jv, rhs, 1.0e-6, 2, 20);
    if (std::getenv("SA_MMS_DEBUG") != nullptr) {
      const auto ad = apply_jv(delta);
      double num = 0.0, den = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        num += (ad[c] - rhs[c]) * (ad[c] - rhs[c]);
        den += rhs[c] * rhs[c];
      }
      std::cerr << "NW iter=" << iter << " norm_r=" << norm_r << " rel_linres="
                << std::sqrt(num / den) << " |delta|=" << vec_norm(delta) << "\n";
    }
    double alpha = 1.0;
    bool accepted = false;
    for (int ls = 0; ls < 12; ++ls) {
      std::vector<double> trial(nc, 0.0);
      std::size_t clipped = 0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double value = phi[c] + alpha * delta[c];
        clipped += static_cast<std::size_t>(value < 0.0);
        trial[c] = std::max(0.0, value);
      }
      const auto rt = eval_residual(trial);
      if (weighted_norm(rt) < norm_r) {
        phi = trial;
        residual = rt;
        out.clip_cells_total += clipped;
        out.clip_steps += static_cast<std::size_t>(clipped > 0);
        accepted = true;
        break;
      }
      alpha *= 0.5;
    }
    if (!accepted) break;
  }
  for (std::size_t c = 0; c < nc; ++c) field.scalar(0)[c] = phi[c];
  // 収束後の場へ製品 step() を 1 回だけ適用し、製品側のクリップ診断カウンタも実測する
  // （反復自体は残差方程式を解くため step() を使わない）。
  TurbField clip_probe = field;
  const ScalarTransportSpec clip_spec;
  transport.step(clip_probe, prim, mu_mol, clip_spec);
  out.product_clip_last_step = transport.clip_cells_last_step();
  out.product_clip_total = transport.clip_cells_total();
  out.product_clip_steps = transport.clip_steps();
  const auto t1 = std::chrono::steady_clock::now();
  out.wall_seconds = std::chrono::duration<double>(t1 - t0).count();
  out.res_final = weighted_norm(residual);
  out.drop_digits = std::log10(std::max(out.res_initial, 1.0e-300) /
                                std::max(out.res_final, 1.0e-300));
  out.converged = out.drop_digits >= 3.0;

  double sum_l2 = 0.0, vol_sum = 0.0, sum_int = 0.0, vol_int = 0.0;
  double max_inf = 0.0, max_int = 0.0;
  for (std::size_t c = 0; c < nc; ++c) {
    const double vol = mesh.cell_volume[c];
    const double e = std::fabs(field.scalar(0)[c] - exact_avg[c]);
    const int i = static_cast<int>(c % static_cast<std::size_t>(n));
    const int j = static_cast<int>(c / static_cast<std::size_t>(n));
    const bool interior = i > 0 && i + 1 < n && j > 0 && j + 1 < n;
    sum_l2 += vol * e * e;
    vol_sum += vol;
    max_inf = std::max(max_inf, e);
    if (interior) {
      sum_int += vol * e * e;
      vol_int += vol;
      max_int = std::max(max_int, e);
    }
    if (!std::isfinite(e)) out.finite = false;
  }
  out.e_l2 = std::sqrt(sum_l2 / vol_sum);
  out.e_linf = max_inf;
  out.e_l2_interior = std::sqrt(sum_int / vol_int);
  out.e_linf_interior = max_int;
  if (source_err > 1.0e-12 || out.source_component_err > 1.0e-12) out.finite = false;
  return out;
}

template <class T>
void write_arr(std::ostringstream& s, const std::vector<T>& v) {
  s << "[";
  for (std::size_t i = 0; i < v.size(); ++i) s << (i ? "," : "") << v[i];
  s << "]";
}

// p_obs = ln(E(h1)/E(h2))/ln(h1/h2)。3 格子系列では最初と最後を使う。
double observed_order(const std::vector<double>& e, const std::vector<int>& n) {
  if (e.size() < 2 || e.front() <= 0.0 || e.back() <= 0.0) return 0.0;
  const double ratio_h = static_cast<double>(n.back()) / static_cast<double>(n.front());
  return std::log(e.front() / e.back()) / std::log(ratio_h);
}

}  // namespace

int main(int argc, char** argv) {
  bool quick = false;
  int max_steps = 2000;
  std::string out_path;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--quick") quick = true;
    else if (arg == "--steps" && i + 1 < argc) {
      char* end = nullptr;
      const long parsed = std::strtol(argv[++i], &end, 10);
      if (end == argv[i] || *end != '\0' || parsed <= 0 || parsed > 1000000) {
        std::cerr << "invalid --steps value\n";
        return 2;
      }
      max_steps = static_cast<int>(parsed);
    }
    else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    else {
      std::cerr << "unknown/incomplete option: " << arg << "\n";
      return 2;
    }
  }
  if (max_steps < 1) {
    std::cerr << "--steps must be positive\n";
    return 2;
  }

  const std::vector<int> grids = quick ? std::vector<int>{16, 32}
                                       : std::vector<int>{32, 64, 128};
  std::vector<LevelResult> levels;
  levels.reserve(grids.size());
  for (int n : grids) levels.push_back(run_level(n, max_steps, 1.0e-10));

  std::vector<int> ns;
  std::vector<double> e_l2, e_linf, e_l2_int, e_linf_int;
  std::vector<double> clip_total, clip_steps;
  for (const LevelResult& r : levels) {
    ns.push_back(r.n);
    e_l2.push_back(r.e_l2);
    e_linf.push_back(r.e_linf);
    e_l2_int.push_back(r.e_l2_interior);
    e_linf_int.push_back(r.e_linf_interior);
    clip_total.push_back(static_cast<double>(r.clip_cells_total));
    clip_steps.push_back(static_cast<double>(r.clip_steps));
  }
  const double p_l2 = observed_order(e_l2, ns);
  const double p_linf = observed_order(e_linf, ns);
  std::vector<double> pairs_l2, pairs_linf;
  for (std::size_t k = 0; k + 1 < ns.size(); ++k) {
    const double ratio_h = static_cast<double>(ns[k + 1]) / static_cast<double>(ns[k]);
    pairs_l2.push_back(std::log(e_l2[k] / e_l2[k + 1]) / std::log(ratio_h));
    pairs_linf.push_back(std::log(e_linf[k] / e_linf[k + 1]) / std::log(ratio_h));
  }
  const bool all_converged = std::all_of(levels.begin(), levels.end(),
                                         [](const LevelResult& r) { return r.converged; });
  const bool all_clip_zero = std::all_of(levels.begin(), levels.end(), [](const LevelResult& r) {
    return r.clip_cells_total == 0 && r.clip_steps == 0;
  });
  const bool finite = std::all_of(levels.begin(), levels.end(),
                                  [](const LevelResult& r) { return r.finite; });

  std::ostringstream js;
  js << std::setprecision(17);
  js << "{\"stage\":\"S6-SA-MMS\",\"fixed_mean_flow\":true,"
     << "\"manufactored_solution\":\"nu_hat = nu0 + alpha*x + beta*y + gamma*(x^2+y^2)\","
     << "\"solver_note\":\"検証専用 Newton-GMRES で residual_cells を零にする。製品 step() の LU-SGS 分割誤差でその不動点は残差零と一致しないため\","
     << "\"grids\":";
  write_arr(js, ns);
  js << ",\"levels\":[";
  for (std::size_t k = 0; k < levels.size(); ++k) {
    const LevelResult& r = levels[k];
    if (k) js << ",";
    js << "{\"n\":" << r.n << ",\"cells\":" << r.cells
       << ",\"steps\":" << r.steps_done << ",\"iterations\":" << r.steps_done
       << ",\"res_initial\":" << r.res_initial
       << ",\"res_final\":" << r.res_final
       << ",\"drop_digits\":" << r.drop_digits
       << ",\"converged\":" << (r.converged ? "true" : "false")
       << ",\"E_L2\":" << r.e_l2 << ",\"E_Linf\":" << r.e_linf
       << ",\"E_L2_interior\":" << r.e_l2_interior
       << ",\"E_Linf_interior\":" << r.e_linf_interior
       << ",\"res_exact\":" << r.res_exact
       << ",\"analytic_source_err\":" << r.analytic_source_err
       << ",\"source_component_err\":" << r.source_component_err
       << ",\"clip_cells_total\":" << r.clip_cells_total
       << ",\"clip_steps\":" << r.clip_steps
       << ",\"product_clip_last_step\":" << r.product_clip_last_step
       << ",\"product_clip_total\":" << r.product_clip_total
       << ",\"product_clip_steps\":" << r.product_clip_steps
       << ",\"wall_seconds\":" << r.wall_seconds << "}";
  }
  js << "],\"nu_hat\":{\"E_L2\":";
  write_arr(js, e_l2);
  js << ",\"E_Linf\":";
  write_arr(js, e_linf);
  js << ",\"E_L2_interior\":";
  write_arr(js, e_l2_int);
  js << ",\"E_Linf_interior\":";
  write_arr(js, e_linf_int);
  js << ",\"p_obs_L2\":" << p_l2 << ",\"p_obs_Linf\":" << p_linf
     << ",\"p_obs\":" << p_l2 << ",\"p_obs_pairs_L2\":";
  write_arr(js, pairs_l2);
  js << ",\"p_obs_pairs_Linf\":";
  write_arr(js, pairs_linf);
  js << "},"
     << "\"clip\":{\"cells_total\":";
  write_arr(js, clip_total);
  js << ",\"steps\":";
  write_arr(js, clip_steps);
  js << ",\"all_zero\":" << (all_clip_zero ? "true" : "false") << "},"
     << "\"checks\":{\"all_converged\":" << (all_converged ? "true" : "false")
     << ",\"all_finite\":" << (finite ? "true" : "false") << "},"
     << "\"criteria\":{\"tol_p\":null,\"verdict\":\"skip\","
     << "\"reason\":\"mms.tol_p は未承認。実測値の報告のみ行い合否判定しない\"}}";

  if (!out_path.empty()) {
    std::ofstream os(out_path);
    os << js.str() << "\n";
  }
  std::cout << js.str() << "\n";
  return finite ? 0 : 1;
}
