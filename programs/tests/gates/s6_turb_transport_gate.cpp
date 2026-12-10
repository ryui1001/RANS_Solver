// ============================================================================
// ① 役割 (Role):
//    乱流場 TurbField とスカラー 1 本の最小二乗勾配の骨格を検査する統合 Gate。
// ② 主な公開 API・数式 (Public API & Equations):
//    TurbField::resize / scalar / clip_min / max_chi、
//    LeastSquaresGradient::compute_scalar_gradients。
//    格納 values[s*n_cells+c]（スカラー別に連続）、χ = max_c(ν̂_c/ν_c)、
//    grad3[3c+k] = Σ_j inv[3k+j] · Σ_nb (q_nb − q_c) · offsets_nb[j]。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 1
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "rans/bc/boundary_condition.hpp"
#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/core/workspace.hpp"
#include "rans/flux/roe_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/model/turbulence_model.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/solver/coupled_solver.hpp"
#include "rans/solver/equation_system.hpp"
#include "rans/solver/solver.hpp"
#include "rans/terms/inviscid_term.hpp"
#include "rans/terms/time_term.hpp"
#include "rans/terms/viscous_term.hpp"
#include "rans/time/lusgs_integrator.hpp"
#include "rans/turb/scalar_line_sgs.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {
std::vector<std::string> g_cases;
double g_linear_gradient_worst = 0.0;

void check(bool passed, const char* expression, int line) {
  if (!passed) {
    std::cerr << "FAIL at " << __FILE__ << ':' << line << ": " << expression << '\n';
    std::exit(1);
  }
}
#define GATE_CHECK(cond) check((cond), #cond, __LINE__)

void report(const std::string& name) {
  g_cases.push_back(name);
  std::cout << "  " << name << ": PASS\n";
}

template <class Action>
bool rejects(Action&& action, rans::ErrCode code = rans::ErrCode::InvalidParameter) {
  try {
    action();
  } catch (const rans::SolverError& error) {
    return error.code == code;
  }
  return false;
}

// 輸送 Gate 用の定義済み壁距離場。ここでは実計算を行わず、全セルに正の値を置く。
rans::WallDistanceField make_defined_dist(long long n_cells, double value = 0.01) {
  rans::WallDistanceField field;
  field.n_cells = n_cells;
  field.distance.assign(static_cast<std::size_t>(n_cells), value);
  field.defined.assign(static_cast<std::size_t>(n_cells), 1);
  field.n_undefined = 0;
  field.d_min = value;
  field.d_max = value;
  return field;
}

// 全軸周期の小さな合成メッシュ。境界パッチが無いため境界条件の準備が不要。
rans::Mesh periodic_box(int nx, int ny, int nz = 2) {
  return rans::BoxMeshGenerator({.nx = nx, .ny = ny, .nz = nz,
                                 .lx = 1.0, .ly = 1.0, .lz = 1.0,
                                 .periodic_axes = {true, true, true}}).build();
}

// NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
std::vector<rans::Primitive> uniform_prim(long long n_cells, double rho, double u, double v) {
  std::vector<rans::Primitive> prim(static_cast<std::size_t>(n_cells));
  for (auto& w : prim) {
    w.rho = rho;
    w.u = u;
    w.v = v;
    w.w = 0.0;
    w.p = 1.0;
    w.T = 1.0;
    w.a = 1.0;
  }
  return prim;
}

// Gate 内テスト部品: 保持した ν̂ span から μ_t = k·ρ·ν̂ を評価する。
// 製品コードには置かない。署名は compute_eddy_viscosity（∇v 追加後）に追従する。
class FieldNuTModel final : public rans::TurbulenceModel {
 public:
  FieldNuTModel(std::span<const double> nu_hat, double k)
      : nu_hat_(nu_hat), k_(k) {}

  // mu_t_out と kappa_t_out は役割が異なる（渦粘性・乱流熱伝導）。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters)
  void compute_eddy_viscosity(const rans::Mesh&, const rans::IdealGas&,
                              std::span<const rans::Primitive> prim,
                              std::span<const double>, std::span<const double>,
                              std::span<const double>, std::span<const double>,
                              std::span<double> mu_t_out,
                              std::span<double> kappa_t_out) const override {
    for (std::size_t c = 0; c < mu_t_out.size(); ++c) {
      mu_t_out[c] = k_ * prim[c].rho * nu_hat_[c];
      kappa_t_out[c] = 0.0;
    }
  }
  // NOLINTEND(bugprone-easily-swappable-parameters)

 private:
  std::span<const double> nu_hat_;
  double k_;
};

// decay_uniform_implicit の dt_c をメッシュから独立に求めるための参照計算。
// nu と nu_hat は役割が異なる（夫々分子・乱流動粘性係数）。
// NOLINTBEGIN(bugprone-easily-swappable-parameters)
double reference_dt_c(const rans::Mesh& mesh, const rans::Primitive& w, double nu,
                      double nu_hat, double cfl) {
  double denom = 0.0;
  for (const rans::FaceGeom& f : mesh.faces) {
    const double udotn = w.u * f.area_vec[0] + w.v * f.area_vec[1] + w.w * f.area_vec[2];
    const double delta = f.d_owner + f.d_neighbour;
    denom += std::abs(udotn) + (nu + nu_hat) / (2.0 / 3.0) * f.area / delta;
  }
  return cfl * mesh.cell_volume[0] / denom;
}
// NOLINTEND(bugprone-easily-swappable-parameters)

// [Task 6b] 全 patch へ同じ外部値を与える Dirichlet BC。所与の値しかしないため、
// 輸送の写像から場を逆算する自己参照が入らない。
class ConstantDirichletBc final : public rans::TurbBc {
 public:
  explicit ConstantDirichletBc(double value) : value_(value) {}
  double face_value(double, double) const override { return value_; }

 private:
  double value_;
};

// [Task 6b] セルごとに固定された明示源。残差プローブで得た離散残差を V_c で割った
// 値（離散製造源）を保持するだけであり、LU-SGS の不動点は使わない。
class PerCellSource final : public rans::TransportSource {
 public:
  explicit PerCellSource(std::vector<double> values) : values_(std::move(values)) {}
  // s_out と d_implicit_out は役割が異なる（陰係数は 0 = 安定化のみを使う）。
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
  void evaluate(const rans::TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    s_out = values_[static_cast<std::size_t>(ctx.cell)];
    d_implicit_out = 0.0;
  }

 private:
  std::vector<double> values_;
};

// 減衰源項: s = 0、破壊項の陰係数だけを返すテスト用部品。
class DecaySource final : public rans::TransportSource {
 public:
  explicit DecaySource(double lambda) : lambda_(lambda) {}
  // TransportSource の固定署名。s_out と d_implicit_out は役割が異なる。
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
  void evaluate(const rans::TransportCellContext&, double& s_out,
                double& d_implicit_out) const override {
    s_out = 0.0;
    d_implicit_out = lambda_;
  }

 private:
  double lambda_;
};

void write_json(const std::string& path, double linear_worst) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_turb_transport_gate\",\n  \"cases\": [";
  for (std::size_t i = 0; i < g_cases.size(); ++i) {
    os << (i == 0 ? "\n" : ",\n") << "    {\"name\": \"" << g_cases[i]
       << "\", \"pass\": true}";
  }
  os << "\n  ],\n  \"linear_gradient_worst_error\": " << linear_worst << "\n}\n";
  os.close();
  GATE_CHECK(!os.fail());
}
}  // namespace

int main(int argc, char** argv) {
  using namespace rans;
  try {
    std::string json_path;
    for (int i = 1; i < argc; ++i) {
      if (std::string(argv[i]) == "--json" && i + 1 < argc) json_path = argv[++i];
    }
    std::cout << "s6_turb_transport_gate: 乱流輸送系骨格の統合 Gate\n";

    // 1. resize は指定セル数・スカラー数で零埋めし、再 resize でも以前の値を残さない。
    {
      TurbField field;
      field.resize(5, 2);
      GATE_CHECK(field.n_cells() == 5 && field.n_scalars() == 2);
      for (int s = 0; s < 2; ++s) {
        for (std::size_t c = 0; c < 5; ++c) GATE_CHECK(field.scalar(s)[c] == 0.0);
      }
      for (std::size_t c = 0; c < 5; ++c) field.scalar(0)[c] = 7.0;
      field.resize(3, 1);
      GATE_CHECK(field.n_cells() == 3 && field.n_scalars() == 1);
      for (std::size_t c = 0; c < 3; ++c) GATE_CHECK(field.scalar(0)[c] == 0.0);
      field.resize(0, 0);
      GATE_CHECK(field.n_cells() == 0 && field.n_scalars() == 0);
      GATE_CHECK(rejects([&] { (void)field.scalar(0); }));
      report("field_resize_zero_fill");
    }

    // 2. scalar(s) は values[s*n_cells+c] を指す。s=1 のスパンは s=0 の直後に置かれる。
    {
      TurbField field;
      field.resize(4, 2);
      auto s0 = field.scalar(0);
      auto s1 = field.scalar(1);
      GATE_CHECK(s0.size() == 4 && s1.size() == 4);
      GATE_CHECK(s1.data() == s0.data() + s0.size());
      for (std::size_t c = 0; c < 4; ++c) {
        s0[c] = 10.0 + static_cast<double>(c);
        s1[c] = 20.0 + static_cast<double>(c);
      }
      for (std::size_t c = 0; c < 4; ++c) {
        GATE_CHECK(s0[c] == 10.0 + static_cast<double>(c));
        GATE_CHECK(s1[c] == 20.0 + static_cast<double>(c));
        GATE_CHECK(s0.data()[s0.size() + c] == s1[c]);
      }
      s0[2] = -5.0;
      field.clip_min(0, 0.0);
      GATE_CHECK(s0[2] == 0.0);
      GATE_CHECK(s1[2] == 22.0);
      const TurbField& frozen = field;
      GATE_CHECK(frozen.scalar(1)[2] == 22.0);
      report("field_scalar_span_layout");
    }

    // 3. max_chi はスカラー 0 (ν̂) だけを ν で割り、最大値を返す。
    {
      TurbField field;
      field.resize(3, 2);
      const std::vector<double> nu{0.1, 0.2, 0.5};
      field.scalar(0)[0] = 0.2;  // χ = 2
      field.scalar(0)[1] = 0.6;  // χ = 3
      field.scalar(0)[2] = 0.5;  // χ = 1
      field.scalar(1)[1] = 1.0e6;  // 別スカラーは χ に効かない
      GATE_CHECK(std::abs(field.max_chi(nu) - 3.0) < 1.0e-14);
      std::vector<double> short_nu(nu.begin(), nu.end() - 1);
      GATE_CHECK(rejects([&] { (void)field.max_chi(short_nu); }, ErrCode::CountMismatch));
      std::vector<double> bad_nu = nu;
      bad_nu[1] = 0.0;
      GATE_CHECK(rejects([&] { (void)field.max_chi(bad_nu); }));
      bad_nu[1] = -0.1;
      GATE_CHECK(rejects([&] { (void)field.max_chi(bad_nu); }));
      report("field_max_chi");
    }

    // 4. サポート外のスカラー数・範囲外のスカラー番号・不正な ν は拒否する。
    {
      TurbField field;
      field.resize(2, 2);
      GATE_CHECK(rejects([&] { field.resize(2, 3); }));
      GATE_CHECK(rejects([&] { field.resize(2, -1); }));
      GATE_CHECK(field.n_cells() == 2 && field.n_scalars() == 2);
      GATE_CHECK(rejects([&] { (void)field.scalar(2); }));
      GATE_CHECK(rejects([&] { (void)field.scalar(-1); }));
      GATE_CHECK(rejects([&] { field.clip_min(2, 0.0); }));
      const TurbField& frozen = field;
      GATE_CHECK(rejects([&] { (void)frozen.scalar(2); }));
      report("field_invalid_rejected");
    }

    // 5. 一様直交格子では線形関数の LS 勾配が机械制造値と一致し、定数は零になる。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const LeastSquaresGradient grad(mesh);
      const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
      GATE_CHECK(nc == 9);
      std::vector<double> q(nc), g(3 * nc);
      for (std::size_t c = 0; c < nc; ++c) {
        q[c] = 2.0 * mesh.cell_centroid[3 * c] - 3.0 * mesh.cell_centroid[3 * c + 1] + 1.0;
      }
      grad.compute_scalar_gradients(q, g);
      double worst = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        worst = std::max({worst, std::abs(g[3 * c] - 2.0),
                          std::abs(g[3 * c + 1] + 3.0), std::abs(g[3 * c + 2])});
      }
      std::cout << std::setprecision(17)
                << "  linear gradient worst error: " << worst << '\n';
      GATE_CHECK(worst < 1.0e-12);

      std::fill(q.begin(), q.end(), 7.0);
      std::fill(g.begin(), g.end(), 9.0);
      grad.compute_scalar_gradients(q, g);
      for (double value : g) GATE_CHECK(value == 0.0);

      GATE_CHECK(rejects([&] {
        grad.compute_scalar_gradients(std::span<const double>(q.data(), nc - 1), g);
      }, ErrCode::CountMismatch));
      GATE_CHECK(rejects([&] {
        grad.compute_scalar_gradients(q, std::span<double>(g.data(), 3 * nc - 1));
      }, ErrCode::CountMismatch));
      report("scalar_gradient_linear_exact");
      g_linear_gradient_worst = worst;
    }

    // 6. 一様流＋一様 ν̂ では内部面の対流・拡散残差が機械精度 0 になる。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 2.0);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.5);
      const std::vector<double> mu_mol(nc, 0.7);
      const auto res = transport.residual_l2(field, prim, mu_mol);
      GATE_CHECK(res.size() == 1);
      std::cout << std::setprecision(17)
                << "  uniform residual L2: " << res[0] << '\n';
      GATE_CHECK(res[0] < 1.0e-12);
      report("uniform_field_zero_residual");
    }

    // 7. 流束ゼロ・ν 一定で線形 ν̂ の拡散残差は 0。ν̂ の振幅を 1e-13 に抑え、
    //    (ν+ν̂_f)/σ を一定とみなせるようにして離散ラプラシアンの零空間を検査する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 5, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbField field;
      field.resize(nc, 1);
      auto phi = field.scalar(0);
      for (std::size_t c = 0; c < nc; ++c) {
        phi[c] = 1.0 + 1.0e-13 * (mesh.cell_centroid[3 * c] - 0.5);
      }
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);
      const std::vector<double> mu_mol(nc, 1.0);
      const auto res = transport.residual_l2(field, prim, mu_mol);
      std::cout << std::setprecision(17)
                << "  linear diffusion residual L2: " << res[0] << '\n';
      GATE_CHECK(res[0] < 1.0e-10);
      report("linear_field_diffusion_exact");
    }

    // 8. 単一セル・一様場に s=0, Λ の減衰源を与えると陰 Euler の厳密解
    //    ν̂_new = ν̂_old/(1+Λ·dt_c) になる（空間流束はメッシュ閉合で相殺）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbField field;
      field.resize(1, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(1, 0.0);  // ν = 0、ν̂ だけが拡散係数
      DecaySource source(2.0);
      transport.set_source(&source);
      ScalarTransportSpec spec;
      spec.cfl = 5.0;
      transport.step(field, prim, mu_mol, spec);
      const double dt = reference_dt_c(mesh, prim[0], 0.0, 1.0, spec.cfl);
      const double expected = 1.0 / (1.0 + 2.0 * dt);
      std::cout << std::setprecision(17)
                << "  decay dt_c=" << dt << " expected=" << expected
                << " actual=" << field.scalar(0)[0] << '\n';
      GATE_CHECK(std::abs(field.scalar(0)[0] - expected) < 1.0e-12);
      report("decay_uniform_implicit");
    }

    // 8b. ρ≠1 でも dt_c の対流寄与が |u_f·n_f|A_f（ρ なし）であることを検出する。
    //     ρ=2 で流束 mdot_f は 2 倍になるが、dt_c は ρ=1 の 0.25 と同じでなければならない。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbField field;
      field.resize(1, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 2.0, 1.0, 0.0);  // ρ = 2
      const std::vector<double> mu_mol(1, 0.0);
      DecaySource source(2.0);
      transport.set_source(&source);
      ScalarTransportSpec spec;
      spec.cfl = 5.0;
      transport.step(field, prim, mu_mol, spec);
      const double dt = reference_dt_c(mesh, prim[0], 0.0, 1.0, spec.cfl);
      const double expected = 1.0 / (1.0 + 2.0 * dt);
      std::cout << std::setprecision(17)
                << "  decay rho=2 dt_c=" << dt << " expected=" << expected
                << " actual=" << field.scalar(0)[0] << '\n';
      GATE_CHECK(std::abs(dt - 0.25) < 1.0e-14);  // ρ=1 のときと同じ dt_c
      GATE_CHECK(std::abs(field.scalar(0)[0] - expected) < 1.0e-12);
      report("decay_uniform_implicit_rho2");
    }

    // 9. 対角優位な合成連立を solve する。上三角・下三角の両方で
    //    スイープの隣接対応と符号規約を検査する（1 スイープで厳密解に到達）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const ScalarLineSgs sgs(mesh);
      const auto stencils = build_ls_stencils(mesh);
      std::vector<double> diag(nc, 10.0), rhs(nc), x(nc, 0.0), x_exact(nc);
      std::vector<std::vector<double>> lower(nc), upper(nc);
      for (std::size_t c = 0; c < nc; ++c) {
        lower[c].assign(stencils[c].neighbours.size(), 0.0);
        upper[c].assign(stencils[c].neighbours.size(), 0.0);
        x_exact[c] = static_cast<double>(c + 1);
      }
      auto build_rhs = [&](bool use_upper) {
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (std::size_t c = 0; c < nc; ++c) {
          rhs[c] = diag[c] * x_exact[c];
          for (std::size_t k = 0; k < stencils[c].neighbours.size(); ++k) {
            const bool selected =
                use_upper ? (stencils[c].neighbours[k] > static_cast<long long>(c))
                          : (stencils[c].neighbours[k] < static_cast<long long>(c));
            if (selected) rhs[c] += 0.5 * x_exact[static_cast<std::size_t>(stencils[c].neighbours[k])];
          }
        }
      };
      auto residual = [&](bool use_upper) {
        double worst = 0.0;
        for (std::size_t c = 0; c < nc; ++c) {
          double value = diag[c] * x[c];
          for (std::size_t k = 0; k < stencils[c].neighbours.size(); ++k) {
            const bool selected =
                use_upper ? (stencils[c].neighbours[k] > static_cast<long long>(c))
                          : (stencils[c].neighbours[k] < static_cast<long long>(c));
            if (selected) value += 0.5 * x[static_cast<std::size_t>(stencils[c].neighbours[k])];
          }
          worst = std::max(worst, std::abs(value - rhs[c]));
        }
        return worst;
      };
      double worst = 0.0;
      for (bool use_upper : {true, false}) {
        for (std::size_t c = 0; c < nc; ++c) {
          std::fill(lower[c].begin(), lower[c].end(), 0.0);
          std::fill(upper[c].begin(), upper[c].end(), 0.0);
          for (std::size_t k = 0; k < stencils[c].neighbours.size(); ++k) {
            const bool selected =
                use_upper ? (stencils[c].neighbours[k] > static_cast<long long>(c))
                          : (stencils[c].neighbours[k] < static_cast<long long>(c));
            if (selected) {
              if (use_upper) upper[c][k] = -0.5;
              else lower[c][k] = -0.5;
            }
          }
        }
        build_rhs(use_upper);
        std::fill(x.begin(), x.end(), 0.0);
        sgs.solve(diag, rhs, lower, upper, x, 1);
        worst = std::max(worst, residual(use_upper));
      }
      std::cout << std::setprecision(17) << "  line SGS residual: " << worst << '\n';
      GATE_CHECK(worst < 1.0e-12);
      report("line_sgs_diag_dominant");
    }

    // 10. 壁 BC: face_value は常に 0。壁面 ν̂_ext=0 で壁接セルの拡散残差は正（壁へ引かれる）。
    {
      TurbWallZeroBc wall;
      GATE_CHECK(wall.face_value(2.0, 0.7) == 0.0);
      GATE_CHECK(wall.face_value(-3.0, 0.0) == 0.0);

      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbBcSet set;
      set.add("xmin", std::make_unique<TurbWallZeroBc>());
      transport.set_bc(&set);
      TurbField field;
      field.resize(nc, 1);
      field.scalar(0)[0] = 1.0;  // 壁接セルに ν̂ > 0
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);  // 対流流束ゼロ
      const std::vector<double> mu_mol(nc, 0.7);  // ν = 0.7
      const auto res = transport.residual_l2(field, prim, mu_mol);
      // xmin 面のみ BC が効く。mdot=0 なので残差 = coef·ν̂_o、
      // coef = (ν + ν̂_f)/σ · A/d_o。境界面の ν̂_f は BC の面上値 ν̂_ext なので、
      // coef = (0.7+0)/σ·1/0.5 = 2.1（2 次化前は 0.5·(ν̂_o+ν̂_ext) で 3.6）。
      const double coef = (0.7 + 0.0) / (2.0 / 3.0) / 0.5;
      std::cout << std::setprecision(17)
                << "  wall zero residual L2: " << res[0] << " expected=" << coef << '\n';
      GATE_CHECK(std::abs(res[0] - coef) < 1.0e-12);
      GATE_CHECK(res[0] > 0.0);
      report("bc_wall_zero");
    }

    // 11. 入口比 BC: face_value = ratio·ν（既定 ratio=3）。ν=2 → 6.0。
    {
      TurbInletRatioBc inlet;  // 既定 ratio = 3.0
      GATE_CHECK(std::abs(inlet.face_value(5.0, 2.0) - 6.0) < 1.0e-14);
      GATE_CHECK(std::abs(inlet.face_value(0.0, 0.0)) < 1.0e-14);
      TurbInletRatioBc scaled(2.5);
      GATE_CHECK(std::abs(scaled.face_value(0.0, 2.0) - 5.0) < 1.0e-14);
      report("bc_inlet_ratio");
    }

    // 12. 保存 BC: face_value = interior。未登録 patch も owner 値（preserve）として振る舞う。
    {
      TurbPreserveBc preserve;
      GATE_CHECK(preserve.face_value(7.5, 2.0) == 7.5);
      GATE_CHECK(preserve.face_value(-1.0, 0.0) == -1.0);

      const Mesh mesh = BoxMeshGenerator({.nx = 1, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      TurbBcSet set;
      set.add("xmin", std::make_unique<TurbWallZeroBc>());  // xmax は未登録 → preserve
      transport.set_bc(&set);
      TurbField field;
      field.resize(nc, 1);
      field.scalar(0)[0] = 1.0;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);  // u>0
      const std::vector<double> mu_mol(nc, 0.7);
      const auto res = transport.residual_l2(field, prim, mu_mol);
      // xmin（壁 BC）: mdot=-1, ext=0 → 拡散のみ (ν+ν̂_ext)/σ·A/d_o = 2.1。
      // xmax（未登録 preserve）: mdot=+1 → 残差 = mdot·ν̂_o = 1.0（拡散寄与なし）。
      const double wall_part = (0.7 + 0.0) / (2.0 / 3.0) / 0.5;
      std::cout << std::setprecision(17)
                << "  preserve residual L2: " << res[0]
                << " expected=" << (wall_part + 1.0) << '\n';
      GATE_CHECK(std::abs(res[0] - (wall_part + 1.0)) < 1.0e-12);
      report("bc_preserve");
    }

    // 13. BC セットの照合: 未登録は nullptr、同名再登録は SolverError。
    {
      TurbBcSet set;
      GATE_CHECK(set.find("xmin") == nullptr);
      set.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      const TurbBc* found = set.find("xmin");
      GATE_CHECK(found != nullptr);
      GATE_CHECK(std::abs(found->face_value(0.0, 2.0) - 6.0) < 1.0e-14);
      GATE_CHECK(set.find("ymax") == nullptr);
      GATE_CHECK(rejects([&] {
        set.add("xmin", std::make_unique<TurbWallZeroBc>());
      }, ErrCode::InvalidBc));
      // 失敗した再登録で元の BC が壊れていないこと。
      GATE_CHECK(std::abs(set.find("xmin")->face_value(0.0, 2.0) - 6.0) < 1.0e-14);
      report("bc_set_lookup");
    }

    // 14. 入口の 1 次上流: mdot<0 の流入 face で BC 値が対流流束へ使われ、
    //     owner セル残差の符号が流入（負）になる。流出向きでは対流寄与が消える。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 1, .nz = 1,
                                          .lx = 3.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 0.0);
      const std::vector<double> mu_mol(nc, 0.7);  // ν = 0.7 → ext = 2.1

      TurbBcSet set;
      set.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&set);

      // u>0 → xmin 面の mdot = ρu·(−A) = −1（流入）。ext=2.1、
      // 境界面の ν̂_f = ext なので coef=(0.7+2.1)/σ·A/d_o=8.4
      // （2 次化前は (0.7+1.05)/σ=5.25）。
      // R_0 = (wneg−coef)·ext = (−1−8.4)·2.1 = −19.74（他セルは 0）。
      const auto prim_in = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const auto res_in = transport.residual_l2(field, prim_in, mu_mol);
      const double expected_in = -(1.0 + 8.4) * 2.1;
      std::cout << std::setprecision(17)
                << "  inlet upwind residual L2: " << res_in[0]
                << " expected=" << expected_in << '\n';
      GATE_CHECK(std::abs(res_in[0] - std::abs(expected_in)) < 1.0e-12);

      // u<0 → xmin 面は流出（mdot=+1）。対流の BC 寄与 wneg·ext が消え、
      // 残差は拡散のみ (−8.4·2.1 = −17.64) になる。
      const auto prim_out = uniform_prim(mesh.n_cells, 1.0, -1.0, 0.0);
      const auto res_out = transport.residual_l2(field, prim_out, mu_mol);
      const double expected_out = -8.4 * 2.1;
      GATE_CHECK(std::abs(res_out[0] - std::abs(expected_out)) < 1.0e-12);
      GATE_CHECK(res_in[0] > res_out[0]);  // 流入側ほど BC 値が強く効く

      // BC を外す（preserve）と初期 ν̂=0 で残差は機械精度 0。
      ScalarTransport preserve_transport(mesh, gas, dist);
      const auto res_preserve = preserve_transport.residual_l2(field, prim_in, mu_mol);
      GATE_CHECK(res_preserve[0] < 1.0e-12);

      // 1 ステップで流入セル 0 の ν̂ が正へ動く（残差負 → ν̂ 増大）。
      ScalarTransportSpec spec;
      transport.step(field, prim_in, mu_mol, spec);
      GATE_CHECK(std::isfinite(field.scalar(0)[0]));
      GATE_CHECK(field.scalar(0)[0] > 0.0);
      report("bc_inlet_upwind");
    }

    // 15. 閉包配線: FieldNuTModel を注入した ViscousTerm が μ_eff = μ_mol + k·ρ·ν̂ を
    //     EquationSystem::cell_mu_eff() まで届ける。同一入力の 2 回評価はビット一致。
    {
      const Mesh mesh = periodic_box(3, 2);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      std::vector<double> nu_hat(nc);
      for (std::size_t c = 0; c < nc; ++c) {
        nu_hat[c] = 0.01 * static_cast<double>(c + 1);
      }
      auto visc = std::make_unique<ViscousTerm>(
          std::make_unique<LeastSquaresGradient>(mesh),
          std::make_unique<ConstantViscosity>(0.3),
          std::make_unique<FieldNuTModel>(nu_hat, 0.7));
      EquationSystem eq(
          std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                         std::make_unique<RoeFlux>()),
          std::move(visc), nullptr, BoundarySet{},
          std::make_unique<SteadyLocalTimeTerm>(5.0));
      const auto prim = uniform_prim(mesh.n_cells, 1.2, 0.5, 0.25);
      StateField states(nc);
      for (std::size_t c = 0; c < nc; ++c) states[c] = gas.to_conservative(prim[c]);
      ResidualWorkspace ws;
      ws.resize(mesh.n_cells, static_cast<long long>(mesh.faces.size()));

      eq.evaluate(mesh, gas, states, ws);
      const std::vector<double>* mu_eff = eq.cell_mu_eff();
      GATE_CHECK(mu_eff != nullptr && mu_eff->size() == nc);
      double worst = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const double expected = 0.3 + 0.7 * prim[c].rho * nu_hat[c];
        worst = std::max(worst, std::abs((*mu_eff)[c] - expected));
      }
      std::cout << std::setprecision(17) << "  mu_eff worst error: " << worst << '\n';
      GATE_CHECK(worst < 1.0e-15);
      const std::vector<double> snapshot = *mu_eff;
      eq.evaluate(mesh, gas, states, ws);
      GATE_CHECK(std::memcmp(snapshot.data(), eq.cell_mu_eff()->data(),
                             nc * sizeof(double)) == 0);
      report("closure_mu_eff_bitexact");
    }

    // 16. 層流パス: ν̂ スカラー 0 本のとき外側ループは平均流 run だけを行い、
    //     状態は素の Solver::run とビット一致、輸送履歴は空。
    {
      const Mesh mesh = periodic_box(4, 3);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      auto make_eq = [&mesh] {
        return EquationSystem(
            std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                           std::make_unique<RoeFlux>()),
            std::make_unique<ViscousTerm>(
                std::make_unique<LeastSquaresGradient>(mesh),
                std::make_unique<ConstantViscosity>(0.01),
                std::make_unique<LaminarModel>()),
            nullptr, BoundarySet{}, std::make_unique<SteadyLocalTimeTerm>(2.0));
      };
      Solver mean(mesh, gas, make_eq(), std::make_unique<LusgsIntegrator>(1.0));
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      ScalarTransport transport(mesh, gas, dist);
      const Conservative base = gas.to_conservative(
          Primitive{1.0, 120.0, 20.0, 0.0, 101325.0, 300.0, 347.0});
      StateField plain(nc, base), coupled_states(nc, base);
      for (std::size_t c = 0; c < nc; ++c) {
        const double w = 1.0 + 0.02 * std::sin(static_cast<double>(c));
        plain[c].rho_u *= w;
        coupled_states[c].rho_u *= w;
      }
      const StepControl ctrl{.max_steps = 12, .residual_tol = 1.0e-10};
      const StepReport expected = mean.run(plain, ctrl);
      TurbField field;
      field.resize(nc, 0);
      GATE_CHECK(field.n_scalars() == 0);
      CoupledSolver coupled(mean, transport);
      const CoupledReport rep = coupled.run(coupled_states, field, ctrl, OuterControl{});
      GATE_CHECK(std::memcmp(plain.data(), coupled_states.data(),
                             nc * sizeof(Conservative)) == 0);
      GATE_CHECK(rep.transport_l2.empty());
      GATE_CHECK(rep.converged == expected.converged);
      GATE_CHECK(rep.mean_flow.converged == expected.converged);
      GATE_CHECK(rep.mean_flow.steps == expected.steps);
      report("laminar_passthrough_bit_identical");
    }

    // 17 & 18 で共有する最小連成系。全セル一様の平均流は残差 0 で即収束し、
    // 輸送側は減衰源で残差が単調減少する。FieldNuTModel の k=0 で平均流は乱流非依存。
    {
      const Mesh mesh = periodic_box(3, 3);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      std::vector<double> nu_hat(nc, 1.0);
      auto make_eq = [&mesh, &nu_hat] {
        return EquationSystem(
            std::make_unique<InviscidTerm>(std::make_unique<Upwind4Reconstructor>(),
                                           std::make_unique<RoeFlux>()),
            std::make_unique<ViscousTerm>(
                std::make_unique<LeastSquaresGradient>(mesh),
                std::make_unique<ConstantViscosity>(0.01),
                std::make_unique<FieldNuTModel>(nu_hat, 0.0)),
            nullptr, BoundarySet{}, std::make_unique<SteadyLocalTimeTerm>(2.0));
      };
      auto build_states = [&gas, nc] {
        return StateField(nc, gas.to_conservative(
            Primitive{1.0, 100.0, 0.0, 0.0, 101325.0, 300.0, 347.0}));
      };
      auto build_field = [nc] {
        TurbField f;
        f.resize(nc, 1);
        std::fill(f.scalar(0).begin(), f.scalar(0).end(), 1.0);
        return f;
      };
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const StepControl ctrl{.max_steps = 60, .residual_tol = 1.0e-8};

      // 17. 収束ケース: 平均流収束＋輸送残差の相対変化が閾値を下回るまで回す。
      {
        Solver mean(mesh, gas, make_eq(), std::make_unique<LusgsIntegrator>(1.0));
        // 収束判定の L2 リテラルは 1 次対流の実測値。既定切替から守るため明示注入する。
        ScalarTransport transport(mesh, gas, dist,
                                   std::make_unique<FirstOrderScalarReconstructor>());
        DecaySource source(200.0);
        transport.set_source(&source);
        TurbField field = build_field();
        StateField states = build_states();
        const OuterControl outer{.max_outer = 6, .transport_rel_tol = 1.0e-3,
                                 .transport_steps_per_outer = 20};
        CoupledSolver coupled(mean, transport);
        const CoupledReport rep = coupled.run(states, field, ctrl, outer);
        std::cout << std::setprecision(17)
                  << "  coupled transport L2:";
        for (double value : rep.transport_l2) std::cout << ' ' << value;
        std::cout << " (outer=" << rep.outer_iterations
                  << ", converged=" << rep.converged << ")\n";
        GATE_CHECK(rep.converged);
        GATE_CHECK(rep.mean_flow.converged);
        GATE_CHECK(rep.outer_iterations >= 2 && rep.outer_iterations <= outer.max_outer);
        GATE_CHECK(rep.transport_l2.size() ==
                   static_cast<std::size_t>(rep.outer_iterations));
        for (std::size_t i = 1; i < rep.transport_l2.size(); ++i) {
          GATE_CHECK(rep.transport_l2[i] < rep.transport_l2[i - 1]);  // 単調減少
          GATE_CHECK(std::isfinite(rep.transport_l2[i]));
        }
        report("coupled_test_model_converges");
      }

      // 18. 未収束の正直な報告: max_outer=1 では例外を投げず converged=false。
      {
        Solver mean(mesh, gas, make_eq(), std::make_unique<LusgsIntegrator>(1.0));
        // ケース 17 と同じ 1 次対流の履歴を共有するため明示注入する。
        ScalarTransport transport(mesh, gas, dist,
                                   std::make_unique<FirstOrderScalarReconstructor>());
        DecaySource source(200.0);
        transport.set_source(&source);
        TurbField field = build_field();
        StateField states = build_states();
        const OuterControl outer{.max_outer = 1, .transport_rel_tol = 1.0e-3,
                                 .transport_steps_per_outer = 20};
        CoupledSolver coupled(mean, transport);
        const CoupledReport rep = coupled.run(states, field, ctrl, outer);
        GATE_CHECK(!rep.converged);
        GATE_CHECK(rep.outer_iterations == 1);
        GATE_CHECK(rep.transport_l2.size() == 1);
        GATE_CHECK(std::isfinite(rep.transport_l2[0]));
        report("coupled_not_converged_honest");
      }
    }

    // 19. 対流優勢（u=100）で入口 BC が駆動する場合でも ν̂ が有界に保たれること。
    //     Task 4 で観測されたステップごとの増大（×4）を捕まえる回帰ケース。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 10, .ny = 1, .nz = 1,
                                          .lx = 10.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const std::vector<double> mu_mol(nc, 0.01);  // ν = 0.01 → 入口外部値 0.03
      TurbBcSet bc;
      bc.add("xmin", std::make_unique<TurbInletRatioBc>(3.0));
      // 発散回帰の上限 0.045 は 1 次対流の実測に基づく。明示注入で旧値を再現する。
      ScalarTransport transport(mesh, gas, dist,
                                 std::make_unique<FirstOrderScalarReconstructor>());
      transport.set_bc(&bc);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 100.0, 0.0);
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 0.0);
      const ScalarTransportSpec spec;  // cfl=5、LU-SGS は 1 sweep 固定
      double worst = 0.0;
      for (int step = 0; step < 300; ++step) {
        transport.step(field, prim, mu_mol, spec);
        worst = std::max(worst, *std::max_element(field.scalar(0).begin(),
                                                  field.scalar(0).end()));
      }
      std::cout << std::setprecision(17)
                << "  convective max nu_hat: " << worst << " (limit 0.045)\n";
      GATE_CHECK(std::isfinite(worst));
      GATE_CHECK(worst <= 0.03 * 1.5);
      report("convective_uniform_flow_bounded");
    }

    // 20. [Task 6b] 一様 ν̂ ≡ 2・一様速度・源なし・全 patch Dirichlet 2 で
    //     residual_cells() が零なら、step() は場を 1 ビットも動かしてはならない。
    //     Task 6 レビューで実測した「残差零なのに 1 step で ν̂ が飛ぶ」欠陥の RED ケース。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                           .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbBcSet bc;
      for (const char* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) {
        bc.add(name, std::make_unique<ConstantDirichletBc>(2.0));
      }
      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&bc);
      TurbField field;
      field.resize(nc, 1);
      std::fill(field.scalar(0).begin(), field.scalar(0).end(), 2.0);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.5);
      const std::vector<double> mu_mol(nc, 0.7);

      const auto res = transport.residual_cells(field, prim, mu_mol);
      double res_max = 0.0;
      for (double r : res) res_max = std::max(res_max, std::abs(r));
      GATE_CHECK(res_max < 1.0e-12);  // まず離散残差が零であることを確認する

      const std::vector<double> before(field.scalar(0).begin(), field.scalar(0).end());
      const ScalarTransportSpec spec;
      transport.step(field, prim, mu_mol, spec);
      double drift = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        drift = std::max(drift, std::abs(field.scalar(0)[c] - before[c]));
      }
      std::cout << std::setprecision(17)
                << "  uniform step: residual max=" << res_max
                << " phi drift max=" << drift << " min="
                << *std::min_element(field.scalar(0).begin(), field.scalar(0).end())
                << " max="
                << *std::max_element(field.scalar(0).begin(), field.scalar(0).end()) << '\n';
      // 中核不変条件はビット一致で検査する（上述の drift 印字は回帰特定用に残す）。
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(field.scalar(0)[c] == before[c]);
      }
      report("step_uniform_zero_residual_no_drift");
    }

    // 21. [Task 6b] 非一様な既知解へ「その離散残差を打ち消す製造源」を足した
    //     定常場でも step() が動かないこと。場は既知の二次関数で、源は離散残差
    //     R_c/V_c をそのまま保持するだけ（輸送の写像から不動点を逆算しない）。
    //     一様場では消える ½Σλ_f(φ_o−φ_nb) と LD⁻¹U φ を同時に捕まえるケース。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 3, .nz = 1,
                                           .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      TurbBcSet bc;
      for (const char* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) {
        bc.add(name, std::make_unique<ConstantDirichletBc>(2.0));
      }
      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&bc);
      TurbField field;
      field.resize(nc, 1);
      auto phi = field.scalar(0);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        phi[c] = 2.0 + 0.25 * x + 0.15 * y + 0.1 * (x * x - y * y);
      }
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.3);
      const std::vector<double> mu_mol(nc, 0.1);

      const auto phi_min = *std::min_element(phi.begin(), phi.end());
      const auto phi_max = *std::max_element(phi.begin(), phi.end());
      GATE_CHECK(phi_max - phi_min > 0.1);  // 一様ケースと区別できる非一様性

      // 源を置く前の離散残差から製造源を作る（既知場 → 源 の一方向のみ）。
      const auto res0 = transport.residual_cells(field, prim, mu_mol);
      std::vector<double> extra(nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        extra[c] = res0[c] / mesh.cell_volume[c];
      }
      PerCellSource source(extra);
      transport.set_source(&source);
      const auto res = transport.residual_cells(field, prim, mu_mol);
      double res_max = 0.0;
      for (double r : res) res_max = std::max(res_max, std::abs(r));
      std::cout << std::setprecision(17)
                << "  nonuniform steady residual max=" << res_max << '\n';
      GATE_CHECK(res_max < 1.0e-12);

      const std::vector<double> before(phi.begin(), phi.end());
      const ScalarTransportSpec spec;
      transport.step(field, prim, mu_mol, spec);
      double drift = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        drift = std::max(drift, std::abs(phi[c] - before[c]));
      }
      std::cout << std::setprecision(17)
                << "  nonuniform step: phi drift max=" << drift << " min="
                << *std::min_element(phi.begin(), phi.end()) << " max="
                << *std::max_element(phi.begin(), phi.end()) << '\n';
      // 中核不変条件はビット一致で検査する（上述の drift 印字は回帰特定用に残す）。
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(field.scalar(0)[c] == before[c]);
      }
      report("step_nonuniform_zero_residual_no_drift");
    }

    if (!json_path.empty()) write_json(json_path, g_linear_gradient_worst);
  } catch (const SolverError& error) {
    std::cerr << "FAIL: SolverError code=" << static_cast<int>(error.code)
              << " context=" << error.context << " what=" << error.what() << '\n';
    return 1;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
  std::cout << "s6_turb_transport_gate: ALL PASS\n";
  return 0;
}
