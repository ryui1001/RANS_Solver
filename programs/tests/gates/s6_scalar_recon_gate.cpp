// ============================================================================
// ① 役割 (Role):
//    スカラーの勾配制限関数と面値再構成を検査する統合 Gate。
// ② 主な公開 API・数式 (Public API & Equations):
//    ScalarSlopeLimiter / ScalarVenkatakrishnanLimiter::compute_limiters()、
//    ScalarReconstructor / FirstOrderScalarReconstructor / MusclScalarReconstructor、
//    ScalarFaceGeom、LeastSquaresGradient::compute_scalar_gradients()。
//    φ = min_f (r² + 2r + η²)/(r² + r + 2 + η²)、r = Δ_ext/Δ_f、
//    η² = (Kh)³/Δ_f²（立石 (2015) §4.1.2 式(4.25) 系のスカラー写し）。
//    q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]（κ=0 既定）。
//    1 次等価: wpos·phi_L + wneg·phi_R = conv_o·φ_o + conv_e·other（機械精度）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch5-second-order-mms.md Task 1 / Task 2
//    - docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md 6.1 / 6.2
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/sa_model.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"
#include "rans/turb/scalar_transport.hpp"
#include "rans/turb/turb_bc.hpp"
#include "rans/turb/turb_field.hpp"

namespace {
std::vector<std::string> g_cases;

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

// 設計書 6.2 により φ = 1 の無制限版は製品ヘッダへ置かず、Gate 内の検証用部品とする。
class GateNoLimiter final : public rans::ScalarSlopeLimiter {
 public:
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): 統一 API の固定署名。
  void compute_limiters(const rans::Mesh& mesh, std::span<const double>,
                        std::span<const double>, std::span<double> phi_out) const override {
    if (static_cast<long long>(phi_out.size()) != mesh.n_cells) {
      throw rans::SolverError(rans::ErrCode::CountMismatch,
                              "GateNoLimiter output span size mismatch");
    }
    std::fill(phi_out.begin(), phi_out.end(), 1.0);
  }
  // NOLINTEND(bugprone-easily-swappable-parameters)
};

// 従来の mesh.faces から Gate 用の ScalarFaceGeom を作るヘルパ。
// 境界面の neighbour は owner と同値、active は内面のみ 1 とする
// （ScalarTransport の FaceConn と同じ取り決め）。
// 輸送系テスト用の定義済み壁距離場（実計算は不要、全セルに正の値を置く）。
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

// 全セル一様な原始変数。
// NOLINTNEXTLINE(bugprone-easily-swappable-parameters): rho/u/v は役割が異なる。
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

// テスト用の 2 次再構成部品（無制限・κ=0）。製品コードに実行時切替を増やさないため
// Gate 内に置く（設計書 6.2 と同じ方針）。
std::unique_ptr<rans::ScalarReconstructor> make_muscl_recon() {
  return std::make_unique<rans::MusclScalarReconstructor>(
      std::make_unique<GateNoLimiter>(), 0.0);
}

// 既知の線形場 ν̂ = c0 + cx·x + cy·y に対する Dirichlet 外部値部品。
// face_value は owner セル中心値＋patch ごとの一定シフトを返す。直交一様格子では
// セル中心→面の距離が一定なので、シフト 1 個で面上値を厳密に再現できる。
class LinearDirichletBc final : public rans::TurbBc {
 public:
  explicit LinearDirichletBc(double shift) : shift_(shift) {}
  double face_value(double interior, double) const override { return interior + shift_; }

 private:
  double shift_;
};

// 一定の明示源 s と陰係数 Λ を返すテスト部品。
class ConstSource final : public rans::TransportSource {
 public:
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters): s / lambda は役割が異なる
  ConstSource(double s, double lambda) : s_(s), lambda_(lambda) {}
  // 固定署名。s_out と d_implicit_out は役割が異なる。
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
  void evaluate(const rans::TransportCellContext&, double& s_out,
                double& d_implicit_out) const override {
    s_out = s_;
    d_implicit_out = lambda_;
  }

 private:
  double s_;
  double lambda_;
};

// 明示源 s_c をセルごとに保持するテスト部品（陰係数 Λ = 0）。
class VectorSource final : public rans::TransportSource {
 public:
  explicit VectorSource(std::vector<double> s) : s_(std::move(s)) {}
  // 固定署名。s_out と d_implicit_out は役割が異なる。
  // NOLINTNEXTLINE(bugprone-easily-swappable-parameters)
  void evaluate(const rans::TransportCellContext& ctx, double& s_out,
                double& d_implicit_out) const override {
    s_out = s_[static_cast<std::size_t>(ctx.cell)];
    d_implicit_out = 0.0;
  }

 private:
  std::vector<double> s_;
};

std::vector<rans::ScalarFaceGeom> make_scalar_faces(const rans::Mesh& mesh) {
  const auto nf = mesh.faces.size();
  const auto n_int = static_cast<std::size_t>(mesh.n_interior_faces);
  std::vector<rans::ScalarFaceGeom> faces(nf);
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const rans::FaceGeom& f = mesh.faces[fi];
    faces[fi].owner = f.owner;
    faces[fi].neighbour = (fi < n_int) ? f.neighbour : f.owner;
    std::copy_n(f.centroid, 3, faces[fi].centroid);
    std::copy_n(f.centroid, 3, faces[fi].centroid_nb);  // 内面・境界面は両中心が同一
    faces[fi].active = (fi < n_int) ? 1.0 : 0.0;
  }
  return faces;
}

void write_json(const std::string& path) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_scalar_recon_gate\",\n  \"cases\": [";
  for (std::size_t i = 0; i < g_cases.size(); ++i) {
    os << (i == 0 ? "\n" : ",\n") << "    {\"name\": \"" << g_cases[i]
       << "\", \"pass\": true}";
  }
  os << "\n  ]\n}\n";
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
    std::cout << "s6_scalar_recon_gate: スカラー再構成系骨格の統合 Gate\n";

    // 1. Gate 内検証部品の φ は全セルで厳密 1。製品 API の長さ検査もここで見る。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      std::vector<double> q(nc, 0.0), grad3(3 * nc, 0.0), phi(nc, -1.0);
      const GateNoLimiter gate_no_limiter;
      gate_no_limiter.compute_limiters(mesh, q, grad3, phi);
      for (double value : phi) GATE_CHECK(value == 1.0);
      const ScalarVenkatakrishnanLimiter limiter;
      GATE_CHECK(rejects([&] {
        limiter.compute_limiters(mesh, std::span<const double>(q.data(), nc - 1), grad3, phi);
      }, ErrCode::CountMismatch));
      GATE_CHECK(rejects([&] {
        limiter.compute_limiters(mesh, q, std::span<const double>(grad3.data(), 3 * nc - 1), phi);
      }, ErrCode::CountMismatch));
      GATE_CHECK(rejects([&] {
        limiter.compute_limiters(mesh, q, grad3, std::span<double>(phi.data(), nc - 1));
      }, ErrCode::CountMismatch));
      report("scalar_limiter_gate_no_limiter_is_one");
    }

    // 2. 符号が入れ替わる合成場で φ が [0,1] に収まること。
    //    Δ_ext の符号は Δ_f に揃うため r < 0 は構造的に到達しない。既存版から写した
    //    eval_vk_phi の非正 r ガードは r = 0 の退化ケースで覆う（k=0 なら φ=0、
    //    k=1 なら φ=η²/(2+η²)）。中央セルを近傍より低くし、勾配を反向きにして
    //    Δ_f < 0 かつ Δ_ext = q_min − q_c = 0 を作る。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 5, .ny = 5, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      std::vector<double> q(nc), grad3(3 * nc), phi(nc);
      for (std::size_t c = 0; c < nc; ++c) {
        const int i = static_cast<int>(c % 5);
        const int j = static_cast<int>(c / 5);
        q[c] = ((i + j) % 2 == 0) ? 1.0 : -1.0;
      }
      const std::size_t center = 2 + 5 * 2;
      for (const long long nb : {11L, 13L, 7L, 17L}) {
        q[static_cast<std::size_t>(nb)] = 1.0;
      }
      q[center] = 0.0;
      grad.compute_scalar_gradients(q, grad3);
      grad3[3 * center] = -2.0;  // +x 面で Δ_f < 0、Δ_ext = q_min − q_c = 0 → r = 0
      grad3[3 * center + 1] = 0.0;
      grad3[3 * center + 2] = 0.0;

      const ScalarVenkatakrishnanLimiter limiter;
      limiter.compute_limiters(mesh, q, grad3, phi);
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::isfinite(phi[c]));
        GATE_CHECK(phi[c] >= 0.0 && phi[c] <= 1.0);
      }
      // Δ_f = −0.2、ΔV = 0.04 → η² = 1、r = 0 → φ = 1/3（有限・[0,1] 内）。
      std::cout << std::setprecision(17)
                << "  zero-r center phi (k=1): " << phi[center] << '\n';
      GATE_CHECK(std::abs(phi[center] - 1.0 / 3.0) < 1.0e-15);
      const ScalarVenkatakrishnanLimiter limiter_k0(0.0);
      limiter_k0.compute_limiters(mesh, q, grad3, phi);
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::isfinite(phi[c]));
        GATE_CHECK(phi[c] >= 0.0 && phi[c] <= 1.0);
      }
      GATE_CHECK(phi[center] == 0.0);  // k=0 の !(r>0) ガード
      report("scalar_limiter_venkatakrishnan_in_unit_interval");
    }

    // 3. 滑らかな場 q = x² + y² では臨界点から離れた内部セルで φ → 1。
    //    閾値は未実測の推定ではなく、η² = (Kh)³/Δ_f² から導かれる期待値を実測で確かめる。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 101, .ny = 101, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      std::vector<double> q(nc), grad3(3 * nc), phi(nc);
      std::size_t n_selected = 0;
      double phi_min = 1.0;
      long long worst_cell = -1;
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        q[c] = x * x + y * y;
      }
      grad.compute_scalar_gradients(q, grad3);
      const ScalarVenkatakrishnanLimiter limiter;
      limiter.compute_limiters(mesh, q, grad3, phi);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        if (x <= 0.3 || x >= 0.7 || y <= 0.3 || y >= 0.7) continue;
        ++n_selected;
        if (phi[c] < phi_min) {
          phi_min = phi[c];
          worst_cell = static_cast<long long>(c);
        }
      }
      std::cout << std::setprecision(17)
                << "  smooth field phi_min: " << phi_min
                << " at cell " << worst_cell << " (selected=" << n_selected << ")\n";
      GATE_CHECK(n_selected > 0);
      GATE_CHECK(phi_min >= 1.0 - 1.0e-2);
      report("scalar_limiter_venkatakrishnan_smooth_field_near_one");
    }

    // 4. 定数場（∇q = 0）と微小勾配（Δ_f → 0）で NaN・inf が出ないこと。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 4, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      std::vector<double> q(nc, 7.0), grad3(3 * nc), phi(nc);
      grad.compute_scalar_gradients(q, grad3);
      for (double value : grad3) GATE_CHECK(value == 0.0);
      const ScalarVenkatakrishnanLimiter limiter;
      limiter.compute_limiters(mesh, q, grad3, phi);
      for (double value : phi) {
        GATE_CHECK(std::isfinite(value));
        GATE_CHECK(value == 1.0);
      }
      grad3[0] = 1.0e-200;  // ごく小さな Δ_f でも有限（η² の発散は φ=1 側へ扱う）
      limiter.compute_limiters(mesh, q, grad3, phi);
      for (double value : phi) {
        GATE_CHECK(std::isfinite(value));
        GATE_CHECK(value >= 0.0 && value <= 1.0);
      }
      report("scalar_limiter_venkatakrishnan_zero_gradient_guard");
    }

    // 5. 1 次部品の owner 側は全面で q[owner]（厳密一致）。反対側は内面が
    //    q[neighbour]、BC 登録境界が external[fi]（ここでは全境界面を登録済みとする）。
    //    入力長の不一致は CountMismatch で拒否する（既存部品と同じ契約）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc), grad3(3 * nc, 0.0), external(nf, 999.0);
      std::vector<double> bc_flag(nf, 1.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) q[c] = 0.5 + static_cast<double>(c);
      const FirstOrderScalarReconstructor recon;
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      for (std::size_t fi = 0; fi < nf; ++fi) {
        const ScalarFaceGeom& f = faces[fi];
        const double owner = q[static_cast<std::size_t>(f.owner)];
        GATE_CHECK(phi_L[fi] == owner);
        const double expected_R = (f.active == 1.0)
                                      ? q[static_cast<std::size_t>(f.neighbour)]
                                      : external[fi];
        GATE_CHECK(phi_R[fi] == expected_R);
      }
      GATE_CHECK(rejects([&] {
        recon.reconstruct(mesh, faces, std::span<const double>(q.data(), nc - 1), grad3,
                          external, bc_flag, phi_L, phi_R);
      }, ErrCode::CountMismatch));
      report("scalar_recon_first_order_equals_cell_value");
    }

    // 6. 一様場では勾配も差も 0 なので、全面で再構成値が変化しない（厳密一致）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 4, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc, 5.5), grad3(3 * nc), external(nf, 5.5);
      std::vector<double> bc_flag(nf, 1.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      for (std::size_t fi = 0; fi < nf; ++fi) {
        GATE_CHECK(phi_L[fi] == 5.5);
        GATE_CHECK(phi_R[fi] == 5.5);
      }
      report("scalar_recon_uniform_field_no_change");
    }

    // 7. κ=0・無制限の 2 次スキームは直交格子の線形場を壊さない。
    //    内部面のみを検査し、境界面は含めない（境界の補正は別ケースで見る）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 7, .ny = 5, .nz = 1,
                                          .lx = 1.4, .ly = 1.1, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc), grad3(3 * nc), external(nf, 0.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        q[c] = 2.0 * x - 3.0 * y + 1.0;
      }
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      double max_err = 0.0;
      for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
        const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
        const double exact = 2.0 * f.centroid[0] - 3.0 * f.centroid[1] + 1.0;
        max_err = std::max(max_err, std::abs(phi_L[static_cast<std::size_t>(fi)] - exact));
        max_err = std::max(max_err, std::abs(phi_R[static_cast<std::size_t>(fi)] - exact));
      }
      std::cout << std::setprecision(17)
                << "  linear field max |phi_f - q(x_f)| (interior): " << max_err << '\n';
      GATE_CHECK(max_err <= 1.0e-12);
      report("scalar_recon_linear_field_exact");
    }

    // 8. BC 登録済みの境界面は neighbour 側を外部値そのものとする（厳密一致）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc), grad3(3 * nc), external(nf, 0.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) {
        q[c] = 1.0 + static_cast<double>(c) * 0.25;
      }
      grad.compute_scalar_gradients(q, grad3);
      for (std::size_t fi = static_cast<std::size_t>(mesh.n_interior_faces); fi < nf; ++fi) {
        external[fi] = 100.0 + static_cast<double>(fi);
        bc_flag[fi] = 1.0;
      }
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      std::size_t n_boundary = 0;
      for (std::size_t fi = static_cast<std::size_t>(mesh.n_interior_faces); fi < nf; ++fi) {
        ++n_boundary;
        GATE_CHECK(phi_R[fi] == external[fi]);
      }
      GATE_CHECK(n_boundary > 0);
      report("scalar_recon_boundary_inflow_uses_external");
    }

    // 9. 未登録 patch（bc_flag = 0）の境界面は owner 値のまま（補正ゼロ・厳密一致）。
    //    勾配・外部値は意図的に非零にして、補正が効いていないことを確認する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc), grad3(3 * nc), external(nf, 777.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        q[c] = x * x + 2.0 * y;
      }
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      std::size_t n_boundary = 0;
      for (std::size_t fi = static_cast<std::size_t>(mesh.n_interior_faces); fi < nf; ++fi) {
        ++n_boundary;
        const double owner = q[static_cast<std::size_t>(mesh.faces[fi].owner)];
        GATE_CHECK(phi_L[fi] == owner);
        GATE_CHECK(phi_R[fi] == owner);
      }
      GATE_CHECK(n_boundary > 0);
      report("scalar_recon_preserve_face_uses_owner_value");
    }

    // 10. 1 次再構成値が既存上流流束 F1 = conv_o·φ_o + conv_e·other と機械精度で一致する。
    //     負流束 (mdot<0) の内面を含む 3 種の面を 1 ケースでまとめて検査する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      const auto n_int = static_cast<std::size_t>(mesh.n_interior_faces);
      std::vector<double> q(nc), grad3(3 * nc, 0.0), external(nf, 0.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      std::vector<double> mdot(nf, -1.25);
      for (std::size_t c = 0; c < nc; ++c) q[c] = 0.25 + 1.5 * static_cast<double>(c);

      // 面 0: 内面 mdot<0 → phi_R は neighbour。面 1: 内面 mdot>0。
      // 面 n_int: BC 登録境界 → phi_R = external。面 n_int+1: preserve → phi_R = q[owner]。
      mdot[1] = 2.0;
      external[n_int] = 8.5;
      bc_flag[n_int] = 1.0;
      external[n_int + 1] = 999.0;
      bc_flag[n_int + 1] = 0.0;

      const FirstOrderScalarReconstructor recon;
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      for (const std::size_t fi : {std::size_t{0}, std::size_t{1}, n_int, n_int + 1}) {
        const ScalarFaceGeom& f = faces[fi];
        const double a = f.active;
        const double h = bc_flag[fi];
        const double wpos = std::max(mdot[fi], 0.0);
        const double wneg = std::min(mdot[fi], 0.0);
        // scalar_transport.cpp:246-252 の conv_o / conv_e と同じ係数。
        const double conv_o = wpos + (1.0 - a) * (1.0 - h) * wneg;
        const double conv_e = (a + (1.0 - a) * h) * wneg;
        const double other_phi = a * q[static_cast<std::size_t>(f.neighbour)] +
                                 (1.0 - a) * external[fi];
        const double f1 = conv_o * q[static_cast<std::size_t>(f.owner)] + conv_e * other_phi;
        const double f2 = wpos * phi_L[fi] + wneg * phi_R[fi];
        GATE_CHECK(f1 == f2);
      }
      // 負流束の内面では従来の誤り（phi_R = q[owner]）なら一致しないことの直接確認。
      GATE_CHECK(phi_R[0] == q[static_cast<std::size_t>(faces[0].neighbour)]);
      GATE_CHECK(phi_R[0] != q[static_cast<std::size_t>(faces[0].owner)]);
      report("scalar_recon_first_order_matches_upwind_flux");
    }

    // 11. active = 1 の周期面スロットでは owner / neighbour が対向セルを向く。
    //     external は意図的に別値にして、active 重みが効いていることも同時に見る。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      std::vector<ScalarFaceGeom> faces = make_scalar_faces(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = faces.size();
      std::vector<double> q(nc), grad3(3 * nc, 0.0), external(nf, 999.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) q[c] = 1.0 + 2.0 * static_cast<double>(c);

      // 周期ペアの片側スロットを追加（ScalarTransport の faces_ 周期面と同じ形）。
      ScalarFaceGeom periodic{};
      periodic.owner = 0;
      periodic.neighbour = static_cast<long long>(nc) - 1;
      periodic.active = 1.0;
      std::copy_n(mesh.faces[0].centroid, 3, periodic.centroid);
      std::copy_n(mesh.faces[0].centroid, 3, periodic.centroid_nb);
      faces.push_back(periodic);
      const std::size_t pfi = nf;
      external.push_back(789.0);
      bc_flag.push_back(0.0);
      phi_L.push_back(-1.0);
      phi_R.push_back(-1.0);

      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, faces, q, grad3, external, bc_flag, phi_L, phi_R);
      GATE_CHECK(phi_L[pfi] == q[static_cast<std::size_t>(periodic.owner)]);
      GATE_CHECK(phi_R[pfi] == q[static_cast<std::size_t>(periodic.neighbour)]);
      GATE_CHECK(phi_L[pfi] != external[pfi]);
      GATE_CHECK(phi_R[pfi] != external[pfi]);
      report("scalar_recon_periodic_face_uses_opposing_cell");
    }

    // ---- Task 3: ScalarTransport への注入と deferred correction ----

    // 12. FirstOrderScalarReconstructor を明示注入した結果が、Task 6b 修正後の
    //     1 次スナップショットと機械精度で一致する。1 次部品では ΔF = 0 なので
    //     補正は乗らず、「既定に依存しない 1 次経路」の固定基準として照合する。
    //     Task 6b で LU-SGS を増分量形へ替え、½Σλ のラグを右辺で打ち消したため
    //     経路値が意図的に変わった（旧値は docs/s6_implementation.md のトリアージ表）。
    //     数値の書き換えで合格させたのではなく、実測値を新しい基準として固定する。
    {
      // Task 6b 修正後のスナップショット（2026-11-24 実測・全 12 セル）。
      const std::vector<double> first_order_snapshot = {
          1.8212766581824342, 2.1035204491468682, 2.5100825735958692,
          2.8761047780903732, 3.3067108890694414, 3.6831398228752739,
          4.1053363204086706, 4.5003176665723315, 4.8172300136824120,
          5.2308566372996781, 5.6540908026367172, 6.0552474994856977};
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      GATE_CHECK(first_order_snapshot.size() == nc);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.2);
      const std::vector<double> mu_mol(nc, 0.5);
      const ConstSource source(0.3, 0.7);
      const ScalarTransportSpec spec;

      TurbField field_explicit;
      field_explicit.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        field_explicit.scalar(0)[c] = 1.0 + 0.5 * static_cast<double>(c);
      }
      ScalarTransport transport_explicit(
          mesh, gas, dist, std::make_unique<FirstOrderScalarReconstructor>());
      transport_explicit.set_source(&source);
      transport_explicit.step(field_explicit, prim, mu_mol, spec);

      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(field_explicit.scalar(0)[c] == first_order_snapshot[c]);
      }
      std::cout << std::setprecision(17)
                << "  first-order injection cell0: " << field_explicit.scalar(0)[0] << '\n';
      report("deferred_correction_zero_for_first_order_part");
    }

    // 12b. 既定の再構成部品が 2 次系（κ=0 MUSCL + Venkatakrishnan k=1）であることを
    //     同じ部品の明示注入とのビット一致で固定する。1 次明示注入とは必ず差が出る
    //     ことも同時に見て、一致が自明（補正ゼロ）でないことを担保する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.2);
      const std::vector<double> mu_mol(nc, 0.5);
      const ConstSource source(0.3, 0.7);
      const ScalarTransportSpec spec;

      // 2 次効果が乗るよう、x 方向に 2 次、y 方向に 1 次の初期場を置く。
      auto make_initial = [&] {
        TurbField f;
        f.resize(static_cast<int>(nc), 1);
        for (std::size_t c = 0; c < nc; ++c) {
          const double x = mesh.cell_centroid[3 * c];
          const double y = mesh.cell_centroid[3 * c + 1];
          f.scalar(0)[c] = 1.0 + 0.1 * x * x + 0.05 * y;
        }
        return f;
      };

      TurbField field_default = make_initial();
      ScalarTransport transport_default(mesh, gas, dist);
      transport_default.set_source(&source);
      transport_default.step(field_default, prim, mu_mol, spec);

      TurbField field_muscl2 = make_initial();
      ScalarTransport transport_muscl2(
          mesh, gas, dist,
          std::make_unique<MusclScalarReconstructor>(
              std::make_unique<ScalarVenkatakrishnanLimiter>()));
      transport_muscl2.set_source(&source);
      transport_muscl2.step(field_muscl2, prim, mu_mol, spec);

      TurbField field_first = make_initial();
      ScalarTransport transport_first(
          mesh, gas, dist, std::make_unique<FirstOrderScalarReconstructor>());
      transport_first.set_source(&source);
      transport_first.step(field_first, prim, mu_mol, spec);

      double max_gap = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(field_default.scalar(0)[c] == field_muscl2.scalar(0)[c]);
        max_gap = std::max(max_gap, std::abs(field_default.scalar(0)[c] -
                                             field_first.scalar(0)[c]));
      }
      std::cout << std::setprecision(17)
                << "  default vs first-order max gap: " << max_gap << '\n';
      GATE_CHECK(max_gap > 1.0e-12);
      report("default_reconstruction_is_second_order_bitwise");
    }

    // 13. 固定点ケース: 一様速度で線形場を流す。2 次系では線形場が 1 ステップ後も
    //     保たれ、1 次系は境界由来の離散誤差で減衰する（両者の差 >= 1e-6）。
    //     入力場を固定すれば step は源項に対してアフィンなので、
    //     「2 次系の step が初始場を動かさない」源項を Richardson 反復で求め、
    //     同じ源項を 1 次系へ入れて差を見る。ΔF の符号が誤っていると
    //     2 次系は 1 次系と同じ固定点へ寄るため、この差が消える。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 21, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, 0.0);  // ν=0、拡散は ν̂/σ のみ
      ScalarTransportSpec spec;
      spec.cfl = 5.0;  // 既定値。十分大きな時間刻みで 1 次系との差を
                       // 1e-6 以上にする（再構成補正の効果を検出する感度）。

      TurbField initial;
      initial.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        initial.scalar(0)[c] = 1.0 + 0.1 * mesh.cell_centroid[3 * c];
      }

      ScalarTransport transport2(mesh, gas, dist, make_muscl_recon());
      ScalarTransport transport1(mesh, gas, dist,
                                  std::make_unique<FirstOrderScalarReconstructor>());

      // 入力 initial を固定した step 写像（源項 s → 更新後場）。
      auto run_with_source = [&](ScalarTransport& transport,
                                 const std::vector<double>& s) {
        TurbField out = initial;
        VectorSource src(s);
        transport.set_source(&src);
        transport.step(out, prim, mu_mol, spec);
        std::vector<double> result(nc);
        for (std::size_t c = 0; c < nc; ++c) result[c] = out.scalar(0)[c];
        return result;
      };

      const std::vector<double> s_zero(nc, 0.0);
      const std::vector<double> f0 = run_with_source(transport2, s_zero);
      std::vector<double> target(nc);  // d = φ_initial − f0
      for (std::size_t c = 0; c < nc; ++c) target[c] = initial.scalar(0)[c] - f0[c];

      // step 写像は入力場を固定すれば源項に対してアフィン。M[:,j] = ∂f[c]/∂s[j] を
      // 単位基底 probes で求め、M·s_fix = target をガウス消去で解く（反復不要・厳密）。
      std::vector<std::vector<double>> mat(nc, std::vector<double>(nc));
      for (std::size_t j = 0; j < nc; ++j) {
        std::vector<double> ej(nc, 0.0);
        ej[j] = 1.0;
        const std::vector<double> fj = run_with_source(transport2, ej);
        for (std::size_t c = 0; c < nc; ++c) mat[c][j] = fj[c] - f0[c];
      }
      std::vector<double> s_fix = target;
      for (std::size_t k = 0; k < nc; ++k) {
        std::size_t pivot = k;
        for (std::size_t i = k + 1; i < nc; ++i) {
          if (std::abs(mat[i][k]) > std::abs(mat[pivot][k])) pivot = i;
        }
        std::swap(mat[k], mat[pivot]);
        std::swap(s_fix[k], s_fix[pivot]);
        const double diag = mat[k][k];
        GATE_CHECK(std::abs(diag) > 1.0e-30);
        for (std::size_t i = k + 1; i < nc; ++i) {
          const double factor = mat[i][k] / diag;
          for (std::size_t j = k; j < nc; ++j) mat[i][j] -= factor * mat[k][j];
          s_fix[i] -= factor * s_fix[k];
        }
      }
      for (std::size_t kk = nc; kk-- > 0;) {
        for (std::size_t j = kk + 1; j < nc; ++j) s_fix[kk] -= mat[kk][j] * s_fix[j];
        s_fix[kk] /= mat[kk][kk];
      }

      const std::vector<double> f2 = run_with_source(transport2, s_fix);
      const std::vector<double> f1 = run_with_source(transport1, s_fix);

      // 2 次系は全セルで線形場を保つ。厳密線形場では内部面の ΔF が発散で
      // 打消し合うため、1 次系との差は境界隣接セルに集中する（そこを検査）。
      double max_err2 = 0.0, max_err1_bnd = 0.0, min_gap_bnd = std::numeric_limits<double>::max();
      for (std::size_t c = 0; c < nc; ++c) {
        max_err2 = std::max(max_err2, std::abs(f2[c] - initial.scalar(0)[c]));
        if (c < 3 || c + 3 >= nc) {
          const double exact = initial.scalar(0)[c];
          max_err1_bnd = std::max(max_err1_bnd, std::abs(f1[c] - exact));
          min_gap_bnd = std::min(min_gap_bnd, std::abs(f2[c] - f1[c]));
        }
      }
      std::cout << std::setprecision(17)
                << "  fixed point: max_err2=" << max_err2 << " max_err1_bnd=" << max_err1_bnd
                << " min_gap_bnd=" << min_gap_bnd << '\n';
      GATE_CHECK(max_err2 < 1.0e-10);
      GATE_CHECK(max_err1_bnd > 1.0e-6);
      GATE_CHECK(min_gap_bnd > 1.0e-6);
      report("deferred_correction_fixed_point_is_second_order");
    }

    // 14. 補正込みの残差で保存則恒等式が機械精度で成り立つ（源項なし・ConstSource あり）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 5, .ny = 4, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.8, -0.3);
      const std::vector<double> mu_mol(nc, 0.4);
      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        field.scalar(0)[c] = 1.0 + 0.2 * static_cast<double>(c);
      }

      ScalarTransport transport(mesh, gas, dist, make_muscl_recon());
      const ConstSource source(1.5, 0.7);
      for (int variant = 0; variant < 2; ++variant) {
        if (variant == 0) transport.set_source(nullptr);
        else transport.set_source(&source);

        const std::vector<double> residual = transport.residual_cells(field, prim, mu_mol);
        const double boundary = transport.net_boundary_flux_sum(field, prim, mu_mol);
        double sum_r = 0.0, sum_src = 0.0;
        for (std::size_t c = 0; c < nc; ++c) {
          sum_r += residual[c];
          sum_src += mesh.cell_volume[c] * (variant == 0 ? 0.0 : 0.7 * field.scalar(0)[c] - 1.5);
        }
        const double err = std::abs(sum_r - (boundary + sum_src));
        std::cout << std::setprecision(17)
                  << "  conservation identity (variant=" << variant << "): err=" << err << '\n';
        GATE_CHECK(err < 1.0e-12);
      }
      report("deferred_correction_conservation_identity");
    }

    // 15. 陰行列が再構成部品に依存しないことを間接検査する。
    //     R1 − R2 = −ΣσΔF を 1 次系の明示源として与えれば、2 次系の右辺と
    //     完全に一致する。したがって両者の step 結果は機械精度で一致する。
    //     （陰係数が 2 次側で変わっていればこの一致は壊れる。）
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 6, .ny = 4, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.2, 0.4);
      const std::vector<double> mu_mol(nc, 0.3);
      const ScalarTransportSpec spec;
      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        field.scalar(0)[c] = 2.0 + 0.15 * static_cast<double>(c);
      }

      ScalarTransport transport1(mesh, gas, dist,
                                  std::make_unique<FirstOrderScalarReconstructor>());
      ScalarTransport transport2(mesh, gas, dist, make_muscl_recon());
      const std::vector<double> r1 = transport1.residual_cells(field, prim, mu_mol);
      const std::vector<double> r2 = transport2.residual_cells(field, prim, mu_mol);
      std::vector<double> corr(nc);
      for (std::size_t c = 0; c < nc; ++c) corr[c] = r1[c] - r2[c];  // = −ΣσΔF
      std::vector<double> s_corr(nc);
      for (std::size_t c = 0; c < nc; ++c) s_corr[c] = corr[c] / mesh.cell_volume[c];
      const VectorSource corr_source(s_corr);

      TurbField field1 = field;
      transport1.set_source(&corr_source);
      transport1.step(field1, prim, mu_mol, spec);

      TurbField field2 = field;
      transport2.set_source(nullptr);
      transport2.step(field2, prim, mu_mol, spec);

      double worst = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        worst = std::max(worst, std::abs(field1.scalar(0)[c] - field2.scalar(0)[c]));
      }
      std::cout << std::setprecision(17) << "  implicit matrix unchanged: worst=" << worst << '\n';
      GATE_CHECK(worst < 1.0e-12);
      report("deferred_correction_implicit_matrix_unchanged");
    }

    // 16. 補正符号の反転検出: 均一格子・均一速度の「線形場」では内部面の ΔF が
    //     発散で打消し合い符号反転を検出できない（既存ケース 13 の限界）。
    //     ここでは凸な二次場 ν̂ = 0.5 + x² を使い、内部セルで ΔF ≠ 0 にする。
    //     u>0 の単調増加場では 2 次再構成面値 φ_L = φ(x_f) + O(h²) > φ_o なので
    //       ΔF = mdot·(φ_L − φ_o) > 0、
    //       セル残差差 R2 − R1 = ΣσΔF = mdot·Δx² > 0 （内部セルで一定）。
    //     したがって R2[c] − R1[c] > 0 が正符号の期待値。ΔF を一貫反転すると
    //     R_inv − R1 = −ΣσΔF < 0 となりこの検査が FAIL する（絶対値ではなく符号を見る）。
    //     さらに step 更新量の差 f2 − f1 = −P·(R2−R1) も反符号になることを併せて検査する。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 21, .ny = 1, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);  // u = +1
      const std::vector<double> mu_mol(nc, 0.0);
      const ScalarTransportSpec spec;

      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        field.scalar(0)[c] = 0.5 + x * x;  // 凸・単調増加（境界を除き ΔF > 0）
      }

      ScalarTransport transport1(mesh, gas, dist,
                                  std::make_unique<FirstOrderScalarReconstructor>());
      ScalarTransport transport2(mesh, gas, dist, make_muscl_recon());
      const std::vector<double> r1 = transport1.residual_cells(field, prim, mu_mol);
      const std::vector<double> r2 = transport2.residual_cells(field, prim, mu_mol);

      TurbField f1 = field;
      transport1.step(f1, prim, mu_mol, spec);
      TurbField f2 = field;
      transport2.step(f2, prim, mu_mol, spec);

      // 境界影響の無い内部セル（両端から 3 セル以上離れた領域）だけを見る。
      double min_resid_diff = std::numeric_limits<double>::max();
      double max_step_diff = -std::numeric_limits<double>::max();
      std::size_t n_checked = 0;
      const double dx = 1.0 / 21.0;
      for (std::size_t c = 3; c + 3 < nc; ++c) {
        min_resid_diff = std::min(min_resid_diff, r2[c] - r1[c]);
        // f2 − f1 は R2 − R1 と反符号（更新は残差を引く向き）。
        max_step_diff = std::max(max_step_diff, f2.scalar(0)[c] - f1.scalar(0)[c]);
        ++n_checked;
      }
      GATE_CHECK(n_checked > 0);
      std::cout << std::setprecision(17)
                << "  correction sign: min(R2-R1)=" << min_resid_diff
                << " max(f2-f1)=" << max_step_diff
                << " expected mdot*dx^2=" << dx * dx << '\n';
      // 正符号: R2−R1 = +mdot·Δx² > 0、f2−f1 < 0。符号が反転すれば両方とも反転する。
      GATE_CHECK(min_resid_diff > 0.5 * dx * dx);
      GATE_CHECK(max_step_diff < 0.0);
      report("deferred_correction_sign_detected_on_quadratic_field");
    }

    // 17. 境界面の拡散係数を面上値で評価することの直接検査（線形場・純拡散）。
    //     ν̂ = c0 + cx·x + cy·y を全 patch Dirichlet で囲み、速度は零にする。
    //     直交一様格子では (φ_c − φ_f)/d_owner が線形場で厳密なので、
    //     ν̂_f の評価点だけが拡散流束の誤差源になる。ν̂_f を 0.5(φ_c+φ_f)
    //     （面から h/4 内側）でevalすると O(h) の差が残り、φ_f（面上）で
    //     evalすると機械精度で解析値へ一致する。
    //     同時に内面の 2 点面差分が不変であることを内部セルの残差で確認する。
    {
      constexpr int nx = 9, ny = 7;
      constexpr double lx = 0.9, ly = 0.7;
      const Mesh mesh = BoxMeshGenerator({.nx = nx, .ny = ny, .nz = 1,
                                          .lx = lx, .ly = ly, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      constexpr double nu = 0.05;
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 0.0, 0.0);  // u = v = 0（純拡散）
      const std::vector<double> mu_mol(nc, nu);                     // rho = 1

      constexpr double c0 = 0.3, cx = 0.8, cy = -0.5;
      const double hx = lx / static_cast<double>(nx);
      const double hy = ly / static_cast<double>(ny);
      auto phi_exact = [&](double x, double y) { return c0 + cx * x + cy * y; };

      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        field.scalar(0)[c] =
            phi_exact(mesh.cell_centroid[3 * c], mesh.cell_centroid[3 * c + 1]);
      }

      TurbBcSet bcs;
      bcs.add("xmin", std::make_unique<LinearDirichletBc>(-cx * hx / 2.0));
      bcs.add("xmax", std::make_unique<LinearDirichletBc>(cx * hx / 2.0));
      bcs.add("ymin", std::make_unique<LinearDirichletBc>(-cy * hy / 2.0));
      bcs.add("ymax", std::make_unique<LinearDirichletBc>(cy * hy / 2.0));
      bcs.add("zmin", std::make_unique<LinearDirichletBc>(0.0));
      bcs.add("zmax", std::make_unique<LinearDirichletBc>(0.0));

      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&bcs);

      // 境界面の合計流束（残差の owner 側と同じ符号）を解析値と比べる。
      const double flux_num = transport.net_boundary_flux_sum(field, prim, mu_mol);
      double flux_exact = 0.0;
      std::vector<unsigned char> touches_bnd(nc, 0);
      for (long long fi = mesh.n_interior_faces;
           fi < static_cast<long long>(mesh.faces.size()); ++fi) {
        const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
        const std::size_t o = static_cast<std::size_t>(f.owner);
        // nz=1 では全セルが zmin/zmax に接する。z 法線面は φ が z に依存しないので
        // 流束が零で残差へ寄与せず、内面検査の「境界隣接」には数えない。
        if (f.area_vec[2] == 0.0) touches_bnd[o] = 1;
        const double phi_f = phi_exact(f.centroid[0], f.centroid[1]);
        const double phi_c =
            phi_exact(mesh.cell_centroid[3 * o], mesh.cell_centroid[3 * o + 1]);
        const double coef = (nu + phi_f) / SaModel::kSigma * f.area / f.d_owner;
        flux_exact += coef * (phi_c - phi_f);
      }

      // 内面: 境界に接しないセルの残差が 2 点面差分の解析値と機械精度で一致する。
      // ここは修正前後で不変であることの証拠として、先に印刷しておく。
      const std::vector<double> residual = transport.residual_cells(field, prim, mu_mol);
      double err_int = 0.0;
      std::size_t n_int_checked = 0;
      for (std::size_t c = 0; c < nc; ++c) {
        if (touches_bnd[c]) continue;
        double r_exact = 0.0;
        for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
          const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
          const std::size_t o = static_cast<std::size_t>(f.owner);
          const std::size_t nb = static_cast<std::size_t>(f.neighbour);
          if (o != c && nb != c) continue;
          const double phi_f = phi_exact(f.centroid[0], f.centroid[1]);
          const double delta = f.d_owner + f.d_neighbour;
          const double coef = (nu + phi_f) / SaModel::kSigma * f.area / delta;
          const double phi_c =
              phi_exact(mesh.cell_centroid[3 * c], mesh.cell_centroid[3 * c + 1]);
          const std::size_t other = (o == c) ? nb : o;
          const double phi_other = phi_exact(mesh.cell_centroid[3 * other],
                                             mesh.cell_centroid[3 * other + 1]);
          r_exact += coef * (phi_c - phi_other);
        }
        err_int = std::max(err_int, std::abs(residual[c] - r_exact));
        ++n_int_checked;
      }
      const double err_bnd = std::abs(flux_num - flux_exact);
      std::cout << std::setprecision(17)
                << "  interior diffusion residual max |err| (cells=" << n_int_checked
                << "): " << err_int << '\n'
                << "  boundary diffusion flux: numeric=" << flux_num
                << " exact=" << flux_exact << " |err|=" << err_bnd << '\n';
      GATE_CHECK(n_int_checked > 0);
      GATE_CHECK(err_bnd < 1.0e-12);
      GATE_CHECK(err_int < 1.0e-12);
      report("boundary_diffusion_coefficient_second_order");
    }

    // 18. 流出境界面の対流面値が二次場で厳密であること（Task 6d）。
    //     ν̂ = c0 + cx·x + q2·x² の「セル平均」を入れ、一様 u>0 を流す。
    //     全 patch の BC を ext = interior（shift 0）にすると境界面の拡散流束は零で、
    //     net_boundary_flux_sum は xmin の −mdot·φ_o と xmax の +mdot·φ_f だけになる。
    //     流入側は BC 値 φ_o、流出側の φ_f は内側 3 セルの二次補外で厳密 q(lx) になる。
    //     線形 MUSCL（片側勾配）では O(h²) の差が残り、この検査で検出できる。
    {
      constexpr int nx = 9, ny = 9;
      constexpr double lx = 1.0, c0 = 0.5, cx = 0.3, cy = 0.2, q2 = 0.1;
      const Mesh mesh = BoxMeshGenerator({.nx = nx, .ny = ny, .nz = 1,
                                          .lx = lx, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const double h = lx / static_cast<double>(nx);  // hx = hy
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, 0.0);  // ν = 0（ν̂ 由来の拡散のみ、BC で打消す）

      // x, y とも同じ二次係数（等方）: セル平均との差 = q2·(hx²+hy²)/12 = q2·h²/6。
      auto q = [&](double x, double y) {
        return c0 + cx * x + cy * y + q2 * (x * x + y * y);
      };
      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        field.scalar(0)[c] = q(x, y) + q2 * h * h / 6.0;
      }

      TurbBcSet bcs;
      for (const char* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) {
        bcs.add(name, std::make_unique<LinearDirichletBc>(0.0));
      }
      ScalarTransport transport(mesh, gas, dist);
      transport.set_bc(&bcs);

      const double flux_num = transport.net_boundary_flux_sum(field, prim, mu_mol);
      double flux_exact = 0.0;
      for (int j = 0; j < ny; ++j) {
        const double y = (static_cast<double>(j) + 0.5) * h;
        const double qbar_0 = q(0.5 * h, y) + q2 * h * h / 6.0;
        flux_exact += h * (q(lx, y) - qbar_0);  // 面Area = dy·dz = h
      }
      std::cout << std::setprecision(17)
                << "  outflow boundary convection flux: numeric=" << flux_num
                << " exact=" << flux_exact << " |err|=" << std::abs(flux_num - flux_exact)
                << '\n';
      GATE_CHECK(std::abs(flux_num - flux_exact) < 1.0e-12);
      report("outflow_boundary_convection_second_order");
    }

    // 19. 着脱可能性: 1 次部品を注入すると Dirichlet 登録面でも二次補外が効かず純 1 次になる。
    //     setup と同じ二次場・BC で FirstOrderScalarReconstructor を注入する。
    //     1 次の流出面値は q̄_last（セル平均）なので、正味流束は
    //     Σ_j h·[q(1−h/2,y) − q(h/2,y)] = Σ_j h·(cx+q2)(1−h) になる。
    //     補外が部品選択と無関係に製品側で効くなら前ケースの二次値へ一致し、ここで検出できる。
    {
      constexpr int nx = 9, ny = 9;
      constexpr double lx = 1.0, c0 = 0.5, cx = 0.3, cy = 0.2, q2 = 0.1;
      const Mesh mesh = BoxMeshGenerator({.nx = nx, .ny = ny, .nz = 1,
                                          .lx = lx, .ly = 1.0, .lz = 1.0}).build();
      const IdealGas gas(1.4, 287.0);
      const WallDistanceField dist = make_defined_dist(mesh.n_cells);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const double h = lx / static_cast<double>(nx);
      const auto prim = uniform_prim(mesh.n_cells, 1.0, 1.0, 0.0);
      const std::vector<double> mu_mol(nc, 0.0);

      auto q = [&](double x, double y) {
        return c0 + cx * x + cy * y + q2 * (x * x + y * y);
      };
      TurbField field;
      field.resize(static_cast<int>(nc), 1);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        field.scalar(0)[c] = q(x, y) + q2 * h * h / 6.0;
      }
      TurbBcSet bcs;
      for (const char* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}) {
        bcs.add(name, std::make_unique<LinearDirichletBc>(0.0));
      }
      ScalarTransport transport(mesh, gas, dist,
                                std::make_unique<FirstOrderScalarReconstructor>());
      transport.set_bc(&bcs);

      const double flux_num = transport.net_boundary_flux_sum(field, prim, mu_mol);
      double flux_1st = 0.0, flux_2nd = 0.0;
      for (int j = 0; j < ny; ++j) {
        const double y = (static_cast<double>(j) + 0.5) * h;
        flux_1st += h * (q(lx - 0.5 * h, y) - q(0.5 * h, y));
        const double qbar_0 = q(0.5 * h, y) + q2 * h * h / 6.0;
        flux_2nd += h * (q(lx, y) - qbar_0);
      }
      std::cout << std::setprecision(17)
                << "  first-order injection at BC: numeric=" << flux_num
                << " exact_1st=" << flux_1st << " exact_2nd=" << flux_2nd
                << " |err_1st|=" << std::abs(flux_num - flux_1st) << '\n';
      GATE_CHECK(std::abs(flux_num - flux_1st) < 1.0e-12);
      GATE_CHECK(std::abs(flux_num - flux_2nd) > 1.0e-3);
      report("first_order_injection_stays_first_order_at_bc");
    }

    if (!json_path.empty()) write_json(json_path);
  } catch (const SolverError& error) {
    std::cerr << "FAIL: SolverError code=" << static_cast<int>(error.code)
              << " context=" << error.context << " what=" << error.what() << '\n';
    return 1;
  } catch (const std::exception& error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    return 1;
  }
  std::cout << "s6_scalar_recon_gate: ALL PASS\n";
  return 0;
}
