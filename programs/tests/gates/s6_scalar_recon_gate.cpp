// ============================================================================
// ① 役割 (Role):
//    スカラーの勾配制限関数と面値再構成を検査する統合 Gate。
// ② 主な公開 API・数式 (Public API & Equations):
//    ScalarSlopeLimiter / ScalarVenkatakrishnanLimiter::compute_limiters()、
//    ScalarReconstructor / FirstOrderScalarReconstructor / MusclScalarReconstructor、
//    LeastSquaresGradient::compute_scalar_gradients()。
//    φ = min_f (r² + 2r + η²)/(r² + r + 2 + η²)、r = Δ_ext/Δ_f、
//    η² = (Kh)³/Δ_f²（立石 (2015) §4.1.2 式(4.25) 系のスカラー写し）。
//    q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]（κ=0 既定）。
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
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/scalar_slope_limiter.hpp"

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

    // 5. 1 次部品は内部面・境界面を問わず両側とも owner 値（厳密一致）。
    //    入力長の不一致は CountMismatch で拒否する（既存部品と同じ契約）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = mesh.faces.size();
      std::vector<double> q(nc), grad3(3 * nc, 0.0), external(nf, 999.0);
      std::vector<double> bc_flag(nf, 1.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) q[c] = 0.5 + static_cast<double>(c);
      const FirstOrderScalarReconstructor recon;
      recon.reconstruct(mesh, q, grad3, external, bc_flag, phi_L, phi_R);
      for (std::size_t fi = 0; fi < nf; ++fi) {
        const double owner = q[static_cast<std::size_t>(mesh.faces[fi].owner)];
        GATE_CHECK(phi_L[fi] == owner);
        GATE_CHECK(phi_R[fi] == owner);
      }
      GATE_CHECK(rejects([&] {
        recon.reconstruct(mesh, std::span<const double>(q.data(), nc - 1), grad3,
                          external, bc_flag, phi_L, phi_R);
      }, ErrCode::CountMismatch));
      report("scalar_recon_first_order_equals_cell_value");
    }

    // 6. 一様場では勾配も差も 0 なので、全面で再構成値が変化しない（厳密一致）。
    {
      const Mesh mesh = BoxMeshGenerator({.nx = 4, .ny = 4, .nz = 1,
                                          .lx = 1.0, .ly = 1.0, .lz = 1.0}).build();
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = mesh.faces.size();
      std::vector<double> q(nc, 5.5), grad3(3 * nc), external(nf, 5.5);
      std::vector<double> bc_flag(nf, 1.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, q, grad3, external, bc_flag, phi_L, phi_R);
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
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = mesh.faces.size();
      std::vector<double> q(nc), grad3(3 * nc), external(nf, 0.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        q[c] = 2.0 * x - 3.0 * y + 1.0;
      }
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, q, grad3, external, bc_flag, phi_L, phi_R);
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
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = mesh.faces.size();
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
      recon.reconstruct(mesh, q, grad3, external, bc_flag, phi_L, phi_R);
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
      const LeastSquaresGradient grad(mesh);
      const auto nc = static_cast<std::size_t>(mesh.n_cells);
      const auto nf = mesh.faces.size();
      std::vector<double> q(nc), grad3(3 * nc), external(nf, 777.0);
      std::vector<double> bc_flag(nf, 0.0), phi_L(nf, -1.0), phi_R(nf, -1.0);
      for (std::size_t c = 0; c < nc; ++c) {
        const double x = mesh.cell_centroid[3 * c];
        const double y = mesh.cell_centroid[3 * c + 1];
        q[c] = x * x + 2.0 * y;
      }
      grad.compute_scalar_gradients(q, grad3);
      const MusclScalarReconstructor recon(std::make_unique<GateNoLimiter>(), 0.0);
      recon.reconstruct(mesh, q, grad3, external, bc_flag, phi_L, phi_R);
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
