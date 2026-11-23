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
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <string>
#include <vector>

#include "rans/core/state.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/mesh/box_generator.hpp"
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
      if (!json_path.empty()) write_json(json_path, worst);
    }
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
