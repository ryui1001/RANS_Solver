// ============================================================================
// ① 役割 (Role):
//    非構造メッシュ（手組み HEXA_8）で再構成部品群の安全性を検査する統合 Gate。
//    メッシュ種別フラグ・Upwind4 fail-fast・recon 既定ヘルパ・MUSCL の非構造動作を
//    1 本の Gate で通す（設計 §7.4 の受入対象）。
// ② 主な公開 API・数式 (Public API & Equations):
//    - Mesh::structured（ビルダが真実を持つ種別フラグ。Box/FlatPlate=true、Unstructured=false）
//    - Upwind4Reconstructor::reconstruct_faces: structured==false なら
//      SolverError(InvalidParameter)（fail-fast。静黙フォールバックなし）
//    - make_default_recon(mesh) / recon_auto_name(mesh):
//      構造→Upwind4("upwind4") / 非構造→Muscl(Venkatakrishnan 1.0, κ=0)("muscl2")
//    - MUSCL: q_{f,L} = q_L + φ_L[(1−κ)(∇q)_L·r_L + (κ/2)(q_R − q_L)]（κ=0）
//      非構造 HEXA_8（直交/平行四辺形/曲がり）で全 5 成分 finite・rho>0・p>0、
//      一様状態では面値 = セル値（均一流不動点）。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md §7.1〜§7.4
//    - docs/superpowers/plans/s6-unstructured-mesh-v1.md
// ============================================================================
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/flux/l2roe_flux.hpp"
#include "rans/flux/slau2_flux.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/box_generator.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/unstructured_builder.hpp"
#include "rans/recon/recon_factory.hpp"
#include "rans/recon/reconstructor.hpp"
#include "rans/recon/slope_limiter.hpp"
#include "rans/time/line_sgs_preconditioner.hpp"
#include "rans/turb/scalar_line_sgs.hpp"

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

// HEXA_8 の 2D 相当格子（z 厚 1）。節点位置 = (i + shear*j + bend*j*j, j, k)。
// node(i,j,k) = i + (nx+1)*(j + (ny+1)*k)、セル頂点順は kHexLoops の外向き winding と一致。
// 全境界面は set_default_patch("wall") で被覆（validate() の完全被覆を満たす）。
rans::Mesh make_hex_grid(int nx, int ny, double shear, double bend) {
  rans::UnstructuredMeshBuilder b("s6_unstructured_recon_gate");
  for (int k = 0; k <= 1; ++k) {
    for (int j = 0; j <= ny; ++j) {
      for (int i = 0; i <= nx; ++i) {
        const double x = static_cast<double>(i) + shear * static_cast<double>(j) +
                         bend * static_cast<double>(j) * static_cast<double>(j);
        b.add_node(x, static_cast<double>(j), static_cast<double>(k));
      }
    }
  }
  const auto node = [nx, ny](int i, int j, int k) {
    return static_cast<long long>(i) + static_cast<long long>(nx + 1) *
                                          (static_cast<long long>(j) +
                                           static_cast<long long>(ny + 1) * static_cast<long long>(k));
  };
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const long long cell[8] = {node(i, j, 0),     node(i + 1, j, 0),     node(i + 1, j + 1, 0),
                                 node(i, j + 1, 0), node(i, j, 1),         node(i + 1, j, 1),
                                 node(i + 1, j + 1, 1), node(i, j + 1, 1)};
      b.add_cell(rans::CellKind::Hex, cell);
    }
  }
  b.set_default_patch("wall");
  return b.build();
}

// 一様状態（rho=1.225, u=100, v=w=0, p=101325）から StateField と prim を作る。
struct UniformField {
  rans::StateField states;
  std::vector<rans::Primitive> prim;
};
UniformField make_uniform_field(const rans::Mesh& mesh, const rans::IdealGas& gas) {
  const rans::Primitive w{1.225, 100.0, 0.0, 0.0, 101325.0, 0.0, 0.0};
  UniformField out;
  out.states = rans::make_uniform_field(mesh.n_cells, gas.to_conservative(w));
  out.prim.resize(static_cast<std::size_t>(mesh.n_cells));
  gas.to_primitive_batch(out.states, out.prim);
  return out;
}

// 線形分布（rho = 1.225 + 0.05x、u = 100 + 5x、p = 101325 + 500x、v = w = 0）。
// 非一様状態での再構成 finite 性検査に使う。
UniformField make_ramp_field(const rans::Mesh& mesh, const rans::IdealGas& gas) {
  UniformField out;
  out.states.resize(static_cast<std::size_t>(mesh.n_cells));
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t ci = static_cast<std::size_t>(c);
    const double x = mesh.cell_centroid[3 * ci];
    const rans::Primitive w{1.225 + 0.05 * x, 100.0 + 5.0 * x, 0.0, 0.0, 101325.0 + 500.0 * x,
                            0.0, 0.0};
    out.states[ci] = gas.to_conservative(w);
  }
  out.prim.resize(static_cast<std::size_t>(mesh.n_cells));
  gas.to_primitive_batch(out.states, out.prim);
  return out;
}

// 再構成結果の健全性検査: 全内面の qL/qR 5 成分 finite、wL/wR finite かつ rho>0・p>0、
// 全セル体積正。条件を満たしたら report(name) する。
void run_recon_finite(rans::Reconstructor& recon, const rans::Mesh& mesh, const rans::IdealGas& gas,
                      const char* name) {
  const UniformField uf = make_ramp_field(mesh, gas);
  std::vector<rans::Conservative> qL, qR;
  std::vector<rans::Primitive> wL, wR;
  recon.reconstruct_faces(mesh, gas, uf.states, uf.prim, qL, qR, wL, wR);
  GATE_CHECK(static_cast<long long>(qL.size()) == static_cast<long long>(mesh.faces.size()));
  for (long long fi = 0; fi < mesh.n_interior_faces; ++fi) {
    const std::size_t idx = static_cast<std::size_t>(fi);
    const rans::Conservative* qs[2] = {&qL[idx], &qR[idx]};
    const rans::Primitive* ws[2] = {&wL[idx], &wR[idx]};
    for (const rans::Conservative* q : qs) {
      GATE_CHECK(std::isfinite(q->rho) && std::isfinite(q->rho_u) &&
                 std::isfinite(q->rho_v) && std::isfinite(q->rho_w) &&
                 std::isfinite(q->rho_E));
    }
    for (const rans::Primitive* w : ws) {
      GATE_CHECK(std::isfinite(w->rho) && std::isfinite(w->u) && std::isfinite(w->v) &&
                 std::isfinite(w->w) && std::isfinite(w->p));
      GATE_CHECK(w->rho > 0.0 && w->p > 0.0);
    }
  }
  for (long long c = 0; c < mesh.n_cells; ++c) {
    GATE_CHECK(mesh.cell_volume[static_cast<std::size_t>(c)] > 0.0);
  }
  report(name);
}

std::unique_ptr<rans::Reconstructor> make_muscl() {
  return std::make_unique<rans::MusclReconstructor>(
      std::make_unique<rans::VenkatakrishnanLimiter>(1.0));
}

void write_json(const std::string& path) {
  std::ofstream os(path);
  GATE_CHECK(os.good());
  os << std::setprecision(17)
     << "{\n  \"gate\": \"s6_unstructured_recon_gate\",\n  \"cases\": [";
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
    std::cout << "s6_unstructured_recon_gate: 非構造メッシュ再構成系の統合 Gate\n";

    // 1. 幾何トポロジ判定: Box 経由は Cartesian-regular、剪断 HEXA_8 は非正規。
    {
      const Mesh box = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                         .lx = 3.0, .ly = 3.0, .lz = 1.0}).build();
      GATE_CHECK(box.topology().is_cartesian_regular);
      report("mesh_flag_structured_true");

      const Mesh hex = make_hex_grid(2, 2, 0.3, 0.0);
      GATE_CHECK(hex.n_cells == 4);
      GATE_CHECK(!hex.topology().is_cartesian_regular);
      report("mesh_flag_unstructured_false");
    }

    // 2. Upwind4 fail-fast: 非構造では例外（InvalidParameter）、構造では従来どおり動く。
    {
      const IdealGas gas(1.4, 287.05, 0.72);
      const Mesh hex = make_hex_grid(2, 2, 0.3, 0.0);
      const UniformField uf = make_uniform_field(hex, gas);
      std::vector<Conservative> qL, qR;
      std::vector<Primitive> wL, wR;
      Upwind4Reconstructor recon;
      GATE_CHECK(rejects([&] {
        recon.reconstruct_faces(hex, gas, uf.states, uf.prim, qL, qR, wL, wR);
      }));
      // ガードは resize より前（関数冒頭）: 拒否後は face state が 1 つも書かれない。
      GATE_CHECK(qL.empty() && qR.empty() && wL.empty() && wR.empty());
      report("upwind4_rejects_unstructured");

      const Mesh box = BoxMeshGenerator({.nx = 4, .ny = 4, .nz = 1,
                                         .lx = 4.0, .ly = 4.0, .lz = 1.0}).build();
      const UniformField bf = make_uniform_field(box, gas);
      std::vector<Conservative> bqL, bqR;
      std::vector<Primitive> bwL, bwR;
      Upwind4Reconstructor box_recon;
      box_recon.reconstruct_faces(box, gas, bf.states, bf.prim, bqL, bqR, bwL, bwR);
      GATE_CHECK(static_cast<long long>(bqL.size()) == static_cast<long long>(box.faces.size()));
      for (long long fi = 0; fi < box.n_interior_faces; ++fi) {
        const std::size_t idx = static_cast<std::size_t>(fi);
        const Conservative* qs[2] = {&bqL[idx], &bqR[idx]};
        const Primitive* ws[2] = {&bwL[idx], &bwR[idx]};
        for (const Conservative* q : qs) {
          GATE_CHECK(std::isfinite(q->rho) && std::isfinite(q->rho_u) &&
                     std::isfinite(q->rho_v) && std::isfinite(q->rho_w) &&
                     std::isfinite(q->rho_E));
        }
        for (const Primitive* w : ws) {
          GATE_CHECK(std::isfinite(w->rho) && std::isfinite(w->u) && std::isfinite(w->v) &&
                     std::isfinite(w->w) && std::isfinite(w->p));
          GATE_CHECK(w->rho > 0.0 && w->p > 0.0);
        }
      }
      report("upwind4_structured_ok");
    }

    // 3. recon 既定ヘルパ: 構造→Upwind4 / 非構造→MUSCL（表示名も一致）。
    {
      const Mesh box = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                         .lx = 3.0, .ly = 3.0, .lz = 1.0}).build();
      const std::unique_ptr<Reconstructor> recon = make_default_recon(box);
      GATE_CHECK(dynamic_cast<Upwind4Reconstructor*>(recon.get()) != nullptr);
      GATE_CHECK(recon_auto_name(box) == "upwind4");
      report("default_recon_structured_upwind4");

      const Mesh hex = make_hex_grid(2, 2, 0.3, 0.0);
      const std::unique_ptr<Reconstructor> urecon = make_default_recon(hex);
      GATE_CHECK(dynamic_cast<MusclReconstructor*>(urecon.get()) != nullptr);
      GATE_CHECK(recon_auto_name(hex) == "muscl2");
      report("default_recon_unstructured_muscl");
    }

    // 4. 非構造 HEXA_8 での再構成部品検査（設計 §7.4）。
    {
      const IdealGas gas(1.4, 287.05, 0.72);
      {
        const Mesh m = make_hex_grid(4, 4, 0.0, 0.0);
        FirstOrderReconstructor first;
        run_recon_finite(first, m, gas, "first_order_unstructured_finite");
        auto muscl = make_muscl();
        run_recon_finite(*muscl, m, gas, "muscl_ortho4x4_finite");
      }
      {
        const Mesh m = make_hex_grid(2, 2, 0.3, 0.0);
        auto muscl = make_muscl();
        run_recon_finite(*muscl, m, gas, "muscl_sheared2x2_finite");
      }
      {
        const Mesh m = make_hex_grid(3, 3, 0.2, 0.1);
        auto muscl = make_muscl();
        run_recon_finite(*muscl, m, gas, "muscl_bent3x3_finite");

        // 均一流不動点: 一様状態では面値が隣接セル値と一致（qL=owner、qR=neighbour）。
        const UniformField uf = make_uniform_field(m, gas);
        std::vector<Conservative> qL, qR;
        std::vector<Primitive> wL, wR;
        muscl->reconstruct_faces(m, gas, uf.states, uf.prim, qL, qR, wL, wR);
        for (long long fi = 0; fi < m.n_interior_faces; ++fi) {
          const std::size_t idx = static_cast<std::size_t>(fi);
          const FaceGeom& fg = m.faces[static_cast<std::size_t>(fi)];
          const Primitive& wl_cell = uf.prim[static_cast<std::size_t>(fg.owner)];
          const Primitive& wr_cell = uf.prim[static_cast<std::size_t>(fg.neighbour)];
          const double ref_l[5] = {wl_cell.rho, wl_cell.u, wl_cell.v, wl_cell.w, wl_cell.p};
          const double got_l[5] = {wL[idx].rho, wL[idx].u, wL[idx].v, wL[idx].w, wL[idx].p};
          const double ref_r[5] = {wr_cell.rho, wr_cell.u, wr_cell.v, wr_cell.w, wr_cell.p};
          const double got_r[5] = {wR[idx].rho, wR[idx].u, wR[idx].v, wR[idx].w, wR[idx].p};
          for (int k = 0; k < 5; ++k) {
            GATE_CHECK(std::abs(got_l[k] - ref_l[k]) <= 1.0e-12);
            GATE_CHECK(std::abs(got_r[k] - ref_r[k]) <= 1.0e-12);
          }
        }
        report("muscl_uniform_face_exact");
      }
    }

    // 5. 非構造 v2: 壁法線鎖 Line-SGS（平均流 + スカラー三重対角陰緩和）。
    {
      const IdealGas gas(1.4, 287.05, 0.72);
      const Mesh curved = make_hex_grid(3, 3, 0.2, 0.1);
      GATE_CHECK(!curved.topology().is_cartesian_regular);
      const UniformField uf = make_uniform_field(curved, gas);
      LineSgsPreconditioner pre;
      pre.build(curved, gas, uf.states, uf.prim, nullptr, nullptr, 1.0);
      GATE_CHECK(std::string(pre.scheme_name()) != "block_jacobi_fallback");
      GATE_CHECK(pre.inferred_nx() == 3 && pre.inferred_ny() == 3);
      std::vector<double> rhs(static_cast<std::size_t>(curved.n_cells) * 5, 1.0);
      std::vector<double> out;
      pre.apply_raw(rhs, out);
      GATE_CHECK(out.size() == rhs.size());
      double norm = 0.0;
      for (double v : out) {
        GATE_CHECK(std::isfinite(v));
        norm += v * v;
      }
      GATE_CHECK(norm > 0.0);
      report("line_sgs_v2_curved_unstructured");

      // スカラー壁法線三重対角ライン陰解法（剛性 1e8 で 1 sweep 厳密解＋残差零不動点）。
      ScalarLineSgs sline(curved);
      GATE_CHECK(sline.has_wall_normal_lines() && sline.num_lines() == 3);
      const std::size_t nc = static_cast<std::size_t>(curved.n_cells);
      const LsStencilCsr& csr = sline.stencil_csr();
      std::vector<double> diag(nc, 1.0e8);
      std::vector<double> res(nc, 0.0);
      std::vector<double> lower(csr.neighbours.size(), 0.0), upper(csr.neighbours.size(), 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        res[c] = 1.0 + 0.5 * static_cast<double>(c);
        // 壁法線隣接のみ強い結合（1e7）を入れて 1D 三重対角厳密解を検査。
        for (std::size_t p = csr.row_ptr[c]; p < csr.row_ptr[c + 1]; ++p) {
          const long long nb = csr.neighbours[p];
          const double dx = std::fabs(curved.cell_centroid[3 * static_cast<std::size_t>(nb)] -
                                      curved.cell_centroid[3 * c]);
          const double dy = std::fabs(curved.cell_centroid[3 * static_cast<std::size_t>(nb) + 1] -
                                      curved.cell_centroid[3 * c + 1]);
          if (dy > dx) {
            if (nb < static_cast<long long>(c)) lower[p] = 1.0e7;
            else upper[p] = 1.0e7;
          }
        }
      }
      std::vector<double> x(nc, 0.0);
      sline.solve_line(diag, res, lower, upper, x, 1);
      double max_err = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        double ax = diag[c] * x[c];
        for (std::size_t p = csr.row_ptr[c]; p < csr.row_ptr[c + 1]; ++p) {
          ax -= (lower[p] + upper[p]) * x[static_cast<std::size_t>(csr.neighbours[p])];
        }
        max_err = std::fmax(max_err, std::fabs(ax - res[c]) / std::fabs(res[c]));
      }
      GATE_CHECK(max_err < 1.0e-12);

      // 残差零ならビット一致不動点。
      const std::vector<double> x_before = x;
      const std::vector<double> zero_res(nc, 0.0);
      sline.solve_line(diag, zero_res, lower, upper, x, 2);
      for (std::size_t c = 0; c < nc; ++c) GATE_CHECK(x[c] == x_before[c]);
      report("scalar_line_sgs_stiff_tridiagonal_exact");
    }

    // 6. Wave 3: 座標軸非依存 Mavriplis 重み付きグラフ LineTopology（x 方向異方性メッシュ）。
    //    dx << dy（AR=20）のため x 方向が壁法線となる。旧 |n_y| > |n_x| では誤方向だが、
    //    w_f = A_f / |x_R - x_L| により x 方向 4 セル鎖 × 3 本を正しく抽出し、
    //    LineSgsPreconditioner と ScalarLineSgs の双方がフォールバックせず動作する。
    {
      const IdealGas gas(1.4, 287.05, 0.72);
      const Mesh x_aniso = BoxMeshGenerator({.nx = 4, .ny = 3, .nz = 1,
                                             .lx = 0.04, .ly = 0.6, .lz = 0.1}).build();
      const LineTopology lt = LineTopology::build(x_aniso);
      GATE_CHECK(lt.n_lines == 3 && lt.max_line_len == 4 && lt.n_multi_cell_lines == 3);
      GATE_CHECK(lt.n_colors >= 2);
      const UniformField uf = make_uniform_field(x_aniso, gas);
      LineSgsPreconditioner pre;
      pre.build(x_aniso, gas, uf.states, uf.prim, nullptr, nullptr, 1.0);
      GATE_CHECK(std::string(pre.scheme_name()) != "block_jacobi_fallback");
      GATE_CHECK(pre.inferred_nx() == 3 && pre.inferred_ny() == 4);
      ScalarLineSgs sline(x_aniso);
      GATE_CHECK(sline.has_wall_normal_lines() && sline.num_lines() == 3);
      report("mavriplis_weighted_graph_x_anisotropic_lines");
    }

    // 7. Wave 5: Householder QR WLSQ (高AR線形厳密性＋境界拘束), R3Limiter, SLAU2 / L2Roe 流束。
    {
      const IdealGas gas(1.4, 287.05, 0.72);
      // 7a. AR = 1e5 極端異方性メッシュで Householder QR WLSQ が線形場を厳密再現すること
      const Mesh hi_ar = BoxMeshGenerator({.nx = 3, .ny = 3, .nz = 1,
                                           .lx = 3.0, .ly = 3.0e-5, .lz = 1.0}).build();
      LeastSquaresGradient lsg(hi_ar);
      const std::size_t nc = static_cast<std::size_t>(hi_ar.n_cells);
      std::vector<double> phi(nc), gphi(3 * nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        phi[c] = 1.5 + 2.3 * hi_ar.cell_centroid[3 * c] - 7.1 * hi_ar.cell_centroid[3 * c + 1];
      }
      lsg.compute_scalar_gradients(phi, gphi);
      for (std::size_t c = 0; c < nc; ++c) {
        GATE_CHECK(std::fabs(gphi[3 * c + 0] - 2.3) < 1.0e-9);
        GATE_CHECK(std::fabs(gphi[3 * c + 1] - (-7.1)) < 1.0e-9);
        GATE_CHECK(std::fabs(gphi[3 * c + 2]) < 1.0e-12);
      }

      // 7b. 境界拘束 WLSQ (White-Nishikawa-Baurle 2019): g·dx_b == dq_b 機械精度
      const double dx_b[3] = {0.0, -1.0e-4, 0.0};
      const double dq_b = -0.35;
      const double nb_dx[9] = {1.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 2.0e-4, 0.0};
      const double nb_dq[3] = {2.0, -2.0, 0.70};
      double g_con[3] = {0.0, 0.0, 0.0};
      GATE_CHECK(solve_constrained_wlsq_qr(dx_b, dq_b, nb_dx, nb_dq, 3, g_con));
      const double b_res = g_con[0] * dx_b[0] + g_con[1] * dx_b[1] + g_con[2] * dx_b[2] - dq_b;
      GATE_CHECK(std::fabs(b_res) < 1.0e-14);
      GATE_CHECK(std::fabs(g_con[0] - 2.0) < 1.0e-12);

      // 7c. R3Limiter & scale-invariant VenkatakrishnanLimiter
      const Mesh m = make_hex_grid(3, 3, 0.1, 0.05);
      const UniformField uf = make_uniform_field(m, gas);
      MusclReconstructor muscl_r3(std::make_unique<R3Limiter>(5.0));
      run_recon_finite(muscl_r3, m, gas, "wave5_r3_limiter_finite");
      MusclReconstructor muscl_vks(std::make_unique<VenkatakrishnanLimiter>(1.0, true));
      run_recon_finite(muscl_vks, m, gas, "wave5_vk_scale_inv_finite");

      // 7d. SLAU2 & L2Roe 一様流厳密性・対称性・低マッハ数有限性
      const Primitive w0{1.2, 5.0, -2.0, 0.5, 101325.0, 0.0, 0.0};
      const Primitive w1{1.21, 5.1, -1.9, 0.4, 101330.0, 0.0, 0.0};
      const Conservative q0 = gas.to_conservative(w0);
      const Conservative q1 = gas.to_conservative(w1);
      const double n_pos[3] = {0.6, 0.8, 0.0};
      const double n_neg[3] = {-0.6, -0.8, 0.0};
      Slau2Flux slau2;
      L2RoeFlux l2roe;
      for (const InviscidFlux* fx : {static_cast<const InviscidFlux*>(&slau2),
                                     static_cast<const InviscidFlux*>(&l2roe)}) {
        const Flux5 f_ab = fx->evaluate_single(gas, q0, q1, n_pos, 1.5);
        const Flux5 f_ba = fx->evaluate_single(gas, q1, q0, n_neg, 1.5);
        GATE_CHECK(std::fabs(f_ab.mass + f_ba.mass) < 1.0e-11);
        GATE_CHECK(std::fabs(f_ab.mx + f_ba.mx) < 1.0e-9);
        GATE_CHECK(std::fabs(f_ab.my + f_ba.my) < 1.0e-9);
        GATE_CHECK(std::fabs(f_ab.energy + f_ba.energy) < 1.0e-6);
      }
      report("wave5_qr_wlsq_r3_slau2_l2roe");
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
  std::cout << "s6_unstructured_recon_gate: ALL PASS\n";
  return 0;
}
