// ============================================================================
// ① 役割 (Role):
//    Stage 9 (S9B) 保存型 Mixed-Out Mixing-Plane 検証ゲート:
//    1. 1D Mixed-Out 解析解の一様旋回流恒等性および非一様後流での質量・運動量・
//       全エンタルピ厳密保存＋エントロピー増加検証
//    2. 2 領域連成環状ダクト（Zone1 静止系 <-> Mixing-Plane <-> Zone2 回転 MRF 系、
//       SA-neg、回転周期境界 Δθ=15°）と単一静止領域解の一致・界面保存則検証
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - main(): 2 検証テストを順次実行し全件 PASS で 0 を返す
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9B)
// ============================================================================
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/rotating_frame.hpp"
#include "rans/core/state.hpp"
#include "rans/coupling/mixing_plane.hpp"
#include "rans/mesh/periodic_pairing.hpp"
#include "rans/mesh/unstructured_builder.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/turb_field.hpp"

#ifdef RANS_ENABLE_CUDA
#include "rans/cuda/cuda_coupled_nk.hpp"
#include "rans/cuda/cuda_line_sgs.hpp"
#include "rans/cuda/cuda_residual.hpp"
#include "rans/cuda/cuda_turb_transport.hpp"
#include "rans/cuda/device_mesh.hpp"
#endif

#define MP_CHECK(cond)                                                     \
  do {                                                                     \
    if (!(cond)) {                                                         \
      std::cerr << "FAIL at " << __FILE__ << ":" << __LINE__ << ": " #cond \
                << "\n";                                                   \
      std::exit(1);                                                        \
    }                                                                      \
  } while (0)

namespace {

using namespace rans;

constexpr double kPi = 3.14159265358979323846;

Mesh make_annular_duct(int nr, int nt, int nz,
                       double r_in, double r_out, double dtheta_rad,
                       double z0, double z1,
                       const std::string& in_name = "inlet",
                       const std::string& out_name = "outlet") {
  UnstructuredMeshBuilder b("annular_duct");
  auto nid = [&](int ir, int it, int iz) -> long long {
    return static_cast<long long>(ir) +
           static_cast<long long>(nr + 1) *
               (static_cast<long long>(it) + static_cast<long long>(nt + 1) * iz);
  };
  for (int iz = 0; iz <= nz; ++iz) {
    const double z = z0 + (z1 - z0) * (double(iz) / nz);
    for (int it = 0; it <= nt; ++it) {
      const double th = dtheta_rad * (double(it) / nt);
      const double c = std::cos(th), s = std::sin(th);
      for (int ir = 0; ir <= nr; ++ir) {
        const double r = r_in + (r_out - r_in) * (double(ir) / nr);
        b.add_node(r * c, r * s, z);
      }
    }
  }
  for (int iz = 0; iz < nz; ++iz) {
    for (int it = 0; it < nt; ++it) {
      for (int ir = 0; ir < nr; ++ir) {
        const long long hex[8] = {
            nid(ir, it, iz),             nid(ir + 1, it, iz),
            nid(ir + 1, it + 1, iz),     nid(ir, it + 1, iz),
            nid(ir, it, iz + 1),         nid(ir + 1, it, iz + 1),
            nid(ir + 1, it + 1, iz + 1), nid(ir, it + 1, iz + 1),
        };
        b.add_cell(CellKind::Hex, hex);
        if (ir == 0) {
          const long long f[4] = {nid(0, it, iz), nid(0, it + 1, iz),
                                  nid(0, it + 1, iz + 1), nid(0, it, iz + 1)};
          b.add_patch_face("hub", f, 4);
        }
        if (ir == nr - 1) {
          const long long f[4] = {nid(nr, it, iz), nid(nr, it + 1, iz),
                                  nid(nr, it + 1, iz + 1), nid(nr, it, iz + 1)};
          b.add_patch_face("shroud", f, 4);
        }
        if (it == 0) {
          const long long f[4] = {nid(ir, 0, iz), nid(ir + 1, 0, iz),
                                  nid(ir + 1, 0, iz + 1), nid(ir, 0, iz + 1)};
          b.add_patch_face("per_lo", f, 4);
        }
        if (it == nt - 1) {
          const long long f[4] = {nid(ir, nt, iz), nid(ir + 1, nt, iz),
                                  nid(ir + 1, nt, iz + 1), nid(ir, nt, iz + 1)};
          b.add_patch_face("per_hi", f, 4);
        }
        if (iz == 0) {
          const long long f[4] = {nid(ir, it, 0), nid(ir + 1, it, 0),
                                  nid(ir + 1, it + 1, 0), nid(ir, it + 1, 0)};
          b.add_patch_face(in_name, f, 4);
        }
        if (iz == nz - 1) {
          const long long f[4] = {nid(ir, it, nz), nid(ir + 1, it, nz),
                                  nid(ir + 1, it + 1, nz), nid(ir, it + 1, nz)};
          b.add_patch_face(out_name, f, 4);
        }
      }
    }
  }
  Mesh mesh = b.build();
  attach_periodic_rotation(mesh, "per_lo", "per_hi", {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, dtheta_rad);
  mesh.validate();
  return mesh;
}

// ============================================================================
// Test 1: Mixed-Out analytic identity & wake flux conservation + entropy rise
// ============================================================================
void test_mixed_out_conservation() {
  const IdealGas gas(1.4, 287.058, 0.72);
  const double dth = 15.0 * (kPi / 180.0);
  const Mesh mesh = make_annular_duct(4, 12, 2, 0.3, 0.5, dth, 0.0, 0.1);
  MixingPlaneConfig cfg;
  cfg.n_bands = 4;

  // 1a: Uniform axisymmetric swirling flow -> exact recovery
  const double p0 = 120000.0, T0 = 310.0, ua0 = 95.0, ur0 = 4.0, uth0 = -45.0;
  const double rho0 = p0 / (gas.R() * T0);
  const double a0 = std::sqrt(gas.gamma() * gas.R() * T0);
  StateField st(static_cast<std::size_t>(mesh.n_cells));
  TurbField tb;
  tb.resize(static_cast<std::size_t>(mesh.n_cells), 1);
  std::fill(tb.scalar(0).begin(), tb.scalar(0).end(), 2.5e-4);

  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double th = std::atan2(mesh.cell_centroid[3 * idx + 1], mesh.cell_centroid[3 * idx + 0]);
    const double ux = ur0 * std::cos(th) - uth0 * std::sin(th);
    const double uy = ur0 * std::sin(th) + uth0 * std::cos(th);
    st[idx] = gas.to_conservative(Primitive{rho0, ux, uy, ua0, p0, T0, a0});
  }
  const auto bands = MixingPlaneCoupler::compute_bands(mesh, "outlet", gas, st, &tb, true, cfg);
  MP_CHECK(bands.size() == 4);
  for (const MixedOutBand& b : bands) {
    MP_CHECK(b.used_mixed_out);
    MP_CHECK(std::fabs(b.p - p0) / p0 < 1e-13);
    MP_CHECK(std::fabs(b.T - T0) / T0 < 1e-13);
    MP_CHECK(std::fabs(b.u_axial - ua0) / ua0 < 1e-13);
    MP_CHECK(std::fabs(b.u_radial - ur0) < 1e-12);
    MP_CHECK(std::fabs(b.u_theta - uth0) < 1e-12);
    MP_CHECK(std::fabs(b.turb0 - 2.5e-4) < 1e-16);
  }

  // 1b: Azimuthally non-uniform wake -> exact conservation of mdot, F_ax, F_th, H_dot
  //     and non-negative mixing loss (pt_mixed <= pt_mass_avg)
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t idx = static_cast<std::size_t>(c);
    const double th = std::atan2(mesh.cell_centroid[3 * idx + 1], mesh.cell_centroid[3 * idx + 0]);
    const double wake = 1.0 - 0.25 * std::sin(kPi * th / dth);
    const double ua = ua0 * wake;
    const double uth = uth0 * (0.9 + 0.2 * std::cos(2.0 * kPi * th / dth));
    const double ux = -uth * std::sin(th);
    const double uy = uth * std::cos(th);
    const double p = p0 + 800.0 * std::cos(2.0 * kPi * th / dth);
    const double T = T0;
    const double rho = p / (gas.R() * T);
    const double a = std::sqrt(gas.gamma() * gas.R() * T);
    st[idx] = gas.to_conservative(Primitive{rho, ux, uy, ua, p, T, a});
  }
  const auto wake_bands = MixingPlaneCoupler::compute_bands(mesh, "outlet", gas, st, &tb, true, cfg);
  // Sum conserved fluxes directly on outlet patch vs sum over mixed-out bands
  double m_raw = 0.0, fax_raw = 0.0, fth_raw = 0.0, h_raw = 0.0, pt_mass_raw = 0.0;
  const BoundaryPatch* outp = mesh.find_patch("outlet");
  const double gam = gas.gamma(), cp = gas.cp();
  for (long long fi : outp->face_ids) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
    const Primitive q = gas.to_primitive(st[static_cast<std::size_t>(f.owner)], f.owner);
    const double th = std::atan2(f.centroid[1], f.centroid[0]);
    const double uth = -q.u * std::sin(th) + q.v * std::cos(th);
    const double dm = q.rho * q.w * f.area;
    const double q2 = q.u * q.u + q.v * q.v + q.w * q.w;
    const double pt = q.p * std::pow(1.0 + 0.5 * (gam - 1.0) * q2 / (q.a * q.a), gam / (gam - 1.0));
    m_raw += dm;
    fax_raw += dm * q.w + q.p * f.area;
    fth_raw += dm * uth;
    h_raw += dm * (cp * q.T + 0.5 * q2);
    pt_mass_raw += dm * pt;
  }
  double m_mix = 0.0, fax_mix = 0.0, fth_mix = 0.0, h_mix = 0.0, pt_mix = 0.0;
  for (const MixedOutBand& b : wake_bands) {
    MP_CHECK(b.used_mixed_out);
    const double dm = b.rho * b.u_axial * b.area;
    const double q2 = b.u_axial * b.u_axial + b.u_radial * b.u_radial + b.u_theta * b.u_theta;
    m_mix += dm;
    fax_mix += dm * b.u_axial + b.p * b.area;
    fth_mix += dm * b.u_theta;
    h_mix += dm * (cp * b.T + 0.5 * q2);
    pt_mix += dm * b.pt;
  }
  const double em = std::fabs(m_mix - m_raw) / m_raw;
  const double efax = std::fabs(fax_mix - fax_raw) / fax_raw;
  const double efth = std::fabs(fth_mix - fth_raw) / std::fabs(fth_raw);
  const double eh = std::fabs(h_mix - h_raw) / h_raw;
  const double pt_loss = (pt_mass_raw - pt_mix) / pt_mass_raw;
  std::cout << "[T1] Mixed-out wake conservation: dm=" << em << " dFax=" << efax
            << " dFth=" << efth << " dH=" << eh << " pt_mix_loss=" << pt_loss << "\n";
  MP_CHECK(em < 1e-13);
  MP_CHECK(efax < 1e-13);
  MP_CHECK(efth < 1e-13);
  MP_CHECK(eh < 1e-13);
  MP_CHECK(pt_loss > 0.0);
}

// ============================================================================
// Test 2: 2-Zone Stationary + Rotating MRF Annular Duct with Mixing Plane
//         vs Single-Zone Reference Duct (GPU Coupled SA-neg)
// ============================================================================
void test_two_zone_mixing_plane_gpu() {
#ifdef RANS_ENABLE_CUDA
  const IdealGas gas(1.4, 287.058, 0.72);
  const int nr = 8, nt = 4, nz_half = 6;
  const double r_in = 0.3, r_out = 0.45, dth = 15.0 * (kPi / 180.0);
  const double p_in = 120000.0, T_in = 310.0, uz_in = 80.0, p_out = 116000.0;
  const double rho_in = p_in / (gas.R() * T_in);
  const double a_in = std::sqrt(gas.gamma() * gas.R() * T_in);
  const double mu_in = 1.716e-5 * std::pow(T_in / 273.15, 1.5) * (273.15 + 110.4) / (T_in + 110.4);
  const double nu_in = mu_in / rho_in;
  const FreestreamState fs_in{p_in, T_in, 0.0, 0.0, uz_in};

  auto init_zone = [&](const Mesh& m, StateField& st, TurbField& tb) {
    st = make_uniform_field(
        m.n_cells, gas.to_conservative(Primitive{rho_in, 0.0, 0.0, uz_in, p_in, T_in, a_in}));
    tb.resize(static_cast<std::size_t>(m.n_cells), 1);
    std::fill(tb.scalar(0).begin(), tb.scalar(0).end(), 3.0 * nu_in);
  };

  // --- Reference single-zone stationary annular duct z in [0, 0.24] ---
  const Mesh m_ref = make_annular_duct(nr, nt, 2 * nz_half, r_in, r_out, dth, 0.0, 0.24);
  StateField st_ref;
  TurbField tb_ref;
  init_zone(m_ref, st_ref, tb_ref);
  WallDistance wd_ref({.wall_patch_names = {"hub", "shroud"}, .n_candidate_faces = 12});
  const WallDistanceField& wf_ref = wd_ref.compute(m_ref);
  std::vector<cuda::BoundaryPatchDesc> bcs_ref = {
      {"hub", cuda::BcKind::NoSlipAdiabatic, fs_in, p_out, T_in, 0.0, 0.0, 0.0},
      {"shroud", cuda::BcKind::NoSlipAdiabatic, fs_in, p_out, T_in, 0.0, 0.0, 0.0},
      {"inlet", cuda::BcKind::InflowTotal, fs_in, p_out, T_in, 0.0, 0.0, 0.0},
      {"outlet", cuda::BcKind::OutflowPressure, fs_in, p_out, T_in, 0.0, 0.0, 0.0},
  };
  std::vector<cuda::TurbPatchDesc> tbc_ref = {
      {"hub", cuda::TurbBcKind::WallZero, 0.0},
      {"shroud", cuda::TurbBcKind::WallZero, 0.0},
      {"inlet", cuda::TurbBcKind::InletFixed, 3.0 * nu_in},
  };
  cuda::DeviceMesh dm_ref = cuda::DeviceMesh::upload(m_ref, bcs_ref, true, &wf_ref, tbc_ref, {});
  cuda::ResidualConfig rcfg;
  rcfg.gamma = gas.gamma();
  rcfg.R = gas.R();
  rcfg.Pr = gas.Pr();
  rcfg.flux = cuda::FluxKind::Slau2;
  rcfg.first_order = false;
  rcfg.limiter = cuda::LimiterKind::None;
  rcfg.enable_viscous = true;
  rcfg.visc_kind = cuda::ViscosityKind::Sutherland;

  cuda::CudaResidualEvaluator eval_ref(dm_ref, rcfg);
  cuda::TurbTransportConfig tcfg;
  tcfg.model = cuda::TurbModelKind::Sa;
  tcfg.sa_neg = true;
  tcfg.gamma = gas.gamma();
  tcfg.R = gas.R();
  cuda::CudaTurbTransport gt_ref(dm_ref, tcfg);
  cuda::LineSgsConfig lcfg;
  lcfg.nsweeps = 2;
  cuda::CudaLineSgsPreconditioner pr_ref(dm_ref, gas.gamma(), gas.R(), lcfg);
  cuda::CoupledNkConfig nk;
  nk.max_steps = 80;
  nk.residual_tol = 1e-8;
  nk.cfl0 = 15.0;
  nk.cfl_max = 1e8;
  nk.gmres_restart = 40;
  nk.gmres_max_iter = 40;
  nk.gmres_tol = 2e-2;
  nk.precond_mode = cuda::CoupledPrecondKind::CoupledLineSgs;
  nk.allow_negative_turb0 = true;

  cuda::CudaCoupledNewtonKrylovSolver solv_ref(eval_ref, pr_ref, &gt_ref, nk);
  const auto rep_ref = solv_ref.solve(st_ref, &tb_ref);
  MP_CHECK(rep_ref.converged);

  MixingPlaneConfig mpcfg;
  mpcfg.n_bands = nr;
  mpcfg.relax = 0.7;
  const auto ref_out_bands = MixingPlaneCoupler::compute_bands(
      m_ref, "outlet", gas, st_ref, &tb_ref, true, mpcfg);
  double mdot_ref = 0.0;
  for (const auto& b : ref_out_bands) mdot_ref += b.mdot;

  // --- 2-Zone Coupled Duct: Zone 1 (stationary) + Zone 2 (MRF Omega_z = -250 rad/s,
  //     stationary walls in inertial frame => physically identical to stationary duct!) ---
  const Mesh m1 = make_annular_duct(nr, nt, nz_half, r_in, r_out, dth, 0.0, 0.12, "inlet", "mp_out");
  const Mesh m2 = make_annular_duct(nr, nt, nz_half, r_in, r_out, dth, 0.12, 0.24, "mp_in", "outlet");
  StateField st1, st2;
  TurbField tb1, tb2;
  init_zone(m1, st1, tb1);
  init_zone(m2, st2, tb2);

  WallDistance wd1({.wall_patch_names = {"hub", "shroud"}, .n_candidate_faces = 12});
  WallDistance wd2({.wall_patch_names = {"hub", "shroud"}, .n_candidate_faces = 12});
  const WallDistanceField& wf1 = wd1.compute(m1);
  const WallDistanceField& wf2 = wd2.compute(m2);

  const double p_mid = 0.5 * (p_in + p_out);
  std::vector<cuda::BoundaryPatchDesc> bcs1 = {
      {"hub", cuda::BcKind::NoSlipAdiabatic, fs_in, p_mid, T_in, 0.0, 0.0, 0.0},
      {"shroud", cuda::BcKind::NoSlipAdiabatic, fs_in, p_mid, T_in, 0.0, 0.0, 0.0},
      {"inlet", cuda::BcKind::InflowTotal, fs_in, p_mid, T_in, 0.0, 0.0, 0.0},
      {"mp_out", cuda::BcKind::OutflowPressure, fs_in, p_mid, T_in, 0.0, 0.0, 0.0},
  };
  std::vector<cuda::TurbPatchDesc> tbc1 = {
      {"hub", cuda::TurbBcKind::WallZero, 0.0},
      {"shroud", cuda::TurbBcKind::WallZero, 0.0},
      {"inlet", cuda::TurbBcKind::InletFixed, 3.0 * nu_in},
  };

  std::vector<cuda::BoundaryPatchDesc> bcs2;
  {
    cuda::BoundaryPatchDesc d{"hub", cuda::BcKind::NoSlipAdiabatic, fs_in, p_out, T_in, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = true;
    bcs2.push_back(d);
  }
  {
    cuda::BoundaryPatchDesc d{"shroud", cuda::BcKind::NoSlipAdiabatic, fs_in, p_out, T_in, 0.0, 0.0, 0.0};
    d.stationary_in_inertial = true;
    bcs2.push_back(d);
  }
  bcs2.push_back({"mp_in", cuda::BcKind::InflowTotal, fs_in, p_out, T_in, 0.0, 0.0, 0.0});
  bcs2.push_back({"outlet", cuda::BcKind::OutflowPressure, fs_in, p_out, T_in, 0.0, 0.0, 0.0});
  std::vector<cuda::TurbPatchDesc> tbc2 = {
      {"hub", cuda::TurbBcKind::WallZero, 0.0},
      {"shroud", cuda::TurbBcKind::WallZero, 0.0},
      {"mp_in", cuda::TurbBcKind::InletFixed, 3.0 * nu_in},
  };

  cuda::DeviceMesh dm1 = cuda::DeviceMesh::upload(m1, bcs1, true, &wf1, tbc1, {});
  cuda::DeviceMesh dm2 = cuda::DeviceMesh::upload(m2, bcs2, true, &wf2, tbc2, {});

  const RotatingFrame mrf2{{0.0, 0.0, -250.0}, {0.0, 0.0, 0.0}};
  cuda::ResidualConfig rcfg2 = rcfg;
  rcfg2.mrf = mrf2;
  cuda::TurbTransportConfig tcfg2 = tcfg;
  tcfg2.mrf = mrf2;

  cuda::CudaResidualEvaluator eval1(dm1, rcfg), eval2(dm2, rcfg2);
  cuda::CudaTurbTransport gt1(dm1, tcfg), gt2(dm2, tcfg2);
  cuda::CudaLineSgsPreconditioner pr1(dm1, gas.gamma(), gas.R(), lcfg);
  cuda::CudaLineSgsPreconditioner pr2(dm2, gas.gamma(), gas.R(), lcfg);

  cuda::CoupledNkConfig nk_sub = nk;
  nk_sub.max_steps = 12;
  nk_sub.residual_tol = 1e-8;
  nk_sub.cfl0 = 20.0;

  cuda::CudaCoupledNewtonKrylovSolver solv1(eval1, pr1, &gt1, nk_sub);
  cuda::CudaCoupledNewtonKrylovSolver solv2(eval2, pr2, &gt2, nk_sub);

  const auto slice_out1 = dm1.h_patch_slices.at("mp_out");
  const auto slice_in2 = dm2.h_patch_slices.at("mp_in");

  std::vector<double> mp_p, mp_T, mp_u, mp_v, mp_w, mp_t0, mp_t1, mp_pback;
  MixingPlaneMetrics last_m{};
  for (int outer = 0; outer < 20; ++outer) {
    solv1.solve(st1, &tb1);
    solv2.solve(st2, &tb2);

    const auto up_bands = MixingPlaneCoupler::compute_bands(
        m1, "mp_out", gas, st1, &tb1, true, mpcfg);
    const auto dn_bands = MixingPlaneCoupler::compute_bands(
        m2, "mp_in", gas, st2, &tb2, false, mpcfg);
    last_m = MixingPlaneCoupler::compute_metrics(up_bands, dn_bands, gas);

    MixingPlaneCoupler::evaluate_downstream_inlet_bc(
        m2, "mp_in", up_bands, mpcfg, mp_p, mp_T, mp_u, mp_v, mp_w, mp_t0, mp_t1);
    MixingPlaneCoupler::evaluate_upstream_outlet_bc(
        m1, "mp_out", dn_bands, mpcfg, mp_pback);

    dm2.update_boundary_face_values(slice_in2.offset, slice_in2.count,
                                    mp_p.data(), mp_T.data(),
                                    mp_u.data(), mp_v.data(), mp_w.data(),
                                    mp_t0.data(), nullptr);
    dm1.update_boundary_face_values(slice_out1.offset, slice_out1.count,
                                    mp_pback.data(), nullptr,
                                    nullptr, nullptr, nullptr, nullptr, nullptr);
    if (outer >= 4 && last_m.mdot_rel_diff < 1e-5) break;
  }

  const double pt_rel = std::fabs(last_m.pt_up - last_m.pt_dn) / last_m.pt_up;
  const double Tt_rel = std::fabs(last_m.Tt_up - last_m.Tt_dn) / last_m.Tt_up;
  const double ref_rel = std::fabs(last_m.mdot_dn - mdot_ref) / mdot_ref;
  std::cout << "[T2] 2-Zone Stator+Rotor Mixing-Plane: mdot_up=" << last_m.mdot_up
            << " mdot_dn=" << last_m.mdot_dn << " rel_diff=" << last_m.mdot_rel_diff
            << " pt_rel=" << pt_rel << " Tt_rel=" << Tt_rel
            << " vs_1zone_ref=" << ref_rel << "\n";
  MP_CHECK(last_m.mdot_rel_diff < 1e-4);
  MP_CHECK(pt_rel < 1e-4);
  MP_CHECK(Tt_rel < 1e-4);
  MP_CHECK(ref_rel < 5e-3);
#endif
}

}  // namespace

int main() {
  test_mixed_out_conservation();
  test_two_zone_mixing_plane_gpu();
  std::cout << "mixing_plane_verification: ALL PASS\n";
  return 0;
}
