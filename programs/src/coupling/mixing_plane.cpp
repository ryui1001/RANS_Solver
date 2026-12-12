// ============================================================================
// ① 役割 (Role):
//    保存型 Mixed-Out Mixing-Plane インタフェースの実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - MixingPlaneCoupler::compute_bands()
//    - MixingPlaneCoupler::interpolate_band()
//    - MixingPlaneCoupler::evaluate_downstream_inlet_bc()
//    - MixingPlaneCoupler::evaluate_upstream_outlet_bc()
//    - MixingPlaneCoupler::compute_metrics()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9B)
// ============================================================================
#include "rans/coupling/mixing_plane.hpp"

#include <algorithm>
#include <cmath>

namespace rans {
namespace {

struct AxisFrame {
  double o[3];
  double a[3];

  static AxisFrame from(const MixingPlaneConfig& cfg) {
    AxisFrame f{};
    for (int k = 0; k < 3; ++k) f.o[k] = cfg.origin[k];
    const double n = std::sqrt(cfg.axis[0] * cfg.axis[0] + cfg.axis[1] * cfg.axis[1] +
                               cfg.axis[2] * cfg.axis[2]);
    if (!(n > 1e-15)) {
      throw SolverError(ErrCode::InvalidParameter, "MixingPlaneConfig::axis must be non-zero");
    }
    for (int k = 0; k < 3; ++k) f.a[k] = cfg.axis[k] / n;
    return f;
  }

  void local_basis(const double x[3], double& r_out, double er[3], double eth[3]) const {
    const double dx = x[0] - o[0];
    const double dy = x[1] - o[1];
    const double dz = x[2] - o[2];
    const double za = dx * a[0] + dy * a[1] + dz * a[2];
    const double rx = dx - za * a[0];
    const double ry = dy - za * a[1];
    const double rz = dz - za * a[2];
    r_out = std::sqrt(rx * rx + ry * ry + rz * rz);
    if (r_out > 1e-15) {
      er[0] = rx / r_out;
      er[1] = ry / r_out;
      er[2] = rz / r_out;
    } else {
      // Degenerate on-axis point: pick arbitrary orthogonal vector
      if (std::fabs(a[0]) < 0.9) {
        er[0] = 1.0 - a[0] * a[0];
        er[1] = -a[0] * a[1];
        er[2] = -a[0] * a[2];
      } else {
        er[0] = -a[1] * a[0];
        er[1] = 1.0 - a[1] * a[1];
        er[2] = -a[1] * a[2];
      }
      const double en = std::sqrt(er[0] * er[0] + er[1] * er[1] + er[2] * er[2]);
      er[0] /= en; er[1] /= en; er[2] /= en;
    }
    // eth = a x er
    eth[0] = a[1] * er[2] - a[2] * er[1];
    eth[1] = a[2] * er[0] - a[0] * er[2];
    eth[2] = a[0] * er[1] - a[1] * er[0];
  }
};

}  // namespace

std::vector<MixedOutBand> MixingPlaneCoupler::compute_bands(
    const Mesh& mesh, const std::string& patch_name, const IdealGas& gas,
    const StateField& states, const TurbField* turb, bool is_outlet_patch,
    const MixingPlaneConfig& cfg) {
  const BoundaryPatch* patch = mesh.find_patch(patch_name);
  if (!patch || patch->face_ids.empty()) {
    throw SolverError(ErrCode::InvalidBc, "mixing plane patch not found or empty: " + patch_name);
  }
  const AxisFrame af = AxisFrame::from(cfg);
  const int nb = std::max(1, cfg.n_bands);
  const double flow_sign = is_outlet_patch ? 1.0 : -1.0;

  // Determine radial extent and dominant axial flow direction sigma in {+1, -1}
  double r_min = 1e30, r_max = -1e30;
  double n_dot_a_sum = 0.0;
  std::vector<double> face_r(patch->face_ids.size(), 0.0);
  for (std::size_t i = 0; i < patch->face_ids.size(); ++i) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(patch->face_ids[i])];
    double er[3], eth[3];
    af.local_basis(f.centroid, face_r[i], er, eth);
    r_min = std::min(r_min, face_r[i]);
    r_max = std::max(r_max, face_r[i]);
    n_dot_a_sum += flow_sign * (f.normal[0] * af.a[0] + f.normal[1] * af.a[1] +
                                f.normal[2] * af.a[2]) * f.area;
  }
  const double axial_sign = (n_dot_a_sum >= 0.0) ? 1.0 : -1.0;
  const double dr = (r_max - r_min) / static_cast<double>(nb);

  struct BandAcc {
    double area = 0.0;
    double r_area = 0.0;
    double mdot = 0.0;
    double F_ax = 0.0;
    double F_rad = 0.0;
    double F_th = 0.0;
    double H_dot = 0.0;
    double p_area = 0.0;
    double T_area = 0.0;
    double rho_area = 0.0;
    double ua_area = 0.0;
    double ur_area = 0.0;
    double uth_area = 0.0;
    double a_area = 0.0;
    double t0_mass = 0.0, t1_mass = 0.0;
    double t0_area = 0.0, t1_area = 0.0;
    int count = 0;
  };
  std::vector<BandAcc> acc(static_cast<std::size_t>(nb));

  const double gam = gas.gamma();
  const double Rgas = gas.R();
  const double cp = gas.cp();
  const int nt = (turb != nullptr) ? static_cast<int>(turb->n_scalars()) : 0;

  for (std::size_t i = 0; i < patch->face_ids.size(); ++i) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(patch->face_ids[i])];
    const std::size_t own = static_cast<std::size_t>(f.owner);
    const Primitive q = gas.to_primitive(states[own], f.owner);
    double r_f = 0.0, er[3], eth[3];
    af.local_basis(f.centroid, r_f, er, eth);

    int bi = 0;
    if (dr > 1e-15) {
      bi = static_cast<int>(std::floor((r_f - r_min) / dr));
      bi = std::clamp(bi, 0, nb - 1);
    }
    BandAcc& b = acc[static_cast<std::size_t>(bi)];
    const double A = f.area;
    const double nf_a = flow_sign * (f.normal[0] * af.a[0] + f.normal[1] * af.a[1] +
                                     f.normal[2] * af.a[2]);
    const double u_n = flow_sign * (q.u * f.normal[0] + q.v * f.normal[1] + q.w * f.normal[2]);
    const double u_ax = q.u * af.a[0] + q.v * af.a[1] + q.w * af.a[2];
    const double u_rad = q.u * er[0] + q.v * er[1] + q.w * er[2];
    const double u_th = q.u * eth[0] + q.v * eth[1] + q.w * eth[2];
    const double dm = q.rho * u_n * A;
    const double ht = cp * q.T + 0.5 * (q.u * q.u + q.v * q.v + q.w * q.w);

    b.area += A;
    b.r_area += r_f * A;
    b.mdot += dm;
    b.F_ax += dm * (axial_sign * u_ax) + q.p * (axial_sign * nf_a) * A;
    b.F_rad += dm * u_rad;
    b.F_th += dm * u_th;
    b.H_dot += dm * ht;
    b.p_area += q.p * A;
    b.T_area += q.T * A;
    b.rho_area += q.rho * A;
    b.ua_area += u_ax * A;
    b.ur_area += u_rad * A;
    b.uth_area += u_th * A;
    b.a_area += q.a * A;
    if (nt >= 1) {
      const double t0 = turb->scalar(0)[own];
      b.t0_mass += dm * t0;
      b.t0_area += t0 * A;
    }
    if (nt >= 2) {
      const double t1 = turb->scalar(1)[own];
      b.t1_mass += dm * t1;
      b.t1_area += t1 * A;
    }
    ++b.count;
  }

  std::vector<MixedOutBand> bands;
  bands.reserve(static_cast<std::size_t>(nb));
  for (int bi = 0; bi < nb; ++bi) {
    const BandAcc& b = acc[static_cast<std::size_t>(bi)];
    if (b.count == 0 || !(b.area > 0.0)) continue;

    MixedOutBand out;
    out.r = b.r_area / b.area;
    out.area = b.area;
    out.mdot = b.mdot;

    const double p_avg = b.p_area / b.area;
    const double T_avg = b.T_area / b.area;
    const double rho_avg = b.rho_area / b.area;
    const double ua_avg = b.ua_area / b.area;
    const double ur_avg = b.ur_area / b.area;
    const double uth_avg = b.uth_area / b.area;
    const double a_avg = std::max(b.a_area / b.area, 1e-12);
    const double Ma_avg = std::fabs(ua_avg) / a_avg;

    bool solved_mixed = false;
    if (b.mdot > 1e-15 && Ma_avg >= cfg.mach_limit) {
      const double u_r = b.F_rad / b.mdot;
      const double u_th = b.F_th / b.mdot;
      const double ht = b.H_dot / b.mdot;
      const double ht_eff = ht - 0.5 * (u_r * u_r + u_th * u_th);
      const double aq = (gam + 1.0) / (2.0 * gam);
      const double bq = b.F_ax / b.mdot;
      const double cq = ((gam - 1.0) / gam) * ht_eff;
      const double disc = bq * bq - 4.0 * aq * cq;
      if (disc > 0.0 && ht_eff > 0.0) {
        const double sd = std::sqrt(disc);
        const double u_thru = (Ma_avg < 1.0) ? ((bq - sd) / (2.0 * aq))
                                             : ((bq + sd) / (2.0 * aq));
        const double p_m = (b.F_ax - b.mdot * u_thru) / b.area;
        const double rho_m = (u_thru > 1e-12) ? (b.mdot / (b.area * u_thru)) : -1.0;
        const double T_m = (rho_m > 1e-12) ? (p_m / (rho_m * Rgas)) : -1.0;
        if (u_thru > 1e-6 && p_m > 1.0 && rho_m > 1e-9 && T_m > 10.0) {
          out.rho = rho_m;
          out.p = p_m;
          out.T = T_m;
          out.u_axial = axial_sign * u_thru;
          out.u_radial = u_r;
          out.u_theta = u_th;
          out.turb0 = b.t0_mass / b.mdot;
          out.turb1 = b.t1_mass / b.mdot;
          out.used_mixed_out = true;
          solved_mixed = true;
        }
      }
    }

    if (!solved_mixed) {
      // Safe fallback for low-Mach boundary-layer bands or reverse flow
      out.p = p_avg;
      out.T = T_avg;
      out.rho = rho_avg;
      if (b.mdot > 1e-15) {
        out.u_axial = ua_avg;
        out.u_radial = b.F_rad / b.mdot;
        out.u_theta = b.F_th / b.mdot;
        out.turb0 = b.t0_mass / b.mdot;
        out.turb1 = b.t1_mass / b.mdot;
      } else {
        out.u_axial = ua_avg;
        out.u_radial = ur_avg;
        out.u_theta = uth_avg;
        out.turb0 = b.t0_area / b.area;
        out.turb1 = b.t1_area / b.area;
      }
      out.used_mixed_out = false;
    }

    const double q2 = out.u_axial * out.u_axial + out.u_radial * out.u_radial +
                      out.u_theta * out.u_theta;
    const double a2 = gam * Rgas * out.T;
    const double fac = 1.0 + 0.5 * (gam - 1.0) * (q2 / std::max(a2, 1e-12));
    out.Tt = out.T * fac;
    out.pt = out.p * std::pow(fac, gam / (gam - 1.0));
    bands.push_back(out);
  }
  return bands;
}

MixedOutBand MixingPlaneCoupler::interpolate_band(const std::vector<MixedOutBand>& bands,
                                                  double r) {
  if (bands.empty()) {
    throw SolverError(ErrCode::InvalidParameter, "interpolate_band: empty band list");
  }
  if (bands.size() == 1 || r <= bands.front().r) return bands.front();
  if (r >= bands.back().r) return bands.back();

  auto it = std::lower_bound(bands.begin(), bands.end(), r,
                             [](const MixedOutBand& b, double val) { return b.r < val; });
  const std::size_t i1 = static_cast<std::size_t>(it - bands.begin());
  const std::size_t i0 = (i1 > 0) ? (i1 - 1) : 0;
  const MixedOutBand& b0 = bands[i0];
  const MixedOutBand& b1 = bands[i1];
  const double denom = b1.r - b0.r;
  const double t = (denom > 1e-15) ? std::clamp((r - b0.r) / denom, 0.0, 1.0) : 0.0;

  auto lerp = [t](double v0, double v1) { return v0 + t * (v1 - v0); };
  MixedOutBand out;
  out.r = r;
  out.rho = lerp(b0.rho, b1.rho);
  out.p = lerp(b0.p, b1.p);
  out.T = lerp(b0.T, b1.T);
  out.u_axial = lerp(b0.u_axial, b1.u_axial);
  out.u_radial = lerp(b0.u_radial, b1.u_radial);
  out.u_theta = lerp(b0.u_theta, b1.u_theta);
  out.pt = lerp(b0.pt, b1.pt);
  out.Tt = lerp(b0.Tt, b1.Tt);
  out.turb0 = lerp(b0.turb0, b1.turb0);
  out.turb1 = lerp(b0.turb1, b1.turb1);
  out.used_mixed_out = b0.used_mixed_out && b1.used_mixed_out;
  return out;
}

void MixingPlaneCoupler::evaluate_downstream_inlet_bc(
    const Mesh& dn_mesh, const std::string& dn_patch,
    const std::vector<MixedOutBand>& up_bands, const MixingPlaneConfig& cfg,
    std::vector<double>& p_out, std::vector<double>& T_out,
    std::vector<double>& u_out, std::vector<double>& v_out, std::vector<double>& w_out,
    std::vector<double>& turb0_out, std::vector<double>& turb1_out) {
  const BoundaryPatch* patch = dn_mesh.find_patch(dn_patch);
  if (!patch) {
    throw SolverError(ErrCode::InvalidBc, "downstream mixing plane patch not found: " + dn_patch);
  }
  const AxisFrame af = AxisFrame::from(cfg);
  const std::size_t n = patch->face_ids.size();
  const bool has_prev = (p_out.size() == n);
  const double alpha = std::clamp(cfg.relax, 1e-3, 1.0);
  if (!has_prev) {
    p_out.resize(n);
    T_out.resize(n);
    u_out.resize(n);
    v_out.resize(n);
    w_out.resize(n);
    turb0_out.resize(n);
    turb1_out.resize(n);
  }

  for (std::size_t i = 0; i < n; ++i) {
    const FaceGeom& f = dn_mesh.faces[static_cast<std::size_t>(patch->face_ids[i])];
    double r_f = 0.0, er[3], eth[3];
    af.local_basis(f.centroid, r_f, er, eth);
    const MixedOutBand b = interpolate_band(up_bands, r_f);

    // Ensure positive inward normal component for InflowTotal stability (cos_theta >= 0.05)
    double ux = b.u_axial * af.a[0] + b.u_radial * er[0] + b.u_theta * eth[0];
    double uy = b.u_axial * af.a[1] + b.u_radial * er[1] + b.u_theta * eth[1];
    double uz = b.u_axial * af.a[2] + b.u_radial * er[2] + b.u_theta * eth[2];
    const double qmag = std::sqrt(ux * ux + uy * uy + uz * uz);
    const double u_inward = -(ux * f.normal[0] + uy * f.normal[1] + uz * f.normal[2]);
    if (qmag < 1e-6 || u_inward < 0.05 * qmag) {
      const double min_in = std::max(1.0, 0.1 * qmag);
      const double add = min_in - u_inward;
      ux -= add * f.normal[0];
      uy -= add * f.normal[1];
      uz -= add * f.normal[2];
    }

    if (has_prev && alpha < 1.0) {
      p_out[i] = (1.0 - alpha) * p_out[i] + alpha * b.p;
      T_out[i] = (1.0 - alpha) * T_out[i] + alpha * b.T;
      u_out[i] = (1.0 - alpha) * u_out[i] + alpha * ux;
      v_out[i] = (1.0 - alpha) * v_out[i] + alpha * uy;
      w_out[i] = (1.0 - alpha) * w_out[i] + alpha * uz;
      turb0_out[i] = (1.0 - alpha) * turb0_out[i] + alpha * b.turb0;
      turb1_out[i] = (1.0 - alpha) * turb1_out[i] + alpha * b.turb1;
    } else {
      p_out[i] = b.p;
      T_out[i] = b.T;
      u_out[i] = ux;
      v_out[i] = uy;
      w_out[i] = uz;
      turb0_out[i] = b.turb0;
      turb1_out[i] = b.turb1;
    }
  }
}

void MixingPlaneCoupler::evaluate_upstream_outlet_bc(
    const Mesh& up_mesh, const std::string& up_patch,
    const std::vector<MixedOutBand>& dn_bands, const MixingPlaneConfig& cfg,
    std::vector<double>& p_back_out) {
  const BoundaryPatch* patch = up_mesh.find_patch(up_patch);
  if (!patch) {
    throw SolverError(ErrCode::InvalidBc, "upstream mixing plane patch not found: " + up_patch);
  }
  const AxisFrame af = AxisFrame::from(cfg);
  const std::size_t n = patch->face_ids.size();
  const bool has_prev = (p_back_out.size() == n);
  const double alpha = std::clamp(cfg.relax, 1e-3, 1.0);
  if (!has_prev) p_back_out.resize(n);

  for (std::size_t i = 0; i < n; ++i) {
    const FaceGeom& f = up_mesh.faces[static_cast<std::size_t>(patch->face_ids[i])];
    double r_f = 0.0, er[3], eth[3];
    af.local_basis(f.centroid, r_f, er, eth);
    const MixedOutBand b = interpolate_band(dn_bands, r_f);
    if (has_prev && alpha < 1.0) {
      p_back_out[i] = (1.0 - alpha) * p_back_out[i] + alpha * b.p;
    } else {
      p_back_out[i] = b.p;
    }
  }
}

MixingPlaneMetrics MixingPlaneCoupler::compute_metrics(
    const std::vector<MixedOutBand>& up_bands,
    const std::vector<MixedOutBand>& dn_bands,
    const IdealGas& gas) {
  MixingPlaneMetrics m;
  const double cp = gas.cp();
  auto sum_side = [&](const std::vector<MixedOutBand>& bands, double& mdot, double& pt_avg,
                      double& Tt_avg, double& p_avg, double& F_th, double& ht_avg) {
    double A_sum = 0.0, pt_f = 0.0, Tt_f = 0.0, p_a = 0.0, ht_f = 0.0;
    mdot = 0.0;
    F_th = 0.0;
    for (const MixedOutBand& b : bands) {
      mdot += b.mdot;
      A_sum += b.area;
      p_a += b.p * b.area;
      pt_f += b.mdot * b.pt;
      Tt_f += b.mdot * b.Tt;
      F_th += b.mdot * b.u_theta;
      const double q2 = b.u_axial * b.u_axial + b.u_radial * b.u_radial + b.u_theta * b.u_theta;
      ht_f += b.mdot * (cp * b.T + 0.5 * q2);
    }
    p_avg = (A_sum > 0.0) ? (p_a / A_sum) : 0.0;
    if (std::fabs(mdot) > 1e-30) {
      pt_avg = pt_f / mdot;
      Tt_avg = Tt_f / mdot;
      ht_avg = ht_f / mdot;
    }
  };
  sum_side(up_bands, m.mdot_up, m.pt_up, m.Tt_up, m.p_up, m.F_theta_up, m.ht_up);
  sum_side(dn_bands, m.mdot_dn, m.pt_dn, m.Tt_dn, m.p_dn, m.F_theta_dn, m.ht_dn);
  m.mdot_rel_diff = std::fabs(m.mdot_up - m.mdot_dn) /
                    std::max({std::fabs(m.mdot_up), std::fabs(m.mdot_dn), 1e-30});
  return m;
}

}  // namespace rans
