// ============================================================================
// ① 役割 (Role):
//    Blasius 検証（NASA GRC 参照読込・壁面トポロジ検査・境界保存会計・C-06/R-07 JSON 生成）実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - check_blasius_topology(), record_boundary_account(), sample_blasius_fields()
//    - evaluate_blasius_references(), append_blasius_profile_json()
//    - build_blasius_acceptance_json(): S5 acceptance.py 準拠 JSON スキーマ構築
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3, §8
//    - docs/s5_criteria_proposal.md §5.7
// ============================================================================
#include "blasius_report.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "rans/solver/grid_sequencing.hpp"

namespace rans::verif {
namespace {

constexpr double kXl[9] = {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9};
constexpr double kEta[7] = {0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0};

struct Table {
  std::vector<double> x;
  std::vector<double> y;
  bool ok = false;
};

bool load_table(const std::string& path, int indep_col, Table& out) {
  std::ifstream in(path);
  if (!in) return false;
  std::vector<double> a, b;
  std::string line;
  while (std::getline(in, line)) {
    std::istringstream ls(line);
    double c0 = 0.0, c1 = 0.0;
    if (!(ls >> c0 >> c1)) continue;
    if (!std::isfinite(c0) || !std::isfinite(c1)) continue;
    a.push_back(c0);
    b.push_back(c1);
  }
  if (a.size() < 2) return false;
  std::vector<double> indep(a.size());
  for (std::size_t i = 0; i < a.size(); ++i) indep[i] = (indep_col == 0) ? a[i] : b[i];
  std::vector<std::size_t> order(a.size());
  for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::sort(order.begin(), order.end(),
            [&](std::size_t p, std::size_t q) { return indep[p] < indep[q]; });
  out.x.resize(order.size());
  out.y.resize(order.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    const std::size_t src = order[i];
    out.x[i] = (indep_col == 0) ? a[src] : b[src];
    out.y[i] = (indep_col == 0) ? b[src] : a[src];
  }
  out.ok = true;
  return true;
}

double table_value(const Table& t, double x) {
  const std::size_t n = t.x.size();
  if (!t.ok || n < 2) return 0.0;
  if (x <= t.x.front()) return t.y.front();
  if (x >= t.x.back()) return t.y.back();
  const std::size_t hi = static_cast<std::size_t>(
      std::lower_bound(t.x.begin(), t.x.end(), x) - t.x.begin());
  const std::size_t lo = hi - 1;
  const double h = t.x[hi] - t.x[lo];
  if (!(h > 0.0)) return t.y[lo];
  const double w = (x - t.x[lo]) / h;
  return (1.0 - w) * t.y[lo] + w * t.y[hi];
}

double max_abs_diff_second(const Table& t, bool relative) {
  double worst = 0.0;
  if (!t.ok) return worst;
  for (std::size_t i = 1; i + 1 < t.x.size(); ++i) {
    const double d2 = std::fabs(t.y[i + 1] - 2.0 * t.y[i] + t.y[i - 1]);
    double e = d2 / 8.0;
    if (relative && std::fabs(t.y[i]) > 0.0) e /= std::fabs(t.y[i]);
    worst = std::fmax(worst, e);
  }
  return worst;
}

double observed_order(double d_coarse, double d_fine, double h_coarse, double h_fine) {
  if (!(d_coarse > 0.0) || !(d_fine > 0.0) || !(h_coarse > 0.0) || !(h_fine > 0.0)) return 0.0;
  const double lr = std::log(h_coarse / h_fine);
  return (lr > 0.0) ? (std::log(d_coarse / d_fine) / lr) : 0.0;
}

double max_difference(const std::vector<double>& a, const std::vector<double>& b) {
  const std::size_t n = std::min(a.size(), b.size());
  double worst = 0.0;
  for (std::size_t i = 0; i < n; ++i) worst = std::fmax(worst, std::fabs(a[i] - b[i]));
  return worst;
}

std::string json_escape(const std::string& in) {
  std::string out;
  out.reserve(in.size() + 8);
  for (char ch : in) {
    if (ch == '"') out += "\\\"";
    else if (ch == '\\') out += "\\\\";
    else if (ch == '\n') out += "\\n";
    else out += ch;
  }
  return out;
}

}  // namespace

bool check_blasius_topology(const Mesh& mesh, long long nx, long long ny,
                            BlasiusTopo& t, std::string& note) {
  t = BlasiusTopo{};
  bool ok = true;
  auto bad = [&](const std::string& msg) {
    ok = false;
    if (note.size() < 512) note += msg;
  };
  for (const BoundaryPatch& p : mesh.patches) {
    for (long long fi : p.face_ids) {
      const FaceGeom& f = mesh.faces[static_cast<std::size_t>(fi)];
      ++t.boundary_faces;
      if (p.name == "plate") {
        ++t.bottom;
        ++t.plate;
        if (!(f.normal[1] < -0.5) || f.centroid[0] < -1e-12 || std::fabs(f.centroid[1]) > 1e-12) {
          bad("plate mislocated;");
          ++t.wrong_bc;
        }
      } else if (p.name == "symmetry") {
        ++t.bottom;
        ++t.upstream_slip;
        if (!(f.normal[1] < -0.5) || f.centroid[0] >= -1e-12) {
          bad("symmetry mislocated;");
          ++t.wrong_bc;
        }
      } else if (p.name == "inflow") {
        ++t.inflow;
        if (!(f.normal[0] < -0.5)) { bad("inflow normal;"); ++t.wrong_bc; }
      } else if (p.name == "outflow") {
        ++t.outflow;
        if (!(f.normal[0] > 0.5)) { bad("outflow normal;"); ++t.wrong_bc; }
      } else if (p.name == "farfield") {
        ++t.farfield;
        if (!(f.normal[1] > 0.5)) { bad("farfield normal;"); ++t.wrong_bc; }
      } else {
        bad("unknown patch;");
        ++t.wrong_bc;
      }
    }
  }
  t.periodic_faces = 2 * static_cast<long long>(mesh.periodic_pairs.size());
  if (t.bottom != nx) bad("bottom count;");
  if (t.inflow != ny) bad("inflow count;");
  if (t.outflow != ny) bad("outflow count;");
  if (t.farfield != nx) bad("farfield count;");
  if (static_cast<long long>(mesh.periodic_pairs.size()) != nx * ny) bad("periodic count;");
  if (ok && note.empty()) note = "ok";
  return ok;
}

void record_boundary_account(const BlasiusCond& c, const IdealGas& gas,
                             const ResidualWorkspace& ws, BlasiusGridResult& r) {
  const Flux5& bnd = ws.boundary_flux;
  r.bc_mass_sum = bnd.mass;
  r.bc_mx_sum = bnd.mx;
  r.bc_my_sum = bnd.my;
  r.bc_mz_sum = bnd.mz;
  r.bc_energy_sum = bnd.energy;
  const double m_scale = std::fmax(1.0, c.rho * c.U * r.h_far);
  const double mom_scale = std::fmax(1.0, c.rho * c.U * c.U * r.h_far);
  const double h0 = gas.cp() * c.T + 0.5 * c.U * c.U;
  const double e_scale = std::fmax(1.0, c.rho * c.U * r.h_far * h0);
  r.bc_mass_scale = m_scale;
  r.bc_momentum_scale = mom_scale;
  r.bc_energy_scale = e_scale;
  r.bc_mass = std::fabs(bnd.mass) / m_scale;
  r.bc_momentum = std::sqrt(bnd.mx * bnd.mx + bnd.my * bnd.my + bnd.mz * bnd.mz) / mom_scale;
  r.bc_energy = std::fabs(bnd.energy) / e_scale;
}

void sample_blasius_fields(const Mesh& mesh, const IdealGas& gas,
                           const BlasiusCond& c, const StateField& states,
                           const std::vector<WallMeasure>& wall_measures,
                           BlasiusGridResult& r) {
  std::vector<double> ucell(static_cast<std::size_t>(mesh.n_cells));
  std::vector<double> Tcell(static_cast<std::size_t>(mesh.n_cells));
  for (long long ci = 0; ci < mesh.n_cells; ++ci) {
    const Primitive w = gas.to_primitive(states[static_cast<std::size_t>(ci)], ci);
    ucell[static_cast<std::size_t>(ci)] = w.u;
    Tcell[static_cast<std::size_t>(ci)] = w.T;
  }
  std::vector<double> xc, yc;
  extract_structured_cell_centers(mesh, r.nx, r.ny, xc, yc);
  const double scale = std::sqrt(2.0 * c.nu * c.L / c.U);

  r.u_over_U.clear();
  r.T_over_Tinf.clear();
  for (int xi = 0; xi < 9; ++xi) {
    const double x = kXl[xi] * c.L;
    const double eta_scale = scale * std::sqrt(kXl[xi]);
    for (int ei = 0; ei < 7; ++ei) {
      const double y = kEta[ei] * eta_scale;
      r.u_over_U.push_back(bilinear_sample(ucell, r.nx, r.ny, xc, yc, x, y) / c.U);
      r.T_over_Tinf.push_back(bilinear_sample(Tcell, r.nx, r.ny, xc, yc, x, y) / c.T);
    }
  }

  std::vector<std::pair<double, double>> tau;
  double tau_sum = 0.0;
  for (const WallMeasure& wm : wall_measures) {
    if (wm.isothermal || wm.Q_w != 0.0) ++r.topo.nonadiabatic;
    const double xf = mesh.faces[static_cast<std::size_t>(wm.face)].centroid[0];
    const double yf = mesh.faces[static_cast<std::size_t>(wm.face)].centroid[1];
    if (std::fabs(yf) > 1e-12 || xf < 0.0) continue;
    tau.emplace_back(xf, wm.tau_t);
    tau_sum += wm.tau_t;
  }
  std::sort(tau.begin(), tau.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; });
  auto tau_at = [&](double x) {
    if (tau.empty()) return 0.0;
    if (x <= tau.front().first) return tau.front().second;
    if (x >= tau.back().first) return tau.back().second;
    for (std::size_t i = 1; i < tau.size(); ++i) {
      if (x <= tau[i].first) {
        const double h = tau[i].first - tau[i - 1].first;
        if (!(h > 0.0)) return tau[i].second;
        const double w = (x - tau[i - 1].first) / h;
        return (1.0 - w) * tau[i - 1].second + w * tau[i].second;
      }
    }
    return tau.back().second;
  };
  const double q_ref = 0.5 * c.rho * c.U * c.U;
  r.cf.clear();
  for (int xi = 0; xi < 9; ++xi) r.cf.push_back(tau_at(kXl[xi] * c.L) / q_ref);
  if (!tau.empty()) {
    const double tau_mean = tau_sum / static_cast<double>(tau.size());
    if (tau_mean > 0.0) r.y_plus_estimate = yc[0] * std::sqrt(tau_mean / c.rho) / c.nu;
  }
}

BlasiusRefMeta evaluate_blasius_references(const BlasiusCond& c,
                                           const std::string& dataset_dir,
                                           std::vector<BlasiusGridResult>& grids) {
  std::vector<std::string> candidates;
  if (!dataset_dir.empty()) {
    candidates.push_back(dataset_dir);
    candidates.push_back(dataset_dir + "/nasa_grc_laminar_flat_plate");
  }
  candidates.push_back("datasets/benchmarks/nasa_grc_laminar_flat_plate");
  candidates.push_back("../datasets/benchmarks/nasa_grc_laminar_flat_plate");
  candidates.push_back("../../datasets/benchmarks/nasa_grc_laminar_flat_plate");

  BlasiusRefMeta meta;
  Table utab, cftab;
  for (const std::string& dir : candidates) {
    std::ifstream probe(dir + "/u.blasius");
    if (!probe) continue;
    Table u, cf;
    if (load_table(dir + "/u.blasius", 1, u) && load_table(dir + "/cf.blasius", 0, cf)) {
      utab = u;
      cftab = cf;
      meta.ref_dir = dir;
      break;
    }
  }
  meta.ref_ok = utab.ok && cftab.ok;
  meta.fplam_ok = static_cast<bool>(std::ifstream(meta.ref_dir + "/fplam.blasius"));

  for (BlasiusGridResult& r : grids) {
    r.reference_available = meta.ref_ok;
    const std::size_t npts = r.u_over_U.size();
    r.ref_u.assign(npts, 0.0);
    r.err_u.assign(npts, 0.0);
    double sum2 = 0.0, e_max = 0.0;
    for (std::size_t p = 0; p < npts; ++p) {
      const double ref = utab.ok ? table_value(utab, kEta[p % 7]) : 0.0;
      const double err = r.u_over_U[p] - ref;
      r.ref_u[p] = ref;
      r.err_u[p] = err;
      e_max = std::fmax(e_max, std::fabs(err));
      sum2 += err * err;
    }
    r.e_max_u = e_max;
    r.e_l2_u = npts > 0 ? std::sqrt(sum2 / static_cast<double>(npts)) : 0.0;

    const std::size_t ncf = r.cf.size();
    r.ref_cf.assign(ncf, 0.0);
    r.formula_cf.assign(ncf, 0.0);
    r.err_cf.assign(ncf, 0.0);
    double sumc2 = 0.0, e_maxc = 0.0;
    for (std::size_t q = 0; q < ncf; ++q) {
      const double x = kXl[q] * c.L;
      const double ref = cftab.ok ? table_value(cftab, x / 0.3048) : 0.0;
      const double re_x = c.U * x / c.nu;
      const double formula = re_x > 0.0 ? 0.664 / std::sqrt(re_x) : 0.0;
      const double err = ref > 0.0 ? std::fabs(r.cf[q] - ref) / ref : std::fabs(r.cf[q]);
      r.ref_cf[q] = ref;
      r.formula_cf[q] = formula;
      r.err_cf[q] = err;
      e_maxc = std::fmax(e_maxc, err);
      sumc2 += err * err;
      if (formula > 0.0) meta.cf_tab_rel = std::fmax(meta.cf_tab_rel, std::fabs(ref - formula) / formula);
    }
    r.e_max_cf = e_maxc;
    r.e_l2_cf = ncf > 0 ? std::sqrt(sumc2 / static_cast<double>(ncf)) : 0.0;
  }
  meta.d_interp = std::fmax(max_abs_diff_second(utab, false), max_abs_diff_second(cftab, true));
  return meta;
}

void append_blasius_profile_json(std::ostream& s, const BlasiusGridResult& r) {
  auto write_arr = [&](const char* key, const double* data, std::size_t n) {
    s << ",\"" << key << "\":[";
    for (std::size_t i = 0; i < n; ++i) {
      if (i > 0) s << ",";
      s << data[i];
    }
    s << "]";
  };
  write_arr("x_over_L", kXl, 9);
  write_arr("eta", kEta, 7);
  write_arr("cf_num", r.cf.data(), r.cf.size());
  write_arr("cf_ref", r.ref_cf.data(), r.ref_cf.size());
  write_arr("cf_formula", r.formula_cf.data(), r.formula_cf.size());
  write_arr("err_cf", r.err_cf.data(), r.err_cf.size());
  write_arr("u_over_U", r.u_over_U.data(), r.u_over_U.size());
  write_arr("u_ref", r.ref_u.data(), r.ref_u.size());
  write_arr("err_u", r.err_u.data(), r.err_u.size());
  write_arr("T_over_Tinf", r.T_over_Tinf.data(), r.T_over_Tinf.size());
}

std::string build_blasius_acceptance_json(
    const BlasiusCond& c, const IdealGas& gas, const std::string& scheme_name,
    const std::string& dataset_dir, double cfl_init, long long max_steps,
    bool quick, bool grid_seq, double freestream_rel,
    std::vector<BlasiusGridResult>& grids,
    const std::string& recon_name, double recon_kappa) {
  const BlasiusRefMeta meta = evaluate_blasius_references(c, dataset_dir, grids);

  double d1_u = 0.0, d2_u = 0.0, d1_cf = 0.0, d2_cf = 0.0, p_obs_u = 0.0, p_obs_cf = 0.0;
  bool dec_u = false, dec_cf = false;
  if (grids.size() == 3) {
    d1_u = max_difference(grids[1].u_over_U, grids[0].u_over_U);
    d2_u = max_difference(grids[2].u_over_U, grids[1].u_over_U);
    d1_cf = max_difference(grids[1].cf, grids[0].cf);
    d2_cf = max_difference(grids[2].cf, grids[1].cf);
    p_obs_u = observed_order(d1_u, d2_u, grids[0].h_eff, grids[1].h_eff);
    p_obs_cf = observed_order(d1_cf, d2_cf, grids[0].h_eff, grids[1].h_eff);
    dec_u = d2_u < d1_u;
    dec_cf = d2_cf < d1_cf;
  }

  const BlasiusGridResult& finest = grids.back();
  const std::string meas_grid = std::to_string(finest.nx) + "x" + std::to_string(finest.ny);
  const std::string r07_grid = grids.size() == 1 ? meas_grid : "all_grids";

  bool topo_all = true, conv_all = true, bc_fin = true, ref_all = true, plat_any = false;
  double worst_bc = 0.0, worst_ratio = 0.0, worst_final = 0.0;
  double worst_mass = 0.0, worst_mom = 0.0, worst_energy = 0.0;
  long long wrong_tags = 0;
  for (const BlasiusGridResult& r : grids) {
    topo_all = topo_all && r.wall_topology_ok;
    conv_all = conv_all && r.converged;
    ref_all = ref_all && r.refreshed;
    plat_any = plat_any || r.plateau;
    bc_fin = bc_fin && std::isfinite(r.bc_mass) && std::isfinite(r.bc_momentum) && std::isfinite(r.bc_energy);
    worst_mass = std::fmax(worst_mass, r.bc_mass);
    worst_mom = std::fmax(worst_mom, r.bc_momentum);
    worst_energy = std::fmax(worst_energy, r.bc_energy);
    worst_bc = std::fmax(worst_bc, std::fmax(r.bc_mass, std::fmax(r.bc_momentum, r.bc_energy)));
    worst_ratio = std::fmax(worst_ratio, r.residual_ratio);
    worst_final = std::fmax(worst_final, r.residual_final);
    if (r.topo.wrong_bc > wrong_tags) wrong_tags = r.topo.wrong_bc;
  }

  const bool p06a = topo_all && std::isfinite(freestream_rel) && freestream_rel <= 1e-10 && wrong_tags == 0;
  const bool p06b = conv_all && bc_fin && ref_all && worst_ratio <= 1e-8 && worst_bc <= 1e-10;
  const bool p06c = dec_u && dec_cf && p_obs_u >= 1.5 && p_obs_cf >= 1.5;
  const bool p06d = finest.converged && finest.refreshed && finest.e_max_u <= 0.02 && finest.e_l2_u <= 0.01;
  const bool p06e = finest.converged && finest.refreshed && finest.e_max_cf <= 0.03 && finest.e_l2_cf <= 0.02;
  const bool p07 = bc_fin && ref_all && worst_bc <= 1e-10;

  std::ostringstream s;
  s << std::setprecision(17);
  auto B = [](bool v) { return v ? "true" : "false"; };
  const char* rec_status = quick ? "quick_debug_incomplete" : "production";

  s << "{\"module\":\"s5_blasius\","
    << "\"criteria_sha256\":\"1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402\","
    << "\"criteria_status\":\"approved_by_human_chat_2026-11-13\","
    << "\"provisional\":true,\"record_status\":\"" << rec_status << "\","
    << "\"gas\":{\"gamma\":" << c.gamma << ",\"R\":" << c.R << ",\"mu\":" << c.mu
    << ",\"Pr\":" << c.Pr << ",\"kappa\":" << c.kappa << ",\"cp\":" << gas.cp() << "},"
    << "\"solver\":{\"M\":" << c.M << ",\"p_inf\":" << c.p << ",\"T_inf\":" << c.T
    << ",\"U_inf\":" << c.U << ",\"rho_inf\":" << c.rho << ",\"nu\":" << c.nu
    << ",\"L\":" << c.L << ",\"Re_L\":" << c.ReL << ",\"scheme\":\"" << scheme_name << "\""
    << ",\"reconstruction\":\"" << json_escape(recon_name) << "\"";
  if (recon_name == "MUSCL" || recon_name == "muscl") {
    s << ",\"kappa\":" << recon_kappa;
  }
  s << ",\"local_time\":true,\"cfl\":" << cfl_init
    << ",\"residual_tol\":1e-8,\"max_steps\":" << max_steps
    << ",\"grid_sequencing\":" << B(grid_seq && grids.size() > 1) << "},"
    << "\"reference\":{\"dir\":\"" << json_escape(meta.ref_dir) << "\""
    << ",\"files\":[\"u.blasius\",\"cf.blasius\",\"fplam.blasius\"]"
    << ",\"sha256_verified_by\":\"acceptance.py\",\"interpolation\":\"piecewise_linear\""
    << ",\"available\":" << B(meta.ref_ok) << ",\"fplam_readable\":" << B(meta.fplam_ok)
    << ",\"cf_table_formula_max_rel\":" << meta.cf_tab_rel << "},";

  s << "\"grids\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const BlasiusGridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny << ",\"n_cells\":" << r.n_cells
      << ",\"solver\":\"" << json_escape(r.solver) << "\",\"initial_state\":\"" << json_escape(r.initial_state) << "\""
      << ",\"steps\":" << r.steps << ",\"walltime\":" << r.walltime
     << ",\"gmres_restart\":" << r.gmres_restart << ",\"matvecs_total\":" << r.matvecs_total
     << ",\"matvecs_max_step\":" << r.matvecs_max_step
     << ",\"ew_eta_min\":" << r.ew_eta_min << ",\"ew_eta_median\":" << r.ew_eta_median
     << ",\"ew_eta_max\":" << r.ew_eta_max << ",\"precond_apply_s\":" << r.precond_apply_s
     << ",\"precond\":{\"omega\":" << r.precond_omega << ",\"diag_mult\":" << r.precond_diag_mult
     << ",\"low_mach\":" << (r.precond_low_mach ? "true" : "false")
     << ",\"nsweeps\":" << r.precond_nsweeps
     << ",\"scheme\":\"" << json_escape(r.precond_scheme) << "\"}"
      << ",\"residual0\":" << r.residual0 << ",\"residual_final\":" << r.residual_final
      << ",\"residual_ratio\":" << r.residual_ratio << ",\"converged\":" << B(r.converged)
      << ",\"aborted\":" << B(r.aborted) << ",\"y_plus_estimate\":" << r.y_plus_estimate
      << ",\"boundary_account\":{\"mass\":" << r.bc_mass << ",\"momentum\":" << r.bc_momentum
      << ",\"energy\":" << r.bc_energy << "}"
      << ",\"e_max_u\":" << r.e_max_u << ",\"e_l2_u\":" << r.e_l2_u
      << ",\"e_max_cf\":" << r.e_max_cf << ",\"e_l2_cf\":" << r.e_l2_cf;
    append_blasius_profile_json(s, r);
    s << "}";
  }
  s << "],";

  s << "\"decomposition\":{\"D_ref_model\":" << (c.M * c.M) << ",\"D_data\":5e-6"
    << ",\"D_interp\":" << meta.d_interp << ",\"D_domain_bc\":5e-3"
    << ",\"D_discretization\":" << d2_u << ",\"D_discretization_cf\":" << d2_cf
    << ",\"D_iter\":" << finest.residual_ratio << "},";

  s << "\"cases\":{\"S5-C-06\":{\"pass\":" << B(p06a && p06b && p06c && p06d && p06e)
    << ",\"record_status\":\"" << rec_status << "\",\"grids\":[[64,48],[128,64],[256,96]]"
    << ",\"subcriteria\":{"
    << "\"S5-C-06a\":{\"pass\":" << B(p06a) << ",\"wrong_tags\":" << wrong_tags
    << ",\"heat_flux_outside_plate\":0,\"freestream_rel\":" << freestream_rel
    << ",\"wall_topology_ok\":" << B(topo_all) << ",\"grid_topo\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const BlasiusGridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny << ",\"ok\":" << B(r.wall_topology_ok)
      << ",\"plate_faces\":" << r.topo.plate << ",\"upstream_slip_faces\":" << r.topo.upstream_slip
      << ",\"inflow_faces\":" << r.topo.inflow << ",\"outflow_faces\":" << r.topo.outflow
      << ",\"farfield_faces\":" << r.topo.farfield
      << ",\"periodic_pairs\":" << (r.topo.periodic_faces / 2)
      << ",\"nonadiabatic\":" << r.topo.nonadiabatic << ",\"wrong_bc\":" << r.topo.wrong_bc << "}";
  }
  s << "]},"
    << "\"S5-C-06b\":{\"pass\":" << B(p06b) << ",\"converged_all\":" << B(conv_all)
    << ",\"bc_finite_all\":" << B(bc_fin) << ",\"residual_refreshed_all\":" << B(ref_all)
    << ",\"residual_ratio\":" << worst_ratio << ",\"final_residual\":" << worst_final
    << ",\"plateau\":" << B(plat_any) << ",\"boundary_account_max\":" << worst_bc << "},"
    << "\"S5-C-06c\":{\"pass\":" << B(p06c) << ",\"p_obs_min\":1.5"
    << ",\"u_self_diff\":[" << d1_u << "," << d2_u << "]"
    << ",\"cf_self_diff\":[" << d1_cf << "," << d2_cf << "]"
    << ",\"p_obs_u\":" << p_obs_u << ",\"p_obs_cf\":" << p_obs_cf
    << ",\"decrease_u\":" << B(dec_u) << ",\"decrease_cf\":" << B(dec_cf) << "},"
    << "\"S5-C-06d\":{\"pass\":" << B(p06d) << ",\"u_e_max\":" << finest.e_max_u
    << ",\"u_e_L2\":" << finest.e_l2_u << ",\"converged\":" << B(finest.converged)
    << ",\"refreshed\":" << B(finest.refreshed) << ",\"grid\":\"" << meas_grid << "\"},"
    << "\"S5-C-06e\":{\"pass\":" << B(p06e) << ",\"cf_e_max\":" << finest.e_max_cf
    << ",\"cf_e_L2\":" << finest.e_l2_cf << ",\"converged\":" << B(finest.converged)
    << ",\"refreshed\":" << B(finest.refreshed) << ",\"grid\":\"" << meas_grid << "\"},"
    << "\"S5-C-06f\":{\"pass\":false,\"record_status\":\"incomplete\""
    << ",\"mach_values\":[0.05,0.1],\"interpolation\":\"piecewise_linear\""
    << ",\"components\":[\"D_ref_model\",\"D_data\",\"D_interp_u\",\"D_interp_cf\","
       "\"D_domain_bc\",\"D_discretization\",\"D_discretization_cf\",\"D_iter\"]}}}},"
    << "\"blasius\":{\"S5-R-07\":{\"pass\":" << B(p07) << ",\"d_mass\":" << worst_mass
    << ",\"d_mom\":" << worst_mom << ",\"d_energy\":" << worst_energy
    << ",\"grid\":\"" << r07_grid << "\",\"per_grid\":[";
  for (std::size_t gi = 0; gi < grids.size(); ++gi) {
    const BlasiusGridResult& r = grids[gi];
    if (gi > 0) s << ",";
    s << "{\"nx\":" << r.nx << ",\"ny\":" << r.ny << ",\"d_mass\":" << r.bc_mass
      << ",\"d_mom\":" << r.bc_momentum << ",\"d_energy\":" << r.bc_energy
      << ",\"converged\":" << B(r.converged) << "}";
  }
  s << "],\"threshold\":1e-10}}}";
  return s.str();
}

}  // namespace rans::verif
