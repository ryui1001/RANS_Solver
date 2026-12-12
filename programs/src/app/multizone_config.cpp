// ============================================================================
// ① 役割 (Role):
//    汎用 N 領域ターボ機械連成ドライバ用 INI 設定ファイルパーサ実装。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - parse_multizone_config(path) -> MultiZoneConfig
// ③ 対応する設計書セクション (Design Reference):
//    - docs/roadmap.md Stage 9 (S9C)
// ============================================================================
#include "rans/app/multizone_config.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace rans::app {
namespace {

[[noreturn]] void fail_cfg(const std::string& msg) { throw std::runtime_error(msg); }

std::string trim(const std::string& s) {
  std::size_t a = 0;
  while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  std::size_t b = s.size();
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

std::string strip_comment(const std::string& s) {
  const std::size_t p1 = s.find('#');
  const std::size_t p2 = s.find(';');
  const std::size_t p = std::min(p1, p2);
  return trim((p == std::string::npos) ? s : s.substr(0, p));
}

std::vector<std::string> split_csv(const std::string& s) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    std::string t = trim(tok);
    if (!t.empty()) out.push_back(std::move(t));
  }
  return out;
}

std::array<double, 3> parse_vec3(const std::string& s, const std::string& key) {
  std::string clean = s;
  std::replace(clean.begin(), clean.end(), ',', ' ');
  std::istringstream iss(clean);
  std::array<double, 3> v{0.0, 0.0, 0.0};
  if (!(iss >> v[0] >> v[1] >> v[2])) {
    fail_cfg("Failed to parse vec3 for key: " + key);
  }
  return v;
}

bool parse_bool(const std::string& s) {
  std::string lo = trim(s);
  std::transform(lo.begin(), lo.end(), lo.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return lo == "1" || lo == "true" || lo == "yes" || lo == "on";
}

InflowTotalSpec parse_inflow_total(const std::string& val, const std::string& key) {
  const auto toks = split_csv(val);
  if (toks.size() != 6) {
    fail_cfg(key + " expects 6 CSV fields: patch, pt, Tt, dx, dy, dz");
  }
  InflowTotalSpec sp;
  sp.patch = toks[0];
  sp.pt = std::stod(toks[1]);
  sp.Tt = std::stod(toks[2]);
  sp.dir = {std::stod(toks[3]), std::stod(toks[4]), std::stod(toks[5])};
  return sp;
}

OutflowSpec parse_outflow(const std::string& val, const std::string& key) {
  const auto toks = split_csv(val);
  if (toks.size() != 2) {
    fail_cfg(key + " expects 2 CSV fields: patch, p_back");
  }
  return OutflowSpec{toks[0], std::stod(toks[1])};
}

PeriodicRotSpec parse_periodic_rot(const std::string& val) {
  const auto toks = split_csv(val);
  if (toks.size() != 3) {
    fail_cfg("periodic_rot expects 3 CSV fields: patch_a, patch_b, angle_deg");
  }
  return PeriodicRotSpec{toks[0], toks[1], std::stod(toks[2])};
}

}  // namespace

MultiZoneConfig parse_multizone_config(const std::string& path) {
  std::ifstream ifs(path);
  if (!ifs) {
    fail_cfg("Cannot open multizone config: " + path);
  }

  MultiZoneConfig cfg;
  enum class Section { None, Global, Zone, Interface };
  Section sec = Section::None;

  std::string raw;
  int lineno = 0;
  while (std::getline(ifs, raw)) {
    ++lineno;
    const std::string line = strip_comment(raw);
    if (line.empty()) continue;

    if (line.front() == '[' && line.back() == ']') {
      const std::string name = trim(line.substr(1, line.size() - 2));
      if (name == "global") {
        sec = Section::Global;
      } else if (name == "zone") {
        sec = Section::Zone;
        cfg.zones.emplace_back();
      } else if (name == "interface") {
        sec = Section::Interface;
        cfg.interfaces.emplace_back();
      } else {
        fail_cfg("Unknown INI section [" + name + "] at line " + std::to_string(lineno));
      }
      continue;
    }

    const std::size_t eq = line.find('=');
    if (eq == std::string::npos) {
      fail_cfg("Malformed config line " + std::to_string(lineno) + ": " + line);
    }
    const std::string key = trim(line.substr(0, eq));
    const std::string val = trim(line.substr(eq + 1));

    if (sec == Section::Global) {
      if (key == "gamma") cfg.gamma = std::stod(val);
      else if (key == "R") cfg.R = std::stod(val);
      else if (key == "Pr") cfg.Pr = std::stod(val);
      else if (key == "turb_model") cfg.turb_model = val;
      else if (key == "wall_function") cfg.wall_function = parse_bool(val);
      else if (key == "flux") cfg.flux = val;
      else if (key == "limiter") cfg.limiter = val;
      else if (key == "vk_k") cfg.vk_k = std::stod(val);
      else if (key == "outer_iters") cfg.outer_iters = std::stoi(val);
      else if (key == "warmup_outer") cfg.warmup_outer = std::stoi(val);
      else if (key == "steps_per_outer") cfg.steps_per_outer = std::stoi(val);
      else if (key == "cfl0_warmup") cfg.cfl0_warmup = std::stod(val);
      else if (key == "cfl0") cfg.cfl0 = std::stod(val);
      else if (key == "cfl_max") cfg.cfl_max = std::stod(val);
      else if (key == "gmres_restart") cfg.gmres_restart = std::stoi(val);
      else if (key == "gmres_max_iter") cfg.gmres_max_iter = std::stoi(val);
      else if (key == "gmres_tol") cfg.gmres_tol = std::stod(val);
      else if (key == "residual_tol") cfg.residual_tol = std::stod(val);
      else if (key == "mp_relax") cfg.mp_relax = std::stod(val);
      else if (key == "mp_bands") cfg.mp_bands = std::stoi(val);
      else if (key == "mp_mach_limit") cfg.mp_mach_limit = std::stod(val);
      else if (key == "mp_tol") cfg.mp_tol = std::stod(val);
      else if (key == "origin") cfg.origin = parse_vec3(val, key);
      else if (key == "axis") cfg.axis = parse_vec3(val, key);
      else if (key == "out_dir") cfg.out_dir = val;
      else if (key == "write_vtu") cfg.write_vtu = parse_bool(val);
      else fail_cfg("Unknown [global] key: " + key);
    } else if (sec == Section::Zone) {
      ZoneConfig& z = cfg.zones.back();
      if (key == "name") z.name = val;
      else if (key == "mesh") z.mesh_path = val;
      else if (key == "omega") z.omega = parse_vec3(val, key);
      else if (key == "origin") z.origin = parse_vec3(val, key);
      else if (key == "init_p") z.init_p = std::stod(val);
      else if (key == "init_T") z.init_T = std::stod(val);
      else if (key == "init_u") z.init_u = parse_vec3(val, key);
      else if (key == "init_nu_tilde_ratio") z.init_nu_tilde_ratio = std::stod(val);
      else if (key == "wall") {
        for (auto& s : split_csv(val)) z.wall_patches.push_back(std::move(s));
      } else if (key == "stationary_wall") {
        for (auto& s : split_csv(val)) z.stationary_wall_patches.push_back(std::move(s));
      } else if (key == "surface_csv") {
        for (auto& s : split_csv(val)) z.surface_csv_patches.push_back(std::move(s));
      } else if (key == "periodic_rot") {
        z.periodic_rot.push_back(parse_periodic_rot(val));
      } else if (key == "inflow_total") {
        z.inflow_total.push_back(parse_inflow_total(val, key));
      } else if (key == "outflow") {
        z.outflow.push_back(parse_outflow(val, key));
      } else if (key == "mp_inlet") {
        z.mp_inlet.push_back(parse_inflow_total(val, key));
      } else if (key == "mp_outlet") {
        z.mp_outlet.push_back(parse_outflow(val, key));
      } else {
        fail_cfg("Unknown [zone] key: " + key);
      }
    } else if (sec == Section::Interface) {
      InterfaceConfig& ic = cfg.interfaces.back();
      if (key == "name") ic.name = val;
      else if (key == "up_zone") ic.up_zone = val;
      else if (key == "up_patch") ic.up_patch = val;
      else if (key == "dn_zone") ic.dn_zone = val;
      else if (key == "dn_patch") ic.dn_patch = val;
      else fail_cfg("Unknown [interface] key: " + key);
    } else {
      fail_cfg("Key outside any section at line " + std::to_string(lineno));
    }
  }

  if (cfg.zones.empty()) {
    fail_cfg("No [zone] sections found in " + path);
  }
  return cfg;
}

}  // namespace rans::app
