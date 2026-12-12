// ============================================================================
// ① 役割 (Role):
//    単領域・多領域 GPU ドライバ共通の Sutherland 粘性・全圧入口状態構築・
//    流束/リミッタ文字列パースを実装する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - sutherland_mu / make_inflow_total_fs / parse_gpu_flux / parse_gpu_limiter
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1, docs/cuda_backend_design.md §6
// ============================================================================
#include "rans/app/gpu_zone_setup.hpp"

#include <cmath>
#include <stdexcept>

namespace rans::app {

double sutherland_mu(double T) {
  return 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);
}

FreestreamState make_inflow_total_fs(double pt, double Tt, const std::array<double, 3>& dir,
                                     const IdealGas& gas, double Mref) {
  const double gam = gas.gamma();
  const double fac = 1.0 + 0.5 * (gam - 1.0) * Mref * Mref;
  const double T_s = Tt / fac;
  const double p_s = pt / std::pow(fac, gam / (gam - 1.0));
  const double q_s = Mref * std::sqrt(gam * gas.R() * T_s);
  const double dnorm = std::sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
  const double inv = (dnorm > 1e-12) ? (1.0 / dnorm) : 1.0;
  return FreestreamState{p_s, T_s, q_s * dir[0] * inv, q_s * dir[1] * inv, q_s * dir[2] * inv};
}

cuda::FluxKind parse_gpu_flux(const std::string& name) {
  if (name == "slau2") return cuda::FluxKind::Slau2;
  if (name == "slau") return cuda::FluxKind::Slau;
  throw std::runtime_error("Unknown GPU flux: " + name);
}

cuda::LimiterKind parse_gpu_limiter(const std::string& name) {
  if (name == "none" || name == "muscl2_nolim") return cuda::LimiterKind::None;
  if (name == "venkatakrishnan" || name == "vk" || name == "muscl2") {
    return cuda::LimiterKind::Venkatakrishnan;
  }
  throw std::runtime_error("Unknown GPU limiter: " + name);
}

}  // namespace rans::app
