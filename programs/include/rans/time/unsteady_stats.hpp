#pragma once
// ============================================================================
// ① 役割 (Role):
//    非定常 URANS の時間平均・RMS 統計蓄積、BDF2 厳密リスタート I/O、
//    および物理正値性保護付き線形外挿予測子を提供する共通ユーティリティ。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - class rans::UnsteadyStatsAccumulator:
//        時間重み付き平均 (ρ, u, v, w, p, T, CL, CD) と RMS 変動量・<u'v'> 蓄積
//    - struct rans::Bdf2RestartData / save_bdf2_restart_binary / load_bdf2_restart_binary:
//        U^n, U^{n-1}, turb^n, turb^{n-1}, step, t_phys, dt_prev を完全保存
//    - extrapolate_initial_guess(): U^{(0)} = U^n + (dt_n/dt_{n-1})(U^n - U^{n-1})
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §5, §6.2
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/core/state.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

class UnsteadyStatsAccumulator {
 public:
  explicit UnsteadyStatsAccumulator(std::size_t n_cells = 0) { reset(n_cells); }

  void reset(std::size_t n_cells) {
    nc_ = n_cells;
    n_samples_ = 0;
    total_weight_ = 0.0;
    t_start_ = 0.0;
    t_end_ = 0.0;
    sum_rho_.assign(nc_, 0.0);
    sum_u_.assign(nc_, 0.0);
    sum_v_.assign(nc_, 0.0);
    sum_w_.assign(nc_, 0.0);
    sum_p_.assign(nc_, 0.0);
    sum_T_.assign(nc_, 0.0);
    sum_u2_.assign(nc_, 0.0);
    sum_v2_.assign(nc_, 0.0);
    sum_w2_.assign(nc_, 0.0);
    sum_p2_.assign(nc_, 0.0);
    sum_uv_.assign(nc_, 0.0);
    sum_cl_ = sum_cl2_ = 0.0;
    sum_cd_ = sum_cd2_ = 0.0;
    sum_cdp_ = sum_cdv_ = 0.0;
  }

  void accumulate(const IdealGas& gas, const StateField& states, double dt, double t_now,
                  double cl, double cd, double cd_p, double cd_v) {
    if (states.size() != nc_ || !(dt > 0.0)) return;
    if (n_samples_ == 0) t_start_ = t_now - dt;
    t_end_ = t_now;
    ++n_samples_;
    total_weight_ += dt;

    for (std::size_t c = 0; c < nc_; ++c) {
      const Primitive q = gas.to_primitive(states[c], static_cast<long long>(c));
      sum_rho_[c] += dt * q.rho;
      sum_u_[c] += dt * q.u;
      sum_v_[c] += dt * q.v;
      sum_w_[c] += dt * q.w;
      sum_p_[c] += dt * q.p;
      sum_T_[c] += dt * q.T;
      sum_u2_[c] += dt * q.u * q.u;
      sum_v2_[c] += dt * q.v * q.v;
      sum_w2_[c] += dt * q.w * q.w;
      sum_p2_[c] += dt * q.p * q.p;
      sum_uv_[c] += dt * q.u * q.v;
    }
    sum_cl_ += dt * cl;
    sum_cl2_ += dt * cl * cl;
    sum_cd_ += dt * cd;
    sum_cd2_ += dt * cd * cd;
    sum_cdp_ += dt * cd_p;
    sum_cdv_ += dt * cd_v;
  }

  int n_samples() const { return n_samples_; }
  double total_weight() const { return total_weight_; }
  double t_start() const { return t_start_; }
  double t_end() const { return t_end_; }

  double mean_cl() const { return total_weight_ > 0.0 ? sum_cl_ / total_weight_ : 0.0; }
  double mean_cd() const { return total_weight_ > 0.0 ? sum_cd_ / total_weight_ : 0.0; }
  double mean_cdp() const { return total_weight_ > 0.0 ? sum_cdp_ / total_weight_ : 0.0; }
  double mean_cdv() const { return total_weight_ > 0.0 ? sum_cdv_ / total_weight_ : 0.0; }
  double rms_cl() const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double m = mean_cl();
    return std::sqrt(std::max(0.0, sum_cl2_ / total_weight_ - m * m));
  }
  double rms_cd() const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double m = mean_cd();
    return std::sqrt(std::max(0.0, sum_cd2_ / total_weight_ - m * m));
  }

  StateField mean_states(const IdealGas& gas) const {
    StateField out(nc_);
    if (!(total_weight_ > 0.0)) return out;
    const double inv_w = 1.0 / total_weight_;
    for (std::size_t c = 0; c < nc_; ++c) {
      Primitive q{};
      q.rho = sum_rho_[c] * inv_w;
      q.u = sum_u_[c] * inv_w;
      q.v = sum_v_[c] * inv_w;
      q.w = sum_w_[c] * inv_w;
      q.p = sum_p_[c] * inv_w;
      q.T = sum_T_[c] * inv_w;
      q.a = std::sqrt(gas.gamma() * std::max(q.p, 1.0e-30) / std::max(q.rho, 1.0e-30));
      out[c] = gas.to_conservative(q);
    }
    return out;
  }

  double u_rms(std::size_t c) const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double inv_w = 1.0 / total_weight_;
    const double m = sum_u_[c] * inv_w;
    return std::sqrt(std::max(0.0, sum_u2_[c] * inv_w - m * m));
  }
  double v_rms(std::size_t c) const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double inv_w = 1.0 / total_weight_;
    const double m = sum_v_[c] * inv_w;
    return std::sqrt(std::max(0.0, sum_v2_[c] * inv_w - m * m));
  }
  double p_rms(std::size_t c) const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double inv_w = 1.0 / total_weight_;
    const double m = sum_p_[c] * inv_w;
    return std::sqrt(std::max(0.0, sum_p2_[c] * inv_w - m * m));
  }
  double reynolds_uv(std::size_t c) const {
    if (!(total_weight_ > 0.0)) return 0.0;
    const double inv_w = 1.0 / total_weight_;
    return sum_uv_[c] * inv_w - (sum_u_[c] * inv_w) * (sum_v_[c] * inv_w);
  }

 private:
  std::size_t nc_ = 0;
  int n_samples_ = 0;
  double total_weight_ = 0.0;
  double t_start_ = 0.0;
  double t_end_ = 0.0;
  std::vector<double> sum_rho_, sum_u_, sum_v_, sum_w_, sum_p_, sum_T_;
  std::vector<double> sum_u2_, sum_v2_, sum_w2_, sum_p2_, sum_uv_;
  double sum_cl_ = 0.0, sum_cl2_ = 0.0;
  double sum_cd_ = 0.0, sum_cd2_ = 0.0;
  double sum_cdp_ = 0.0, sum_cdv_ = 0.0;
};

struct Bdf2RestartData {
  std::int64_t step = 0;
  double t_phys = 0.0;
  double dt_prev = 0.0;
  std::int64_t n_cells = 0;
  std::int32_t n_turb = 0;
  StateField states_n;
  TurbField turb_n;
  StateField states_nm1;
  TurbField turb_nm1;
};

inline bool save_bdf2_restart_binary(const std::string& path, std::int64_t step, double t_phys,
                                     double dt_prev, const StateField& states_n,
                                     const TurbField* turb_n, const StateField& states_nm1,
                                     const TurbField* turb_nm1) {
  std::ofstream os(path, std::ios::binary);
  if (!os) return false;
  const char magic[8] = {'U', 'R', 'A', 'N', 'S', '2', '\0', '\0'};
  const std::int32_t version = 1;
  const std::int64_t nc = static_cast<std::int64_t>(states_n.size());
  const std::int32_t ns = (turb_n != nullptr) ? static_cast<std::int32_t>(turb_n->n_scalars()) : 0;
  os.write(magic, 8);
  os.write(reinterpret_cast<const char*>(&version), sizeof(version));
  os.write(reinterpret_cast<const char*>(&step), sizeof(step));
  os.write(reinterpret_cast<const char*>(&t_phys), sizeof(t_phys));
  os.write(reinterpret_cast<const char*>(&dt_prev), sizeof(dt_prev));
  os.write(reinterpret_cast<const char*>(&nc), sizeof(nc));
  os.write(reinterpret_cast<const char*>(&ns), sizeof(ns));
  os.write(reinterpret_cast<const char*>(states_n.data()),
           static_cast<std::streamsize>(states_n.size() * sizeof(Conservative)));
  os.write(reinterpret_cast<const char*>(states_nm1.data()),
           static_cast<std::streamsize>(states_nm1.size() * sizeof(Conservative)));
  for (int s = 0; s < ns; ++s) {
    const auto sp_n = turb_n->scalar(s);
    const auto sp_nm1 = turb_nm1->scalar(s);
    os.write(reinterpret_cast<const char*>(sp_n.data()),
             static_cast<std::streamsize>(sp_n.size() * sizeof(double)));
    os.write(reinterpret_cast<const char*>(sp_nm1.data()),
             static_cast<std::streamsize>(sp_nm1.size() * sizeof(double)));
  }
  return static_cast<bool>(os);
}

inline bool load_bdf2_restart_binary(const std::string& path, Bdf2RestartData& out) {
  std::ifstream is(path, std::ios::binary);
  if (!is) return false;
  char magic[8] = {};
  std::int32_t version = 0;
  is.read(magic, 8);
  if (!is || std::memcmp(magic, "URANS2\0\0", 8) != 0) return false;
  is.read(reinterpret_cast<char*>(&version), sizeof(version));
  if (version != 1) return false;
  is.read(reinterpret_cast<char*>(&out.step), sizeof(out.step));
  is.read(reinterpret_cast<char*>(&out.t_phys), sizeof(out.t_phys));
  is.read(reinterpret_cast<char*>(&out.dt_prev), sizeof(out.dt_prev));
  is.read(reinterpret_cast<char*>(&out.n_cells), sizeof(out.n_cells));
  is.read(reinterpret_cast<char*>(&out.n_turb), sizeof(out.n_turb));
  if (!is || out.n_cells <= 0 || out.n_turb < 0) return false;

  const std::size_t nc = static_cast<std::size_t>(out.n_cells);
  out.states_n.resize(nc);
  out.states_nm1.resize(nc);
  is.read(reinterpret_cast<char*>(out.states_n.data()),
          static_cast<std::streamsize>(nc * sizeof(Conservative)));
  is.read(reinterpret_cast<char*>(out.states_nm1.data()),
          static_cast<std::streamsize>(nc * sizeof(Conservative)));
  if (out.n_turb > 0) {
    out.turb_n.resize(nc, out.n_turb);
    out.turb_nm1.resize(nc, out.n_turb);
    for (int s = 0; s < out.n_turb; ++s) {
      auto sp_n = out.turb_n.scalar(s);
      auto sp_nm1 = out.turb_nm1.scalar(s);
      is.read(reinterpret_cast<char*>(sp_n.data()),
              static_cast<std::streamsize>(nc * sizeof(double)));
      is.read(reinterpret_cast<char*>(sp_nm1.data()),
              static_cast<std::streamsize>(nc * sizeof(double)));
    }
  }
  return static_cast<bool>(is);
}

inline void extrapolate_initial_guess(const IdealGas& gas, double dt_curr, double dt_prev,
                                      const StateField& u_n, const StateField& u_nm1,
                                      StateField& u_guess, const TurbField* turb_n = nullptr,
                                      const TurbField* turb_nm1 = nullptr,
                                      TurbField* turb_guess = nullptr,
                                      bool allow_neg_turb0 = false, bool allow_neg_turb1 = true) {
  if (!(dt_prev > 0.0) || u_n.size() != u_nm1.size()) {
    u_guess = u_n;
    if (turb_n != nullptr && turb_guess != nullptr) *turb_guess = *turb_n;
    return;
  }
  const double r = std::min(dt_curr / dt_prev, 2.0);
  const std::size_t nc = u_n.size();
  u_guess.resize(nc);
  for (std::size_t c = 0; c < nc; ++c) {
    Conservative q{};
    q.rho = u_n[c].rho + r * (u_n[c].rho - u_nm1[c].rho);
    q.rho_u = u_n[c].rho_u + r * (u_n[c].rho_u - u_nm1[c].rho_u);
    q.rho_v = u_n[c].rho_v + r * (u_n[c].rho_v - u_nm1[c].rho_v);
    q.rho_w = u_n[c].rho_w + r * (u_n[c].rho_w - u_nm1[c].rho_w);
    q.rho_E = u_n[c].rho_E + r * (u_n[c].rho_E - u_nm1[c].rho_E);
    const double ke = (q.rho > 0.0)
                          ? 0.5 * (q.rho_u * q.rho_u + q.rho_v * q.rho_v + q.rho_w * q.rho_w) / q.rho
                          : 0.0;
    const double p = (gas.gamma() - 1.0) * (q.rho_E - ke);
    if (q.rho > 0.5 * u_n[c].rho && p > 0.0 && std::isfinite(p)) {
      u_guess[c] = q;
    } else {
      u_guess[c] = u_n[c];
    }
  }
  if (turb_n != nullptr && turb_nm1 != nullptr && turb_guess != nullptr &&
      turb_n->n_scalars() > 0) {
    const int ns = turb_n->n_scalars();
    turb_guess->resize(nc, ns);
    for (int s = 0; s < ns; ++s) {
      const auto sn = turb_n->scalar(s);
      const auto snm1 = turb_nm1->scalar(s);
      auto sg = turb_guess->scalar(s);
      const bool allow_neg = (s == 0) ? allow_neg_turb0 : allow_neg_turb1;
      for (std::size_t c = 0; c < nc; ++c) {
        const double v = sn[c] + r * (sn[c] - snm1[c]);
        if (std::isfinite(v) && (allow_neg || v > 0.0)) {
          sg[c] = v;
        } else {
          sg[c] = sn[c];
        }
      }
    }
  }
}

}  // namespace rans
