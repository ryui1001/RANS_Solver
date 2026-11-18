// Internal Newton linear-operator/residual helpers shared by production
// and tests.
#pragma once

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "s5_parallel.hpp"

namespace s5::newton_detail {
using Vec = std::vector<double>;
using M5 = std::array<double, 25>;

// Apply a raw-space approximate inverse M^-1 as a right preconditioner for
// A = S M D.  The corresponding inverse is D^-1 M^-1 S^-1; S is constant
// across the variables in each cell, while D repeats the component scales.
template <typename RawApply>
void apply_scaled_right_preconditioner(const Vec& rhs, Vec& out,
                                       const Vec& row_weight,
                                       const double* column_scale,
                                        std::size_t variables_per_cell,
                                        RawApply&& raw_apply,
                                        Vec& raw_rhs,
                                        long long requested_threads =
                                            ::s5::detail::configured_threads()) {
  raw_rhs.resize(rhs.size());
  auto scale_rhs_cell = [&](std::size_t cell) {
    for (std::size_t k = 0; k < variables_per_cell; ++k) {
      const std::size_t i = variables_per_cell * cell + k;
      raw_rhs[i] = rhs[i] / row_weight[cell];
    }
  };
  if (row_weight.size() >= 2048)
    ::s5::detail::parallel_chunks(
        row_weight.size(), 512, requested_threads,
        [&scale_rhs_cell](std::size_t begin, std::size_t end) {
          for (std::size_t cell = begin; cell < end; ++cell)
            scale_rhs_cell(cell);
        });
  else
    for (std::size_t cell = 0; cell < row_weight.size(); ++cell)
      scale_rhs_cell(cell);

  raw_apply(raw_rhs, out);

  auto scale_output_cell = [&](std::size_t cell) {
    for (std::size_t k = 0; k < variables_per_cell; ++k) {
      const std::size_t i = variables_per_cell * cell + k;
      out[i] /= column_scale[k];
    }
  };
  if (row_weight.size() >= 2048)
    ::s5::detail::parallel_chunks(
        row_weight.size(), 512, requested_threads,
        [&scale_output_cell](std::size_t begin, std::size_t end) {
          for (std::size_t cell = begin; cell < end; ++cell)
            scale_output_cell(cell);
        });
  else
    for (std::size_t cell = 0; cell < row_weight.size(); ++cell)
      scale_output_cell(cell);
}

// Compatibility overload for standalone callers. Production passes its
// persistent raw_rhs buffer through the overload above.
template <typename RawApply>
void apply_scaled_right_preconditioner(const Vec& rhs, Vec& out,
                                       const Vec& row_weight,
                                       const double* column_scale,
                                       std::size_t variables_per_cell,
                                       RawApply&& raw_apply,
                                       long long requested_threads =
                                           ::s5::detail::configured_threads()) {
  Vec raw_rhs(rhs.size());
  apply_scaled_right_preconditioner(rhs, out, row_weight, column_scale,
                                    variables_per_cell,
                                    std::forward<RawApply>(raw_apply), raw_rhs,
                                    requested_threads);
}

// Dispatch the production Newton preconditioner choices. Modes 1 and 6
// retain their cell-local scalar/block inverse followed by S^-1 D^-1; since
// S is constant within each cell, this is equivalent to D^-1 M^-1 S^-1.
// Modes 2-4 use the configured LU-SGS sweep inverse and mode 5 uses the line
// inverse, both composed with the full D^-1 M^-1 S^-1 scaling.
template <typename ScalarApply, typename BlockApply, typename RawApply,
          typename LineApply>
void apply_newton_preconditioner(int mode, const Vec& rhs, Vec& out,
                                 const Vec& row_weight,
                                 const double* column_scale,
                                 std::size_t variables_per_cell,
                                  ScalarApply&& scalar_apply,
                                  BlockApply&& block_apply,
                                  RawApply&& raw_apply,
                                  LineApply&& line_apply, Vec& raw_rhs,
                                  long long requested_threads =
                                      ::s5::detail::configured_threads()) {
  if (mode == 0) {
    out = rhs;
    return;
  }

  if (mode == 1 || mode == 6) {
    if (mode == 1)
      scalar_apply(rhs, out);
    else
      block_apply(rhs, out);

    auto scale_cell = [&](std::size_t cell) {
      for (std::size_t k = 0; k < variables_per_cell; ++k) {
        const std::size_t i = variables_per_cell * cell + k;
        out[i] /= row_weight[cell] * column_scale[k];
      }
    };
    if (row_weight.size() >= 2048)
      ::s5::detail::parallel_chunks(
          row_weight.size(), 512, requested_threads,
          [&scale_cell](std::size_t begin, std::size_t end) {
            for (std::size_t cell = begin; cell < end; ++cell)
              scale_cell(cell);
          });
    else
      for (std::size_t cell = 0; cell < row_weight.size(); ++cell)
        scale_cell(cell);
    return;
  }

  if (mode == 5)
    apply_scaled_right_preconditioner(rhs, out, row_weight, column_scale,
                                      variables_per_cell, line_apply, raw_rhs);
  else if (mode == 2 || mode == 3 || mode == 4)
    apply_scaled_right_preconditioner(rhs, out, row_weight, column_scale,
                                      variables_per_cell, raw_apply, raw_rhs);
  else
    raw_apply(rhs, out);
}

template <typename ScalarApply, typename BlockApply, typename RawApply,
          typename LineApply>
void apply_newton_preconditioner(int mode, const Vec& rhs, Vec& out,
                                 const Vec& row_weight,
                                 const double* column_scale,
                                 std::size_t variables_per_cell,
                                  ScalarApply&& scalar_apply,
                                  BlockApply&& block_apply,
                                  RawApply&& raw_apply,
                                  LineApply&& line_apply,
                                  long long requested_threads =
                                      ::s5::detail::configured_threads()) {
  Vec raw_rhs;
  apply_newton_preconditioner(
      mode, rhs, out, row_weight, column_scale, variables_per_cell,
       std::forward<ScalarApply>(scalar_apply),
       std::forward<BlockApply>(block_apply), std::forward<RawApply>(raw_apply),
       std::forward<LineApply>(line_apply), raw_rhs, requested_threads);
}

void add_ptc_diagonal(Vec& product, const Vec& physical_step,
                      const Vec& row_weight, const Vec& cell_diagonal,
                      double ptc_diag, std::size_t variables_per_cell,
                      long long requested_threads =
                          ::s5::detail::configured_threads());

double relative_system_residual(const Vec& rhs, Vec& scaled_jacobian_step,
                                const Vec& physical_step,
                                const Vec& row_weight,
                                const Vec& cell_diagonal, double ptc_diag,
                                std::size_t variables_per_cell);

bool factor_block_tridiagonal(int ny, const M5* B, const M5* L, const M5* U,
                              M5* K_out, M5* Bp_inv_out);

void solve_block_tridiagonal(int ny, const M5* K, const M5* U,
                             const M5* Bp_inv, const double* rhs,
                             std::size_t stride, double* out,
                             std::array<double, 5>* work);

void apply_line_sgs(int nx, int ny, const M5* line_K, const M5* line_U,
                    const M5* line_Bp_inv, const char* line_ok,
                    const M5* bdiag_inv, const M5* line_Lx, const M5* line_Ux,
                    const double* rhs, double* out, double* line_rhs_scratch,
                    double* line_sol_scratch, std::array<double, 5>* line_work);

double ser_next_cfl(double residual0, double norm, double prev_norm,
                    double cfl0, double last_alpha, double& damping,
                    double power = 1.5, double cfl_max = 1e12,
                    double prev_cfl = 0.0, double last_lin_res = 0.0,
                    double max_growth = 2.0);

double eisenstat_walker_eta(double norm, double prev_norm, double gamma = 0.9,
                            double alpha_ew = 1.5, double eta_min = 1e-4,
                            double eta_max = 0.02);

void weiss_smith_gamma(double rho, double u, double v, double w, double p,
                       double gamma, double m_cut, M5& out);
}  // namespace s5::newton_detail
