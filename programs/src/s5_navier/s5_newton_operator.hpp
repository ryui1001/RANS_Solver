// Internal Newton linear-operator/residual helpers shared by production
// and tests.
#pragma once

#include <cstddef>
#include <vector>

namespace s5::newton_detail {
using Vec = std::vector<double>;

void add_ptc_diagonal(Vec& product, const Vec& physical_step,
                      const Vec& row_weight, const Vec& cell_diagonal,
                      double ptc_diag, std::size_t variables_per_cell);

double relative_system_residual(const Vec& rhs, Vec& scaled_jacobian_step,
                                const Vec& physical_step,
                                const Vec& row_weight,
                                const Vec& cell_diagonal, double ptc_diag,
                                std::size_t variables_per_cell);
}  // namespace s5::newton_detail
