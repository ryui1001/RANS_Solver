// S5 steady matrix-free Newton-Krylov solver.
//
// The LU-SGS path uses a nearest-neighbour, first-order approximate Jacobian
// while the residual is a wide-stencil Upwind4 reconstruction with
// characteristic boundary states.  That mismatch limits the pseudo-time
// convergence to the elliptic/acoustic rate (~1-1/N^2 per step), which cannot
// reach 1e-8 in a bounded number of steps.  Here the Jacobian is the *exact*
// directional derivative of the same residual, obtained by a finite difference
// (J v = (R(U+eps v) - R(U))/eps), so the full stencil, the reconstruction and
// the boundary couplings are all captured.  GMRES(m) solves the Newton system
// inexactly (right-preconditioned by the scalar LU-SGS diagonal) and a
// positivity line search keeps the iterate admissible.  The discretisation is
// unchanged; only the update is preconditioned.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "s5_kernel.hpp"
#include "s5_navier.hpp"
#include "s5_newton_operator.hpp"

namespace s5 {
namespace {

constexpr int NV = 5;
using Vec = std::vector<double>;

inline void pack_state(const std::vector<s2::Conservative>& u, Vec& v) {
  const std::size_t n = u.size();
  v.resize(n * NV);
  for (std::size_t c = 0; c < n; ++c) {
    v[NV * c + 0] = u[c].rho;
    v[NV * c + 1] = u[c].rho_u;
    v[NV * c + 2] = u[c].rho_v;
    v[NV * c + 3] = u[c].rho_w;
    v[NV * c + 4] = u[c].rho_E;
  }
}

inline void pack_flux(const std::vector<s2::Flux>& r, Vec& v) {
  const std::size_t n = r.size();
  v.resize(n * NV);
  for (std::size_t c = 0; c < n; ++c) {
    v[NV * c + 0] = r[c].mass;
    v[NV * c + 1] = r[c].mx;
    v[NV * c + 2] = r[c].my;
    v[NV * c + 3] = r[c].mz;
    v[NV * c + 4] = r[c].energy;
  }
}

inline void add_direction(const std::vector<s2::Conservative>& base, double a,
                          const Vec& d, std::vector<s2::Conservative>& out) {
  out = base;
  const std::size_t n = out.size();
  for (std::size_t c = 0; c < n; ++c) {
    out[c].rho = base[c].rho + a * d[NV * c + 0];
    out[c].rho_u = base[c].rho_u + a * d[NV * c + 1];
    out[c].rho_v = base[c].rho_v + a * d[NV * c + 2];
    out[c].rho_w = base[c].rho_w + a * d[NV * c + 3];
    out[c].rho_E = base[c].rho_E + a * d[NV * c + 4];
  }
}

inline double dot(const Vec& a, const Vec& b) {
  double s = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

inline double vnorm(const Vec& a) { return std::sqrt(dot(a, a)); }

inline void axpy(double a, const Vec& x, Vec& y) {
  for (std::size_t i = 0; i < x.size(); ++i) y[i] += a * x[i];
}

// True if every cell converts to an admissible primitive state.
inline bool all_admissible(const std::vector<s2::Conservative>& u,
                           const Gas& gas) {
  for (const s2::Conservative& c : u) {
    try {
      detail::to_primitive(c, gas);
    } catch (const S5Error&) {
      return false;
    }
  }
  return true;
}

// Scalar diagonal of the LU-SGS operator, used as a Jacobi right
// preconditioner so GMRES sees roughly pseudo-time-scaled unknowns.
struct Delta {
  double rho = 0.0, mx = 0.0, my = 0.0, mz = 0.0, E = 0.0;
};

struct CellFace {
  int face = -1;
  int other = -1;   // interior neighbour; -1 for a boundary/periodic face
  bool lower = false;  // other cell has a smaller index (forward sweep)
};

// A(n, W) * dU for the Euler flux in the outward direction n of the current
// cell and the perturbation dU of the neighbour.  Same analytic Jacobian as
// the LU-SGS solver (kept in step with s5_steady.cpp).
Delta flux_jacobian(const Prim& w, const double n[3], const Gas& gas,
                    const Delta& d) {
  const double inv = 1.0 / w.rho;
  const double du = (d.mx - w.u * d.rho) * inv;
  const double dv = (d.my - w.v * d.rho) * inv;
  const double dw = (d.mz - w.w * d.rho) * inv;
  const double dun = du * n[0] + dv * n[1] + dw * n[2];
  const double q2 = w.u * w.u + w.v * w.v + w.w * w.w;
  const double dp = (gas.gamma - 1.0) *
                    (d.E - (w.u * d.mx + w.v * d.my + w.w * d.mz) +
                     0.5 * q2 * d.rho);
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double E = w.p / (gas.gamma - 1.0) + 0.5 * w.rho * q2;
  const double H = (E + w.p) / w.rho;
  Delta f;
  f.rho = w.rho * dun + un * d.rho;
  f.mx = un * d.mx + w.rho * w.u * dun + n[0] * dp;
  f.my = un * d.my + w.rho * w.v * dun + n[1] * dp;
  f.mz = un * d.mz + w.rho * w.w * dun + n[2] * dp;
  f.E = un * d.E + H * w.rho * dun + un * dp;
  return f;
}

// Dense 5x5 helpers for the wall-normal line preconditioner.
using M5 = newton_detail::M5;  // row-major, m[r*5+c]

inline void m5_zero(M5& m) { m.fill(0.0); }
inline void m5_identity(M5& m) {
  m.fill(0.0);
  for (int i = 0; i < 5; ++i) m[static_cast<std::size_t>(i * 5 + i)] = 1.0;
}
inline void m5_axpy(double a, const M5& x, M5& y) {
  for (std::size_t i = 0; i < 25; ++i) y[i] += a * x[i];
}
inline void m5_mul(const M5& a, const M5& b, M5& c) {
  M5 t{};
  for (int r = 0; r < 5; ++r)
    for (int k = 0; k < 5; ++k) {
      const double aik = a[static_cast<std::size_t>(r * 5 + k)];
      if (aik == 0.0) continue;
      for (int col = 0; col < 5; ++col)
        t[static_cast<std::size_t>(r * 5 + col)] +=
            aik * b[static_cast<std::size_t>(k * 5 + col)];
    }
  c = t;
}
inline void m5_vec(const M5& a, const double* v, double* o) {
  for (int r = 0; r < 5; ++r) {
    double s = 0.0;
    for (int k = 0; k < 5; ++k) s += a[static_cast<std::size_t>(r * 5 + k)] * v[k];
    o[r] = s;
  }
}
// Solve a x = b (a, b copied) by Gaussian elimination with partial pivoting.
inline bool m5_solve(const M5& a_in, const double* b_in, double* x) {
  M5 a = a_in;
  double rhs[5];
  for (int i = 0; i < 5; ++i) rhs[i] = b_in[i];
  for (int col = 0; col < 5; ++col) {
    int piv = col;
    double best = std::fabs(a[static_cast<std::size_t>(col * 5 + col)]);
    for (int r = col + 1; r < 5; ++r) {
      const double v = std::fabs(a[static_cast<std::size_t>(r * 5 + col)]);
      if (v > best) {
        best = v;
        piv = r;
      }
    }
    if (!(best > 0.0)) return false;
    if (piv != col) {
      for (int k = 0; k < 5; ++k)
        std::swap(a[static_cast<std::size_t>(col * 5 + k)],
                  a[static_cast<std::size_t>(piv * 5 + k)]);
      std::swap(rhs[col], rhs[piv]);
    }
    const double d = a[static_cast<std::size_t>(col * 5 + col)];
    for (int r = col + 1; r < 5; ++r) {
      const double f = a[static_cast<std::size_t>(r * 5 + col)] / d;
      if (f == 0.0) continue;
      for (int k = col; k < 5; ++k)
        a[static_cast<std::size_t>(r * 5 + k)] -=
            f * a[static_cast<std::size_t>(col * 5 + k)];
      rhs[r] -= f * rhs[col];
    }
  }
  for (int i = 4; i >= 0; --i) {
    double s = rhs[i];
    for (int k = i + 1; k < 5; ++k)
      s -= a[static_cast<std::size_t>(i * 5 + k)] * x[k];
    x[i] = s / a[static_cast<std::size_t>(i * 5 + i)];
  }
  return true;
}
inline bool m5_inverse(const M5& a, M5& inv) {
  double col[5];
  for (int k = 0; k < 5; ++k) {
    double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    e[k] = 1.0;
    if (!m5_solve(a, e, col)) return false;
    for (int r = 0; r < 5; ++r) inv[static_cast<std::size_t>(r * 5 + k)] = col[r];
  }
  return true;
}
// Matrix of the convective flux Jacobian at w with outward normal n.
inline void jac_matrix(const Prim& w, const double n[3], const Gas& gas, M5& m) {
  for (int k = 0; k < 5; ++k) {
    Delta e;
    e.rho = e.mx = e.my = e.mz = e.E = 0.0;
    if (k == 0) e.rho = 1.0;
    else if (k == 1) e.mx = 1.0;
    else if (k == 2) e.my = 1.0;
    else if (k == 3) e.mz = 1.0;
    else e.E = 1.0;
    const Delta f = flux_jacobian(w, n, gas, e);
    m[static_cast<std::size_t>(0 * 5 + k)] = f.rho;
    m[static_cast<std::size_t>(1 * 5 + k)] = f.mx;
    m[static_cast<std::size_t>(2 * 5 + k)] = f.my;
    m[static_cast<std::size_t>(3 * 5 + k)] = f.mz;
    m[static_cast<std::size_t>(4 * 5 + k)] = f.E;
  }
}

// Assemble the 5x5 convective + viscous off-diagonal block
// A^- = 0.5*(A(w_nb, no)*area - omega*lc*I) - lv*I.
inline void compute_off_diag_block(const Prim& w_nb, const double no[3],
                                   double area, double lc_f, double lv_f,
                                   double omega, const Gas& gas, M5& T) {
  M5 M;
  jac_matrix(w_nb, no, gas, M);
  for (std::size_t q = 0; q < 25; ++q) T[q] = 0.5 * area * M[q];
  const double off_shift = -(0.5 * omega * lc_f + lv_f);
  for (int r = 0; r < 5; ++r)
    T[static_cast<std::size_t>(r * 5 + r)] += off_shift;
}

// LU-SGS approximate inverse used as the Krylov right preconditioner:
//   M^-1 = (D + L)^-1 D (D + U)^-1
// with the exact split A^pm = 0.5(A +/- omega*lambda_c I) and the scalar
// diagonal D = 0.5*omega*sum(lambda_c) + sum(lambda_v).  This captures the
// stiff wall-normal coupling that a point-Jacobi preconditioner cannot.
struct Lusgs {
  std::vector<Prim> prim;
  std::vector<double> lc, lv, diag, diag_inv;
  std::vector<M5> bdiag, bdiag_inv;  // 5x5 block-Jacobi diagonal and inverse
  std::vector<M5> line_K, line_U, line_Bp_inv;  // column-major [i * ny + j]
  std::vector<M5> line_Lx, line_Ux;             // streamwise off-diag blocks
  std::vector<char> line_ok;
  mutable std::vector<std::array<double, 5>> line_work;
  mutable std::vector<double> line_rhs_scratch, line_sol_scratch;
  mutable std::vector<Delta> dstar_work, dcell_work;
  std::vector<M5> line_B_scratch, line_L_scratch, line_U_scratch;
  std::vector<std::vector<CellFace>> cf;
  double omega = 1.0;
  double ptc_diag = 0.0;
  int mode = 0;  // 0 = two sweeps, 1 = forward-only, 2 = backward-only
  int nx = 1, ny = 1;  // structured cell grid dims: cell c = i + nx*j
  bool line_sgs = true;
  bool low_mach = true;
  double lm_mcut = 0.05;

  void build(const Mesh& mesh, const Gas& gas,
             const std::vector<s2::Conservative>& u,
             double ptc_diag_in = 0.0, bool build_line = true) {
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    const std::size_t nf = mesh.faces.size();
    ptc_diag = ptc_diag_in;
    gas_ref = &gas;
    if (mesh_ref != &mesh) {
      mesh_ref = &mesh;
      cf.assign(nc, {});
      for (std::size_t fi = 0; fi < nf; ++fi) {
        const s2::FaceGeometry& f = mesh.faces[fi];
        if (f.neighbour >= 0) {
          const std::size_t a = static_cast<std::size_t>(f.owner);
          const std::size_t b = static_cast<std::size_t>(f.neighbour);
          cf[a].push_back(CellFace{static_cast<int>(fi),
                                   static_cast<int>(f.neighbour), false});
          cf[b].push_back(
              CellFace{static_cast<int>(fi), static_cast<int>(f.owner), true});
        } else {
          const std::size_t a = static_cast<std::size_t>(f.owner);
          cf[a].push_back(CellFace{static_cast<int>(fi), -1, false});
        }
      }
      // Infer the structured cell grid (c = i + nx*j) from the y-centroids:
      // count how many cells share the minimum y-centroid (that is nx), then
      // ny = nc/nx.  The flat-plate mesh is a single structured quad layer.
      nx = 1;
      ny = 1;
      if (nc > 0) {
        double ymin = mesh.centroid[1];
        double ymax = ymin;
        for (std::size_t c = 0; c < nc; ++c) {
          ymin = std::fmin(ymin, mesh.centroid[3 * c + 1]);
          ymax = std::fmax(ymax, mesh.centroid[3 * c + 1]);
        }
        const double tol = 1e-9 * std::fmax(1.0, ymax - ymin);
        int count = 0;
        for (std::size_t c = 0; c < nc; ++c)
          if (std::fabs(mesh.centroid[3 * c + 1] - ymin) <= tol) ++count;
        if (count > 0 && nc % static_cast<std::size_t>(count) == 0) {
          nx = count;
          ny = static_cast<int>(nc / static_cast<std::size_t>(count));
        }
        if (std::getenv("S5_NEWTON_DEBUG"))
          std::fprintf(stderr, "  Lusgs grid inferred %dx%d (nc=%lld)\n", nx,
                       ny, mesh.n_cells);
      }
    }

    prim.resize(nc);
    for (std::size_t c = 0; c < nc; ++c)
      prim[c] = detail::to_primitive(u[c], gas);
    dstar_work.resize(nc);
    dcell_work.resize(nc);

    lc.assign(nf, 0.0);
    lv.assign(nf, 0.0);
    for (std::size_t fi = 0; fi < nf; ++fi) {
      const s2::FaceGeometry& f = mesh.faces[fi];
      const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
      const std::size_t a = static_cast<std::size_t>(f.owner);
      const Prim& wa = prim[a];
      double wave =
          std::fabs(wa.u * n[0] + wa.v * n[1] + wa.w * n[2]) + wa.a;
      double rho_min = wa.rho;
      if (f.neighbour >= 0) {
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        const Prim& wb = prim[b];
        wave = std::fmax(wave, std::fabs(wb.u * n[0] + wb.v * n[1] +
                                         wb.w * n[2]) +
                                  wb.a);
        rho_min = std::fmin(rho_min, wb.rho);
      }
      const double nu = gas.mu / rho_min;
      const double alpha = gas.kappa / (rho_min * gas.cp());
      // Per-face thickness V/A, not the global minimum cell size; and the
      // thermal part carries gamma (energy equation), matching
      // max(4/3, gamma/Pr) * nu.
      const double visc =
          std::fmax(4.0 / 3.0 * nu, gas.gamma * alpha) * f.area / mesh.volume[a];
      lc[fi] = wave * f.area;
      lv[fi] = visc * f.area;
    }
    diag.assign(nc, 0.0);
    diag_inv.assign(nc, 1.0);
    double dm = 1.0;  // D = 0.5*dm*sumc + sumv; dm=1 reproduces the exact
                      // first-order Jacobian for A^pm = 0.5(A +/- lambda_c I).
    if (const char* s = std::getenv("S5_NEWTON_DIAG_MULT")) {
      const double v = std::atof(s);
      if (v > 0.0) dm = v;
    }
    for (std::size_t c = 0; c < nc; ++c) {
      double sumc = 0.0, sumv = 0.0;
      for (const CellFace& e : cf[c]) {
        sumc += lc[static_cast<std::size_t>(e.face)];
        sumv += lv[static_cast<std::size_t>(e.face)];
      }
      diag[c] = 0.5 * dm * sumc + sumv;
      if (!(diag[c] > 0.0)) diag[c] = 1.0;
      diag_inv[c] = 1.0 / (diag[c] * (1.0 + ptc_diag));
    }

    // Block (5x5) Jacobi diagonal: assemble area-scaled A^+ = 0.5*(A*area +
    // lc*I) + lv*I per face plus the PTC diagonal shift (scaled by Weiss-Smith
    // low-Mach preconditioning matrix Gamma when enabled).
    bdiag.resize(nc);
    bdiag_inv.resize(nc);
    for (std::size_t c = 0; c < nc; ++c) {
      M5 dblk;
      m5_zero(dblk);
      double sumv = 0.0;
      for (const CellFace& e : cf[c]) {
        const std::size_t fi = static_cast<std::size_t>(e.face);
        const s2::FaceGeometry& f = mesh.faces[fi];
        const double sign =
            (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
        const double no[3] = {sign * f.s[0] / f.area, sign * f.s[1] / f.area,
                              sign * f.s[2] / f.area};
        M5 A;
        jac_matrix(prim[c], no, gas, A);
        const double ar = f.area;
        const double lam = dm * lc[fi];
        for (int r = 0; r < 5; ++r) {
          for (int q = 0; q < 5; ++q)
            dblk[static_cast<std::size_t>(r * 5 + q)] +=
                0.5 * ar * A[static_cast<std::size_t>(r * 5 + q)];
          dblk[static_cast<std::size_t>(r * 5 + r)] += 0.5 * lam;
        }
        sumv += lv[fi];
      }
      for (int r = 0; r < 5; ++r)
        dblk[static_cast<std::size_t>(r * 5 + r)] += sumv;
      if (ptc_diag > 0.0) {
        const double ptc_w = ptc_diag * diag[c];
        if (low_mach) {
          M5 gamma_mat;
          newton_detail::weiss_smith_gamma(prim[c].rho, prim[c].u, prim[c].v,
                                           prim[c].w, prim[c].p, gas.gamma,
                                           lm_mcut, gamma_mat);
          m5_axpy(ptc_w, gamma_mat, dblk);
        } else {
          for (int r = 0; r < 5; ++r)
            dblk[static_cast<std::size_t>(r * 5 + r)] += ptc_w;
        }
      }
      bdiag[c] = dblk;
      if (!m5_inverse(dblk, bdiag_inv[c])) {
        m5_zero(bdiag_inv[c]);
        for (int r = 0; r < 5; ++r)
          bdiag_inv[c][static_cast<std::size_t>(r * 5 + r)] = diag_inv[c];
      }
    }

    // Precompute and LU-factorize the wall-normal block-tridiagonal system
    // (and streamwise off-diagonal blocks for Line-SGS) once per Newton step
    // so GMRES iterations reuse cached matrices without allocations.
    if (build_line && nc > 0 && ny > 0 &&
        static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) == nc) {
      const std::size_t unx = static_cast<std::size_t>(nx);
      const std::size_t uny = static_cast<std::size_t>(ny);
      line_K.resize(nc);
      line_U.resize(nc);
      line_Bp_inv.resize(nc);
      if (line_sgs) {
        line_Lx.resize(nc);
        line_Ux.resize(nc);
        line_rhs_scratch.resize(uny * static_cast<std::size_t>(NV));
        line_sol_scratch.resize(uny * static_cast<std::size_t>(NV));
      } else {
        line_Lx.clear();
        line_Ux.clear();
      }
      line_ok.assign(unx, 0);
      line_work.resize(uny);
      line_B_scratch.resize(uny);
      line_L_scratch.resize(uny);
      line_U_scratch.resize(uny);
      for (int i = 0; i < nx; ++i) {
        const std::size_t col_off = static_cast<std::size_t>(i) * uny;
        for (int j = 0; j < ny; ++j) {
          const std::size_t uj = static_cast<std::size_t>(j);
          const std::size_t c =
              static_cast<std::size_t>(i) + unx * uj;
          line_B_scratch[uj] = bdiag[c];
          m5_zero(line_L_scratch[uj]);
          m5_zero(line_U_scratch[uj]);
          if (line_sgs) {
            m5_zero(line_Lx[col_off + uj]);
            m5_zero(line_Ux[col_off + uj]);
          }
          for (const CellFace& e : cf[c]) {
            if (e.other < 0) continue;
            const std::size_t fi = static_cast<std::size_t>(e.face);
            const s2::FaceGeometry& f = mesh.faces[fi];
            const double nx_ = f.s[0] / f.area, ny_ = f.s[1] / f.area;
            const bool is_wall_normal = std::fabs(ny_) > std::fabs(nx_);
            const bool is_streamwise = line_sgs && std::fabs(nx_) > std::fabs(ny_);
            if (!is_wall_normal && !is_streamwise) continue;
            const double sign =
                (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
            const double no[3] = {sign * nx_, sign * ny_,
                                  sign * f.s[2] / f.area};
            const std::size_t nb = static_cast<std::size_t>(e.other);
            M5 T;
            compute_off_diag_block(prim[nb], no, f.area, lc[fi], lv[fi], omega,
                                   gas, T);
            if (is_wall_normal) {
              if (e.other == static_cast<long long>(c) - nx)
                m5_axpy(1.0, T, line_L_scratch[uj]);
              else
                m5_axpy(1.0, T, line_U_scratch[uj]);
            } else {
              if (e.other == static_cast<long long>(c) - 1)
                m5_axpy(1.0, T, line_Lx[col_off + uj]);
              else if (e.other == static_cast<long long>(c) + 1)
                m5_axpy(1.0, T, line_Ux[col_off + uj]);
            }
          }
          line_U[col_off + uj] = line_U_scratch[uj];
        }
        line_ok[static_cast<std::size_t>(i)] =
            newton_detail::factor_block_tridiagonal(
                ny, line_B_scratch.data(), line_L_scratch.data(),
                line_U_scratch.data(), &line_K[col_off],
                &line_Bp_inv[col_off])
                ? 1
                : 0;
      }
    } else {
      line_ok.clear();
    }

    if (std::getenv("S5_NEWTON_DEBUG")) {
      double dmin = diag[0], dmax = diag[0];
      for (double d : diag) {
        dmin = std::fmin(dmin, d);
        dmax = std::fmax(dmax, d);
      }
      std::fprintf(stderr, "  Lusgs diag range [%.3g, %.3g] ratio=%.3g\n",
                   dmin, dmax, dmin > 0.0 ? dmax / dmin : -1.0);
    }
  }

  // Scalar (Jacobi) variant: only the cell diagonal is inverted.
  void apply_scalar(const Vec& rhs, Vec& out) const {
    const std::size_t nc = diag_inv.size();
    out.resize(rhs.size());
    for (std::size_t c = 0; c < nc; ++c) {
      const double inv = diag_inv[c];
      for (int k = 0; k < NV; ++k)
        out[NV * c + k] = rhs[NV * c + k] * inv;
    }
  }

  // Block (5x5) Jacobi variant: multiply by the stored inverse of the full
  // diagonal block, so the low-Mach pressure-density and momentum-energy
  // coupling inside the block is inverted exactly.
  void apply_block(const Vec& rhs, Vec& out) const {
    const std::size_t nc = bdiag_inv.size();
    out.resize(rhs.size());
    for (std::size_t c = 0; c < nc; ++c) {
      double o[5];
      m5_vec(bdiag_inv[c], &rhs[NV * c], o);
      for (int k = 0; k < NV; ++k) out[NV * c + k] = o[k];
    }
  }

  // Wall-normal line-implicit preconditioner (optionally wrapped in a
  // streamwise Symmetric Line Gauss-Seidel sweep when line_sgs is true).
  // Cells are ordered c = i + nx*j, so column i has stride NV*nx.
  void apply_line(const Vec& rhs, Vec& out) const {
    out.resize(rhs.size());
    const std::size_t nc = diag.size();
    if (nx <= 0 || ny <= 0 ||
        static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) != nc ||
        line_Bp_inv.size() != nc) {
      apply_block(rhs, out);
      return;
    }
    if (line_sgs && line_Lx.size() == nc && line_Ux.size() == nc) {
      newton_detail::apply_line_sgs(
          nx, ny, line_K.data(), line_U.data(), line_Bp_inv.data(),
          line_ok.data(), bdiag_inv.data(), line_Lx.data(), line_Ux.data(),
          rhs.data(), out.data(), line_rhs_scratch.data(),
          line_sol_scratch.data(), line_work.data());
      return;
    }
    const std::size_t unx = static_cast<std::size_t>(nx);
    const std::size_t uny = static_cast<std::size_t>(ny);
    const std::size_t stride = static_cast<std::size_t>(NV) * unx;
    for (int i = 0; i < nx; ++i) {
      const std::size_t ui = static_cast<std::size_t>(i);
      if (!line_ok[ui]) {
        for (int j = 0; j < ny; ++j) {
          const std::size_t c = ui + unx * static_cast<std::size_t>(j);
          double o[5];
          m5_vec(bdiag_inv[c], &rhs[NV * c], o);
          for (int k = 0; k < NV; ++k) out[NV * c + k] = o[k];
        }
        continue;
      }
      const std::size_t col_off = ui * uny;
      newton_detail::solve_block_tridiagonal(
          ny, &line_K[col_off], &line_U[col_off], &line_Bp_inv[col_off],
          &rhs[NV * ui], stride, &out[NV * ui], line_work.data());
    }
  }

  void apply(const Vec& rhs, Vec& out) const {
    const std::size_t nc = diag.size();
    dstar_work.resize(nc);
    dcell_work.resize(nc);
    for (std::size_t c = 0; c < nc; ++c) {
      Delta r;
      r.rho = rhs[NV * c + 0];
      r.mx = rhs[NV * c + 1];
      r.my = rhs[NV * c + 2];
      r.mz = rhs[NV * c + 3];
      r.E = rhs[NV * c + 4];
      for (const CellFace& e : cf[c]) {
        if (!e.lower || e.other < 0) continue;
        if (mode == 2) continue;  // backward-only: skip forward substitution
        const s2::FaceGeometry& f =
            mesh_ref->faces[static_cast<std::size_t>(e.face)];
        const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                             f.s[2] / f.area};
        const double sign =
            (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
        const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
        const std::size_t j = static_cast<std::size_t>(e.other);
        const Delta& dj = dstar_work[j];
        Delta F = flux_jacobian(prim[j], no, *gas_ref, dj);
        const double ar = f.area;
        F.rho *= ar;
        F.mx *= ar;
        F.my *= ar;
        F.mz *= ar;
        F.E *= ar;
        const double a = lc[static_cast<std::size_t>(e.face)];
        // Neighbour Jacobian A^- = 0.5(A - omega lambda_c I) for both sweeps
        // (Blazek 6.2).  The viscous spectral radius lambda_v lives only on the
        // DIAGONAL: putting -lambda_v on the off-diagonal (as a previous version
        // did) cancels the +lambda_v diagonal exactly (sum_v - sum_v = 0) and
        // integrates the stiff boundary-layer diffusion explicitly, which is
        // what made the sweep grow.  With it removed the cell has real viscous
        // diagonal dominance.
        r.rho -= 0.5 * (F.rho - omega * a * dj.rho);
        r.mx -= 0.5 * (F.mx - omega * a * dj.mx);
        r.my -= 0.5 * (F.my - omega * a * dj.my);
        r.mz -= 0.5 * (F.mz - omega * a * dj.mz);
        r.E -= 0.5 * (F.E - omega * a * dj.E);
      }
      const double inv = diag_inv[c];
      dstar_work[c].rho = r.rho * inv;
      dstar_work[c].mx = r.mx * inv;
      dstar_work[c].my = r.my * inv;
      dstar_work[c].mz = r.mz * inv;
      dstar_work[c].E = r.E * inv;
    }
    if (mode == 1) {  // forward-only: (D+L)^-1 rhs
      out.resize(rhs.size());
      for (std::size_t c = 0; c < nc; ++c) {
        out[NV * c + 0] = dstar_work[c].rho;
        out[NV * c + 1] = dstar_work[c].mx;
        out[NV * c + 2] = dstar_work[c].my;
        out[NV * c + 3] = dstar_work[c].mz;
        out[NV * c + 4] = dstar_work[c].E;
      }
      return;
    }
    for (std::size_t rev = nc; rev-- > 0;) {
      const std::size_t c = rev;
      Delta acc = dstar_work[c];
      for (const CellFace& e : cf[c]) {
        if (e.lower || e.other < 0) continue;
        const s2::FaceGeometry& f =
            mesh_ref->faces[static_cast<std::size_t>(e.face)];
        const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                             f.s[2] / f.area};
        const double sign =
            (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
        const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
        const std::size_t j = static_cast<std::size_t>(e.other);
        const Delta& dj = dcell_work[j];
        Delta F = flux_jacobian(prim[j], no, *gas_ref, dj);
        const double ar = f.area;
        F.rho *= ar;
        F.mx *= ar;
        F.my *= ar;
        F.mz *= ar;
        F.E *= ar;
        const double a = lc[static_cast<std::size_t>(e.face)];
        const double inv = diag_inv[c];
        acc.rho -= (0.5 * (F.rho - omega * a * dj.rho)) * inv;
        acc.mx -= (0.5 * (F.mx - omega * a * dj.mx)) * inv;
        acc.my -= (0.5 * (F.my - omega * a * dj.my)) * inv;
        acc.mz -= (0.5 * (F.mz - omega * a * dj.mz)) * inv;
        acc.E -= (0.5 * (F.E - omega * a * dj.E)) * inv;
      }
      dcell_work[c] = acc;
    }
    out.resize(rhs.size());
    for (std::size_t c = 0; c < nc; ++c) {
      out[NV * c + 0] = dcell_work[c].rho;
      out[NV * c + 1] = dcell_work[c].mx;
      out[NV * c + 2] = dcell_work[c].my;
      out[NV * c + 3] = dcell_work[c].mz;
      out[NV * c + 4] = dcell_work[c].E;
    }
  }

  const Mesh* mesh_ref = nullptr;
  const Gas* gas_ref = nullptr;
};

inline void givens(double a, double b, double* cs, double* sn) {
  const double r = std::sqrt(a * a + b * b);
  if (r == 0.0) {
    *cs = 1.0;
    *sn = 0.0;
  } else {
    *cs = a / r;
    *sn = b / r;
  }
}

// Restarted GMRES solving (J P^-1) y = b for y, then x = P^-1 y.
// matvec(v, out) applies J P^-1 v; papply(v, out) applies P^-1 v.
// Returns the number of matvec calls.
template <typename MatVec, typename PApply>
int gmres(const Vec& b, Vec& x, MatVec matvec, PApply papply, int max_iter,
          int restart, double tol) {
  const std::size_t n = b.size();
  const double beta0 = vnorm(b);
  x.assign(n, 0.0);
  if (beta0 == 0.0) return 0;
  Vec ysol(n, 0.0);
  Vec r = b;
  double beta = beta0;
  int used = 0;
  while (used < max_iter && beta > tol * beta0) {
    const int m = std::min(restart, max_iter - used);
    std::vector<Vec> V(static_cast<std::size_t>(m) + 1, Vec(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) V[0][i] = r[i] / beta;
    std::vector<std::vector<double>> H(
        static_cast<std::size_t>(m) + 1, std::vector<double>(m + 1, 0.0));
    std::vector<double> cs(m + 1, 0.0), sn(m + 1, 0.0), g(m + 2, 0.0);
    g[0] = beta;
    int k = 0;
    double res = beta;
    while (k < m && res > tol * beta0) {
      Vec w;
      matvec(V[static_cast<std::size_t>(k)], w);
      ++used;
      if (std::getenv("S5_GMRES_DEBUG") != nullptr && k < 3)
        std::fprintf(stderr, "  gmres k=%d |v|=%.3g |Jv|=%.3g |r|=%.3g\n", k,
                     vnorm(V[static_cast<std::size_t>(k)]), vnorm(w), beta);
      // Modified Gram-Schmidt with a tunable number of reorthogonalisation
      // passes (S5_NEWTON_REORTH, default 2).  On the stiff, highly non-normal
      // low-Mach operator one pass loses orthogonality within a few dozen
      // iterations and the Arnoldi residual estimate becomes bogus (estimated
      // ~1e-2 while the true residual stays ~1); extra passes cost only O(n*k).
      static const int reorth_passes = [] {
        const char* s = std::getenv("S5_NEWTON_REORTH");
        return s ? std::max(1, std::atoi(s)) : 2;
      }();
      for (int pass = 0; pass < reorth_passes; ++pass) {
        for (int i = 0; i <= k; ++i) {
          const double hi = dot(w, V[static_cast<std::size_t>(i)]);
          axpy(-hi, V[static_cast<std::size_t>(i)], w);
          if (pass == 0)
            H[static_cast<std::size_t>(i)][k] = hi;
          else
            H[static_cast<std::size_t>(i)][k] += hi;
        }
      }
      const double hn = vnorm(w);
      if (std::getenv("S5_GMRES_DEBUG") && k < 6)
        std::fprintf(stderr, "  gmres k=%d |Jv|=%.3g hn=%.3g\n", k,
                     vnorm(V[static_cast<std::size_t>(k)]), hn);
      H[static_cast<std::size_t>(k) + 1][k] = hn;
      if (hn > 0.0)
        for (std::size_t i = 0; i < n; ++i)
          V[static_cast<std::size_t>(k) + 1][i] = w[i] / hn;
      for (int i = 0; i < k; ++i) {
        const double t = cs[static_cast<std::size_t>(i)] *
                             H[static_cast<std::size_t>(i)][k] +
                         sn[static_cast<std::size_t>(i)] *
                             H[static_cast<std::size_t>(i) + 1][k];
        H[static_cast<std::size_t>(i) + 1][k] =
            -sn[static_cast<std::size_t>(i)] *
                 H[static_cast<std::size_t>(i)][k] +
            cs[static_cast<std::size_t>(i)] *
                H[static_cast<std::size_t>(i) + 1][k];
        H[static_cast<std::size_t>(i)][k] = t;
      }
      double c = 0.0, s = 0.0;
      givens(H[static_cast<std::size_t>(k)][k],
             H[static_cast<std::size_t>(k) + 1][k], &c, &s);
      cs[static_cast<std::size_t>(k)] = c;
      sn[static_cast<std::size_t>(k)] = s;
      H[static_cast<std::size_t>(k)][k] =
          c * H[static_cast<std::size_t>(k)][k] +
          s * H[static_cast<std::size_t>(k) + 1][k];
      H[static_cast<std::size_t>(k) + 1][k] = 0.0;
      g[static_cast<std::size_t>(k) + 1] =
          -s * g[static_cast<std::size_t>(k)];
      g[static_cast<std::size_t>(k)] = c * g[static_cast<std::size_t>(k)];
      res = std::fabs(g[static_cast<std::size_t>(k) + 1]);
      ++k;
      if (std::getenv("S5_GMRES_DEBUG") &&
          std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 2 && (k <= 12 || k % 25 == 0))
        std::fprintf(stderr, "  gmres k=%d res/b0=%.3g\n", k, res / beta0);
    }
    Vec y(static_cast<std::size_t>(k), 0.0);
    for (int i = k - 1; i >= 0; --i) {
      double s = g[static_cast<std::size_t>(i)];
      for (int j = i + 1; j < k; ++j)
        s -= H[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] *
             y[static_cast<std::size_t>(j)];
      y[static_cast<std::size_t>(i)] =
          s / H[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
    }
    for (int i = 0; i < k; ++i)
      axpy(y[static_cast<std::size_t>(i)], V[static_cast<std::size_t>(i)],
           ysol);
    // True residual of the preconditioned system b - J P^-1 y.
    matvec(ysol, r);
    for (std::size_t i = 0; i < n; ++i) r[i] = b[i] - r[i];
    beta = vnorm(r);
    ++used;
  }
  papply(ysol, x);
  return used;
}

}  // namespace

namespace newton_detail {
void add_ptc_diagonal(Vec& product, const Vec& physical_step,
                      const Vec& row_weight, const Vec& cell_diagonal,
                      double ptc_diag, std::size_t variables_per_cell) {
  if (!(ptc_diag > 0.0)) return;
  for (std::size_t cell = 0; cell < row_weight.size(); ++cell) {
    const double shift =
        row_weight[cell] * cell_diagonal[cell] * ptc_diag;
    for (std::size_t k = 0; k < variables_per_cell; ++k) {
      const std::size_t i = variables_per_cell * cell + k;
      product[i] += shift * physical_step[i];
    }
  }
}

double relative_system_residual(const Vec& rhs, Vec& scaled_jacobian_step,
                                const Vec& physical_step,
                                const Vec& row_weight,
                                const Vec& cell_diagonal, double ptc_diag,
                                std::size_t variables_per_cell) {
  add_ptc_diagonal(scaled_jacobian_step, physical_step, row_weight,
                   cell_diagonal, ptc_diag, variables_per_cell);
  double numerator = 0.0;
  double denominator = 0.0;
  for (std::size_t i = 0; i < rhs.size(); ++i) {
    const double residual = rhs[i] - scaled_jacobian_step[i];
    numerator += residual * residual;
    denominator += rhs[i] * rhs[i];
  }
  return denominator > 0.0 ? std::sqrt(numerator / denominator) : 0.0;
}

bool factor_block_tridiagonal(int ny, const M5* B, const M5* L, const M5* U,
                              M5* K_out, M5* Bp_inv_out) {
  if (ny <= 0) return false;
  M5 prev_Bp_inv{};
  for (int j = 0; j < ny; ++j) {
    M5 Bp = B[j];
    if (j > 0) {
      M5 K, KU;
      m5_mul(L[j], prev_Bp_inv, K);
      K_out[j] = K;
      m5_mul(K, U[j - 1], KU);
      m5_axpy(-1.0, KU, Bp);
    } else {
      m5_zero(K_out[0]);
    }
    M5 Bp_inv;
    if (!m5_inverse(Bp, Bp_inv)) return false;
    Bp_inv_out[j] = Bp_inv;
    prev_Bp_inv = Bp_inv;
  }
  return true;
}

void solve_block_tridiagonal(int ny, const M5* K, const M5* U,
                             const M5* Bp_inv, const double* rhs,
                             std::size_t stride, double* out,
                             std::array<double, 5>* work) {
  if (ny <= 0) return;
  for (int k = 0; k < NV; ++k) work[0][static_cast<std::size_t>(k)] = rhs[k];
  for (int j = 1; j < ny; ++j) {
    double tmp[5];
    m5_vec(K[j], work[j - 1].data(), tmp);
    const double* rj = rhs + static_cast<std::size_t>(j) * stride;
    for (int k = 0; k < NV; ++k)
      work[j][static_cast<std::size_t>(k)] = rj[k] - tmp[k];
  }
  double xnext[5];
  m5_vec(Bp_inv[ny - 1], work[ny - 1].data(), xnext);
  {
    double* o_last = out + static_cast<std::size_t>(ny - 1) * stride;
    for (int k = 0; k < NV; ++k) o_last[k] = xnext[k];
  }
  for (int j = ny - 2; j >= 0; --j) {
    double ubx[5], rhs2[5], xj[5];
    m5_vec(U[j], xnext, ubx);
    for (int k = 0; k < NV; ++k)
      rhs2[k] = work[j][static_cast<std::size_t>(k)] - ubx[k];
    m5_vec(Bp_inv[j], rhs2, xj);
    double* oj = out + static_cast<std::size_t>(j) * stride;
    for (int k = 0; k < NV; ++k) {
      oj[k] = xj[k];
      xnext[k] = xj[k];
    }
  }
}

void apply_line_sgs(int nx, int ny, const M5* line_K, const M5* line_U,
                    const M5* line_Bp_inv, const char* line_ok,
                    const M5* bdiag_inv, const M5* line_Lx, const M5* line_Ux,
                    const double* rhs, double* out, double* line_rhs_scratch,
                    double* line_sol_scratch,
                    std::array<double, 5>* line_work) {
  if (nx <= 0 || ny <= 0) return;
  const std::size_t unx = static_cast<std::size_t>(nx);
  const std::size_t uny = static_cast<std::size_t>(ny);
  auto solve_col = [&](int i, const double* col_rhs, double* col_out) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    if (line_ok[ui]) {
      solve_block_tridiagonal(ny, &line_K[col_off], &line_U[col_off],
                              &line_Bp_inv[col_off], col_rhs, NV, col_out,
                              line_work);
    } else {
      for (int j = 0; j < ny; ++j) {
        const std::size_t uj = static_cast<std::size_t>(j);
        const std::size_t c = ui + unx * uj;
        m5_vec(bdiag_inv[c], &col_rhs[NV * uj], &col_out[NV * uj]);
      }
    }
  };

  // Forward sweep (i = 0 .. nx-1): solve (D_x + L_x) x^* = rhs.
  for (int i = 0; i < nx; ++i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      const double* rj = &rhs[NV * c];
      double* dst = &line_rhs_scratch[NV * uj];
      if (i > 0) {
        double tmp[5];
        const std::size_t c_prev = (ui - 1) + unx * uj;
        m5_vec(line_Lx[col_off + uj], &out[NV * c_prev], tmp);
        for (int k = 0; k < NV; ++k) dst[k] = rj[k] - tmp[k];
      } else {
        for (int k = 0; k < NV; ++k) dst[k] = rj[k];
      }
    }
    solve_col(i, line_rhs_scratch, line_sol_scratch);
    for (int j = 0; j < ny; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k)
        out[NV * c + k] = line_sol_scratch[NV * uj + k];
    }
  }

  // Backward sweep (i = nx-2 .. 0): solve (D_x + U_x) x = D_x x^* via
  // x_i = x^*_i - D_{x,i}^-1 (U_{x,i} x_{i+1}), since x_{nx-1} = x^*_{nx-1}.
  for (int i = nx - 2; i >= 0; --i) {
    const std::size_t ui = static_cast<std::size_t>(i);
    const std::size_t col_off = ui * uny;
    for (int j = 0; j < ny; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c_next = (ui + 1) + unx * uj;
      m5_vec(line_Ux[col_off + uj], &out[NV * c_next],
             &line_rhs_scratch[NV * uj]);
    }
    solve_col(i, line_rhs_scratch, line_sol_scratch);
    for (int j = 0; j < ny; ++j) {
      const std::size_t uj = static_cast<std::size_t>(j);
      const std::size_t c = ui + unx * uj;
      for (int k = 0; k < NV; ++k)
        out[NV * c + k] -= line_sol_scratch[NV * uj + k];
    }
  }
}

double ser_next_cfl(double residual0, double norm, double prev_norm,
                    double cfl0, double last_alpha, double& damping,
                    double power, double cfl_max, double prev_cfl,
                    double last_lin_res, double max_growth) {
  (void)last_lin_res;  // never reduce CFL solely due to high linear residual
  if (!(cfl0 > 0.0)) return 0.0;
  if (norm > prev_norm) {
    damping = std::fmax(0.1, damping * 0.25);
  } else if (last_alpha >= 0.5 && norm < 0.8 * prev_norm) {
    damping = std::fmin(1.0, damping * 1.25);
  }
  const double ratio = residual0 / std::fmax(norm, 1e-300);
  double cfl = std::fmax(damping * cfl0, damping * cfl0 * std::pow(ratio, power));
  if (prev_cfl > 0.0) {
    if (last_alpha < 0.25) {
      // Preserve prev_cfl on damped line-search steps; only !admissible lowers CFL.
      cfl = prev_cfl;
    } else {
      if (norm < prev_norm && prev_norm > 0.0) {
        const double grown =
            prev_cfl * std::pow(prev_norm / std::fmax(norm, 1e-300), power);
        cfl = std::fmax(cfl, grown);
      }
      // Maintain at least prev_cfl; CFL is only lowered on !admissible failure.
      cfl = std::fmax(prev_cfl, cfl);
      if (max_growth > 0.0)
        cfl = std::fmin(cfl, max_growth * prev_cfl);
    }
  }
  const double cfl_floor =
      std::fmin(cfl_max, std::fmax(std::fmin(cfl0, 2.0), 0.1 * cfl0));
  return std::fmin(cfl_max, std::fmax(cfl_floor, cfl));
}

double eisenstat_walker_eta(double norm, double prev_norm, double gamma,
                            double alpha_ew, double eta_min, double eta_max) {
  if (!(prev_norm > 0.0) || !(norm >= 0.0) || !std::isfinite(norm) ||
      !std::isfinite(prev_norm))
    return eta_max;
  const double ratio = norm / prev_norm;
  const double eta = gamma * std::pow(ratio, alpha_ew);
  return std::fmin(eta_max, std::fmax(eta_min, eta));
}

void weiss_smith_gamma(double rho, double u, double v, double w, double p,
                       double gamma, double m_cut, M5& out) {
  m5_identity(out);
  if (!(rho > 0.0) || !(p > 0.0) || !(gamma > 1.0)) return;
  const double q2 = u * u + v * v + w * w;
  const double a2 = gamma * p / rho;
  const double a = std::sqrt(a2);
  const double umag = std::sqrt(q2);
  const double cut = std::fmax(0.0, m_cut);
  const double ur = std::fmin(a, std::fmax(umag, cut * a));
  if (!(ur > 0.0) || ur >= a) return;  // M >= 1 limit: Gamma = I

  // Conservative-space Weiss-Smith preconditioning matrix:
  // Gamma = (dU/dQ) Gamma_q (dQ/dU) = I + (1/ur^2 - 1/a^2) * r * grad_U(p)^T,
  // where r = (1, u, v, w, H)^T and grad_U(p) = (gamma-1)*(q^2/2, -u, -v, -w, 1).
  const double H = a2 / (gamma - 1.0) + 0.5 * q2;
  const double beta = 1.0 / (ur * ur) - 1.0 / a2;
  const double r[5] = {1.0, u, v, w, H};
  const double gp[5] = {(gamma - 1.0) * 0.5 * q2, -(gamma - 1.0) * u,
                        -(gamma - 1.0) * v, -(gamma - 1.0) * w, gamma - 1.0};
  for (int row = 0; row < 5; ++row)
    for (int col = 0; col < 5; ++col)
      out[static_cast<std::size_t>(row * 5 + col)] += beta * r[row] * gp[col];
}
}  // namespace newton_detail

// Single-level overload: no coarse-grid hierarchy.
StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const StepControl& control, s2::Diagnostics& diag) {
  return steady_newton(states, op, std::vector<GridLevel>{}, control, diag);
}

StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const std::vector<GridLevel>& levels,
                         const StepControl& control, s2::Diagnostics& diag) {
  (void)levels;
  const Mesh& mesh = op.mesh();
  const Gas& gas = op.gas();
  const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
  StepReport rep;
  rep.dt_min = 0.0;
  rep.dt_max = 0.0;

  std::vector<s2::Flux> R = op.residual(states, diag);
  rep.residual0 = residual_norm(mesh, R);
  rep.residual_final = rep.residual0;
  if (rep.residual0 == 0.0) {
    rep.converged = true;
    return rep;
  }

  auto env_bool = [](const char* name, bool def) {
    if (const char* s = std::getenv(name)) return std::atoi(s) != 0;
    return def;
  };

  const char* dbg = std::getenv("S5_NEWTON_DEBUG");
  const long long dbg_every = dbg ? std::atoi(dbg) : 0;
  int gmres_restart = 360;
  int gmres_max = 360;
  double gmres_tol = 1e-3;
  if (const char* s = std::getenv("S5_NEWTON_GMRES"))
    gmres_restart = std::max(2, std::atoi(s));
  if (const char* s = std::getenv("S5_NEWTON_GMRES_MAX"))
    gmres_max = std::max(1, std::atoi(s));
  if (const char* s = std::getenv("S5_NEWTON_GMRES_TOL"))
    gmres_tol = std::atof(s);
  const bool use_ew = env_bool("S5_NEWTON_EW", true);
  int cd_mode = -1;  // -1: hybrid auto, 0: forward only, 1: central always
  if (const char* s = std::getenv("S5_NEWTON_CD")) {
    if (std::strcmp(s, "0") == 0)
      cd_mode = 0;
    else if (std::strcmp(s, "auto") == 0 || std::strcmp(s, "-1") == 0)
      cd_mode = -1;
    else
      cd_mode = (std::atoi(s) != 0) ? 1 : 0;
  }
  double eps_rel_fd = 1e-7;
  double eps_rel_cd = 5e-6;
  if (const char* s = std::getenv("S5_NEWTON_EPS")) {
    eps_rel_fd = std::atof(s);
    eps_rel_cd = eps_rel_fd;
  }
  // Pseudo-transient continuation: add diag/CFL to the Newton matrix, with
  // CFL grown by switched evolution relaxation (SER) as the residual falls.
  // S5_NEWTON_PTCFIX overrides SER with fixed CFL.
  double ptc_cfl0 = 15.0;
  if (const char* s = std::getenv("S5_NEWTON_PTC")) {
    const double v = std::atof(s);
    ptc_cfl0 = (v > 0.0) ? v : 0.0;
  }
  double ser_power = 1.5;
  if (const char* s = std::getenv("S5_NEWTON_SER_POW")) {
    const double v = std::atof(s);
    if (v > 0.0) ser_power = v;
  }
  double ptc_fix = 0.0;
  if (const char* s = std::getenv("S5_NEWTON_PTCFIX")) {
    const double v = std::atof(s);
    if (v > 0.0) ptc_fix = v;
  }

  // Per-component scales for the finite-difference perturbation.
  double scale[NV] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (const s2::Conservative& c : states) {
    const double u[NV] = {c.rho, c.rho_u, c.rho_v, c.rho_w, c.rho_E};
    for (int k = 0; k < NV; ++k) scale[k] = std::fmax(scale[k], std::fabs(u[k]));
  }
  for (int k = 0; k < NV; ++k)
    if (!(scale[k] > 0.0)) scale[k] = 1.0;

  const int precond = std::getenv("S5_NEWTON_PRECOND")
                          ? std::atoi(std::getenv("S5_NEWTON_PRECOND"))
                          : 5;
  std::vector<double> row_w(nc);
  for (std::size_t c = 0; c < nc; ++c)
    row_w[c] = std::sqrt(mesh.inv_volume[c]);
  Lusgs pre;
  pre.mode = (precond == 3) ? 1 : ((precond == 4) ? 2 : 0);
  pre.line_sgs = env_bool("S5_NEWTON_LINE_SGS", true);
  pre.low_mach = env_bool("S5_NEWTON_LM", true);
  if (const char* s = std::getenv("S5_NEWTON_LM_MCUT")) {
    const double v = std::atof(s);
    if (v >= 0.0) pre.lm_mcut = v;
  }

  double norm = rep.residual0;
  double prev_norm = rep.residual0;
  double last_alpha = 1.0;
  double ser_damping = 1.0;
  double prev_cfl = 0.0;
  double cfl_override = 0.0;
  double last_lin_res = 0.0;
  int consecutive_rejects = 0;
  bool force_cd_retry = false;
  constexpr int max_rejects = 5;
  const auto t_begin = std::chrono::steady_clock::now();
  while (rep.steps < control.max_steps) {
    // Pseudo-transient diagonal: coefficient diag/CFL (unscaled equation).
    double cfl_used = 0.0;
    double ptc_diag = 0.0;
    if (ptc_fix > 0.0) {
      cfl_used = ptc_fix;
      ptc_diag = 1.0 / ptc_fix;
    } else if (ptc_cfl0 > 0.0) {
      if (cfl_override > 0.0) {
        cfl_used = cfl_override;
        cfl_override = 0.0;
      } else {
        cfl_used = newton_detail::ser_next_cfl(
            rep.residual0, norm, prev_norm, ptc_cfl0, last_alpha, ser_damping,
            ser_power, 1e12, prev_cfl, last_lin_res, 2.0);
      }
      ptc_diag = (cfl_used > 0.0) ? (1.0 / cfl_used) : 0.0;
    }

    pre.build(mesh, gas, states, ptc_diag, precond == 5);

    Vec rbase;
    pack_flux(R, rbase);
    Vec b(rbase.size());
    for (std::size_t c = 0; c < nc; ++c)
      for (int k = 0; k < NV; ++k)
        b[NV * c + k] = -rbase[NV * c + k] * row_w[c];

    auto papply = [&](const Vec& v, Vec& out) {
      newton_detail::apply_newton_preconditioner(
          precond, v, out, row_w, scale, NV,
          [&](const Vec& rhs, Vec& result) { pre.apply_scalar(rhs, result); },
          [&](const Vec& rhs, Vec& result) { pre.apply_block(rhs, result); },
          [&](const Vec& rhs, Vec& result) { pre.apply(rhs, result); },
          [&](const Vec& rhs, Vec& result) { pre.apply_line(rhs, result); });
    };

    const bool use_cd =
        (cd_mode == 1) || force_cd_retry ||
        (cd_mode < 0 &&
         ((norm / rep.residual0) < 1e-6 || last_lin_res > 0.5));
    const double step_eps_rel = use_cd ? eps_rel_cd : eps_rel_fd;

    // Shared directional-derivative helper computing S J dir (without PTC).
    s2::Diagnostics probe_diag;
    auto eval_j_dir = [&](const Vec& dir, Vec& out, double* used_eps) -> bool {
      double amax = 0.0;
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k)
          amax = std::fmax(amax, std::fabs(dir[NV * c + k]) / scale[k]);
      if (amax == 0.0) {
        out.assign(dir.size(), 0.0);
        if (used_eps) *used_eps = 0.0;
        return true;
      }
      double eps = step_eps_rel / amax;
      std::vector<s2::Conservative> trial_p, trial_m;
      Vec rp, rm;
      for (int attempt = 0; attempt < 8; ++attempt) {
        add_direction(states, eps, dir, trial_p);
        std::vector<s2::Flux> Rp;
        try {
          Rp = op.residual(trial_p, probe_diag);
        } catch (const S5Error& e) {
          if (attempt == 7)
            std::fprintf(stderr, "    FD fail (S5): %s eps=%.3g\n", e.what(),
                         eps);
          eps *= 0.25;
          continue;
        } catch (const s3::S3Error& e) {
          if (attempt == 7)
            std::fprintf(stderr, "    FD fail (S3): %s ctx=%s eps=%.3g\n",
                         e.what(), e.context.c_str(), eps);
          eps *= 0.25;
          continue;
        }
        pack_flux(Rp, rp);
        if (use_cd) {
          add_direction(states, -eps, dir, trial_m);
          try {
            std::vector<s2::Flux> Rm = op.residual(trial_m, probe_diag);
            pack_flux(Rm, rm);
            out.resize(rp.size());
            const double inv_2eps = 0.5 / eps;
            for (std::size_t i = 0; i < rp.size(); ++i)
              out[i] = (rp[i] - rm[i]) * inv_2eps * row_w[i / NV];
            if (used_eps) *used_eps = eps;
            return true;
          } catch (const S5Error&) {
            if (attempt < 7) {
              eps *= 0.25;
              continue;
            }
          } catch (const s3::S3Error&) {
            if (attempt < 7) {
              eps *= 0.25;
              continue;
            }
          }
        }
        out.resize(rp.size());
        for (std::size_t i = 0; i < rp.size(); ++i)
          out[i] = (rp[i] - rbase[i]) / eps * row_w[i / NV];
        if (used_eps) *used_eps = eps;
        return true;
      }
      out.assign(dir.size(), 0.0);
      return false;
    };

    // Right-preconditioned product of the row-scaled PTC system. For
    // dx = D P^-1 v, matvec computes S (J + ptc_diag * diag) dx.
    auto matvec = [&](const Vec& v, Vec& out) {
      Vec pv;
      papply(v, pv);
      Vec dxx(pv.size());
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k)
          dxx[NV * c + k] = scale[k] * pv[NV * c + k];
      double eps = 0.0;
      if (!eval_j_dir(dxx, out, &eps)) return;
      s5::newton_detail::add_ptc_diagonal(
          out, dxx, row_w, pre.diag, ptc_diag, NV);
      if (std::getenv("S5_GMRES_DEBUG") &&
          std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 4 && eps > 0.0) {
        const double eps2 = 0.1 * eps;
        std::vector<s2::Conservative> t2;
        add_direction(states, eps2, dxx, t2);
        try {
          std::vector<s2::Flux> R2 = op.residual(t2, probe_diag);
          Vec r2;
          pack_flux(R2, r2);
          double num = 0.0, den = 0.0;
          for (std::size_t i = 0; i < r2.size(); ++i) {
            const double d = (r2[i] - rbase[i]) / eps2 - out[i];
            num += d * d;
            den += out[i] * out[i];
          }
          std::fprintf(stderr, "    FD check eps2=eps/10 rel=%.3g\n",
                       den > 0.0 ? std::sqrt(num / den) : 0.0);
        } catch (const S5Error&) {
        } catch (const s3::S3Error&) {
        }
      }
      if (std::getenv("S5_GMRES_DEBUG") &&
          std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 3)
        std::fprintf(stderr, "    |v|=%.3g |Pv|=%.3g |Jpv|=%.3g eps=%.3g\n",
                     vnorm(v), vnorm(pv), vnorm(out), eps);
    };
    Vec dx;
    if (std::getenv("S5_GMRES_DEBUG") &&
        std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 6) {
      Vec v0(NV * nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        v0[NV * c + 0] = 0.11 * std::sin(0.37 * static_cast<double>(c));
        v0[NV * c + 1] = 0.09 * std::cos(0.23 * static_cast<double>(c));
        v0[NV * c + 2] = 0.07 * std::sin(0.41 * static_cast<double>(c));
        v0[NV * c + 3] = 0.0;
        v0[NV * c + 4] = 0.13 * std::cos(0.31 * static_cast<double>(c));
      }
      Vec v2(NV * nc, 0.0);
      for (std::size_t i = 0; i < v2.size(); ++i) v2[i] = 2.0 * v0[i];
      Vec p0, p2;
      matvec(v0, p0);
      matvec(v2, p2);
      double num = 0.0, den = 0.0;
      for (std::size_t i = 0; i < p0.size(); ++i) {
        const double d = p2[i] - 2.0 * p0[i];
        num += d * d;
        den += p0[i] * p0[i];
      }
      std::fprintf(stderr, "  linearity |J(2v)-2J(v)|/|J(v)|=%.3g\n",
                   den > 0.0 ? std::sqrt(num / den) : 0.0);
    }
    if (std::getenv("S5_GMRES_DEBUG") &&
        std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 5) {
      const char* names[5] = {"rho", "rho_u", "rho_v", "rho_w", "rho_E"};
      for (int k = 0; k < NV; ++k) {
        Vec d(NV * nc, 0.0);
        for (std::size_t c = 0; c < nc; ++c) d[NV * c + k] = 1.0;
        const double cosb = dot(d, b) / (vnorm(d) * vnorm(b));
        std::fprintf(stderr, "  null probe %-5s cos(d,b)=%.4f\n", names[k], cosb);
      }
    }
    if (std::getenv("S5_GMRES_DEBUG") &&
        std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 7) {
      Vec ref(NV * nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        ref[NV * c + 0] = 0.11 * std::sin(0.37 * static_cast<double>(c));
        ref[NV * c + 1] = 0.09 * std::cos(0.23 * static_cast<double>(c));
        ref[NV * c + 2] = 0.07 * std::sin(0.41 * static_cast<double>(c));
        ref[NV * c + 4] = 0.13 * std::cos(0.31 * static_cast<double>(c));
      }
      if (std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 8) {
        Vec jb;
        const bool okb = eval_j_dir(b, jb, nullptr);
        std::fprintf(stderr, "  null(Jb) ||Jb||/||b||=%.4g netR/norm=[",
                     okb ? vnorm(jb) / vnorm(b) : -1.0);
        for (int k = 0; k < NV; ++k) {
          double s = 0.0;
          for (std::size_t c = 0; c < nc; ++c) {
            const double rk[5] = {R[c].mass, R[c].mx, R[c].my, R[c].mz,
                                  R[c].energy};
            s += rk[k];
          }
          std::fprintf(stderr, "%s%.3g", k ? "," : "", s / norm);
        }
        std::fprintf(stderr, "]\n");
      }
      Vec jr;
      eval_j_dir(ref, jr, nullptr);
      const double scalej = vnorm(jr) / vnorm(ref);
      const char* nm[5] = {"rho", "rho_u", "rho_v", "rho_w", "rho_E"};
      for (int k = 0; k < NV; ++k) {
        double mean = 0.0;
        for (std::size_t c = 0; c < nc; ++c) {
          const s2::Conservative& q = states[c];
          const double uq[5] = {q.rho, q.rho_u, q.rho_v, q.rho_w, q.rho_E};
          mean += uq[k];
        }
        mean /= static_cast<double>(nc);
        if (mean == 0.0) mean = scale[k];
        Vec v(NV * nc, 0.0);
        for (std::size_t c = 0; c < nc; ++c) v[NV * c + k] = mean;
        Vec jv;
        const bool ok = eval_j_dir(v, jv, nullptr);
        const double ratio =
            ok ? (vnorm(jv) / vnorm(v)) / scalej : -1.0;
        std::fprintf(stderr, "  Jvect %-5s ratio=%.4g ok=%d\n", nm[k], ratio,
                     static_cast<int>(ok));
      }
    }
    double step_tol = gmres_tol;
    if (use_ew) {
      step_tol = newton_detail::eisenstat_walker_eta(norm, prev_norm);
      if (last_alpha < 1.0 || norm > 0.7 * prev_norm ||
          consecutive_rejects > 0)
        step_tol = std::fmin(step_tol, gmres_tol);
    }
    const int iters = gmres(b, dx, matvec, papply, gmres_max, gmres_restart,
                            step_tol);
    // gmres returns the scaled increment u with dx_physical = D u.
    for (std::size_t c = 0; c < nc; ++c)
      for (int k = 0; k < NV; ++k) dx[NV * c + k] *= scale[k];

    // Achieved residual of the row-scaled PTC system, using one extra
    // Jacobian-vector product and the same diagonal shift as matvec.
    double lin_res = 0.0;
    double slope = 0.0;
    double cos_slope = 0.0;
    {
      Vec jdx(b.size(), 0.0);
      eval_j_dir(dx, jdx, nullptr);
      slope = -dot(b, jdx);
      const double bn = vnorm(b);
      const double jn = vnorm(jdx);
      cos_slope = (bn > 0.0 && jn > 0.0) ? (slope / (bn * jn)) : 0.0;
      lin_res = s5::newton_detail::relative_system_residual(
          b, jdx, dx, row_w, pre.diag, ptc_diag, NV);
    }
    if (std::getenv("S5_NEWTON_DEBUG"))
      std::fprintf(stderr,
                   "  linear res/b0 = %.3g  |dx|=%.3g  tol=%.3g  cd=%d\n",
                   lin_res, vnorm(dx), step_tol, static_cast<int>(use_cd));
    if (dbg_every >= 2)
      std::fprintf(stderr, "  cos_slope=%.4f slope=%.3g\n", cos_slope, slope);
    if (std::getenv("S5_NEWTON_DEBUG") &&
        std::atoi(std::getenv("S5_NEWTON_DEBUG")) >= 3) {
      struct E {
        double a;
        std::size_t i;
      };
      std::vector<E> ord;
      ord.reserve(dx.size());
      for (std::size_t i = 0; i < dx.size(); ++i)
        ord.push_back({std::fabs(dx[i] / scale[i % NV]), i});
      const std::size_t top = std::min<std::size_t>(8, ord.size());
      std::partial_sort(ord.begin(), ord.begin() + top, ord.end(),
                        [](const E& x, const E& y) { return x.a > y.a; });
      double s[5] = {0, 0, 0, 0, 0};
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k) s[k] += dx[NV * c + k] / scale[k];
      std::fprintf(stderr, "  dx top:");
      for (std::size_t j = 0; j < top; ++j)
        std::fprintf(stderr, " [c%zu,k%zu,%.2g]", ord[j].i / NV,
                     ord[j].i % NV, ord[j].a);
      std::fprintf(stderr, "  sum/sc=[%.3g %.3g %.3g %.3g %.3g]\n", s[0], s[1],
                   s[2], s[3], s[4]);
    }
    if (std::getenv("S5_NEWTON_DEBUG") &&
        std::atoi(std::getenv("S5_NEWTON_DEBUG")) >= 2) {
      double rmin = 1e300, pmin = 1e300, tmin = 1e300, bmax = 0.0, bsum = 0.0;
      for (std::size_t c = 0; c < nc; ++c) {
        const Prim w = detail::to_primitive(states[c], gas);
        rmin = std::fmin(rmin, w.rho);
        pmin = std::fmin(pmin, w.p);
        tmin = std::fmin(tmin, w.T);
      }
      for (std::size_t i = 0; i < b.size(); ++i) {
        bmax = std::fmax(bmax, std::fabs(b[i]));
        bsum += b[i] * b[i];
      }
      std::fprintf(stderr, "  state min rho=%.3g p=%.3g T=%.3g | bmax/rms=%.3g\n",
                   rmin, pmin, tmin,
                   bmax / std::sqrt(bsum / static_cast<double>(b.size())));
    }

    // If the PTC term rotated the step into a non-descent direction for ||S R||^2
    // (slope >= 0), skip line search and jump immediately to pure-Newton CFL.
    if (slope >= 0.0 && ptc_fix <= 0.0 && ptc_cfl0 > 0.0 && cfl_used < 1e8 &&
        consecutive_rejects < max_rejects) {
      ++consecutive_rejects;
      ser_damping = 1.0;
      cfl_override = 1e8;
      last_alpha = 0.0;
      last_lin_res = lin_res;
      if (dbg_every > 0)
        std::fprintf(stderr,
                     "  Newton reject #%d (non-descent cos_slope=%.4f), "
                     "jump cfl %.3g -> %.3g\n",
                     consecutive_rejects, cos_slope, cfl_used, cfl_override);
      continue;
    }

    // Positivity and decrease line search on the Newton direction.
    double alpha = 1.0;
    double best_alpha = 0.0;
    double best_norm = std::numeric_limits<double>::infinity();
    std::vector<s2::Conservative> best = states;
    std::vector<s2::Flux> best_R = R;
    bool accepted = false;
    for (int it = 0; it < 12; ++it) {
      std::vector<s2::Conservative> trial;
      add_direction(states, alpha, dx, trial);
      if (!all_admissible(trial, gas)) {
        alpha *= 0.5;
        continue;
      }
      std::vector<s2::Flux> Rt;
      try {
        Rt = op.residual(trial, diag);
      } catch (const S5Error&) {
        alpha *= 0.5;
        continue;
      } catch (const s3::S3Error&) {
        alpha *= 0.5;
        continue;
      }
      const double nrm = residual_norm(mesh, Rt);
      if (nrm < best_norm) {
        best_norm = nrm;
        best_alpha = alpha;
        best = std::move(trial);
        best_R = std::move(Rt);
        accepted = true;
      }
      if (nrm <= (1.0 - 1e-4 * alpha) * norm) break;
      alpha *= 0.5;
    }

    // Safety control:
    // - If no admissible step was found (!accepted), reduce CFL (positivity).
    // - If admissible steps exist but none decreased the residual, jump toward
    //   pure Newton (cfl=1e8, where GMRES guarantees slope <= 0), or try CD.
    const bool no_decrease = !accepted || best_norm >= norm;
    const double cfl_floor =
        std::fmax(std::fmin(ptc_cfl0, 2.0), 0.1 * ptc_cfl0);
    if (no_decrease && ptc_fix <= 0.0 && ptc_cfl0 > 0.0 &&
        consecutive_rejects < max_rejects) {
      bool retry = false;
      if (!accepted) {
        if (cfl_used > cfl_floor) {
          ser_damping = std::fmax(0.1, ser_damping * 0.5);
          cfl_override = std::fmax(cfl_floor, 0.5 * cfl_used);
          retry = true;
        } else if (!use_cd && cd_mode != 0) {
          force_cd_retry = true;
          cfl_override = cfl_used;
          retry = true;
        }
      } else {
        if (cfl_used < 1e8) {
          ser_damping = 1.0;
          cfl_override = 1e8;
          retry = true;
        } else if (!use_cd && cd_mode != 0) {
          force_cd_retry = true;
          ser_damping = 1.0;
          cfl_override = 1e8;
          retry = true;
        } else if (cfl_used > ptc_cfl0) {
          ser_damping = 1.0;
          cfl_override = std::fmax(ptc_cfl0, 0.1 * cfl_used);
          retry = true;
        }
      }
      if (retry) {
        ++consecutive_rejects;
        last_alpha = 0.0;  // keep EW tightened to <= gmres_tol on retry
        last_lin_res = lin_res;
        if (dbg_every > 0)
          std::fprintf(stderr,
                       "  Newton reject #%d (admissible=%d best=%.6g >= "
                       "norm=%.6g cos_slope=%.4f), cfl %.3g -> %.3g (cd=%d)\n",
                       consecutive_rejects, static_cast<int>(accepted),
                       best_norm, norm, cos_slope, cfl_used, cfl_override,
                       static_cast<int>(force_cd_retry));
        continue;
      }
    }
    if (no_decrease) {
      // If we hit the floating-point roundoff floor after already satisfying
      // the 1e-8 convergence criterion (e.g. during tighter polish), finish
      // cleanly as converged instead of aborting.
      if (rep.residual0 > 0.0 && norm / rep.residual0 <= 1e-8) {
        rep.converged = true;
        rep.aborted = false;
      } else {
        rep.aborted = true;
        rep.abort_step = rep.steps;
        rep.abort_detail =
            "Newton line search found no decreasing admissible step";
      }
      break;
    }

    consecutive_rejects = 0;
    force_cd_retry = false;
    // When an admissible step has a shallow descent angle (cos_slope > -0.1)
    // and damped alpha < 0.25, prevent SER from pulling CFL down toward the
    // non-normal ascent regime; instead push CFL upward toward pure Newton.
    if (best_alpha < 0.25 && cos_slope > -0.1 && ptc_fix <= 0.0 &&
        ptc_cfl0 > 0.0 && cfl_used < 1e8) {
      cfl_override = std::fmin(1e10, std::fmax(ptc_cfl0, 2.0 * cfl_used));
    }
    states = std::move(best);
    R = std::move(best_R);
    prev_norm = norm;
    norm = best_norm;
    last_alpha = best_alpha;
    prev_cfl = cfl_used;
    last_lin_res = lin_res;
    ++rep.steps;
    rep.residual_final = norm;
    if (dbg_every > 0 || rep.steps <= 3)
      std::fprintf(stderr,
                   "Newton step=%lld ratio=%.6g gmres=%d alpha=%.3g cfl=%.3g\n",
                   rep.steps, norm / rep.residual0, iters, last_alpha,
                   cfl_used);
    if (control.residual_tol > 0.0 &&
        norm / rep.residual0 <= control.residual_tol) {
      rep.converged = true;
      break;
    }
  }
  rep.residual_final = norm;
  rep.final_time = 0.0;
  rep.walltime =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_begin)
          .count();
  return rep;
}

}  // namespace s5
