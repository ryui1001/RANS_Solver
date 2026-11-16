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
using M5 = std::array<double, 25>;  // row-major, m[r*5+c]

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

// LU-SGS approximate inverse used as the Krylov right preconditioner:
//   M^-1 = (D + L)^-1 D (D + U)^-1
// with the exact split A^pm = 0.5(A +/- omega*lambda_c I) and the scalar
// diagonal D = 0.5*omega*sum(lambda_c) + sum(lambda_v).  This captures the
// stiff wall-normal coupling that a point-Jacobi preconditioner cannot.
struct Lusgs {
  std::vector<Prim> prim;
  std::vector<double> lc, lv, diag;
  std::vector<M5> bdiag_inv;  // inverse of the 5x5 block-Jacobi diagonal
  std::vector<std::vector<CellFace>> cf;
  double omega = 1.0;
  int mode = 0;  // 0 = two sweeps, 1 = forward-only, 2 = backward-only
  int nx = 1, ny = 1;  // structured cell grid dims: cell c = i + nx*j

  void build(const Mesh& mesh, const Gas& gas,
             const std::vector<s2::Conservative>& u) {
    mesh_ref = &mesh;
    gas_ref = &gas;
    const std::size_t nc = static_cast<std::size_t>(mesh.n_cells);
    const std::size_t nf = mesh.faces.size();
    prim.resize(nc);
    for (std::size_t c = 0; c < nc; ++c)
      prim[c] = detail::to_primitive(u[c], gas);
    cf.assign(nc, {});
    for (std::size_t fi = 0; fi < nf; ++fi) {
      const s2::FaceGeometry& f = mesh.faces[fi];
      if (f.neighbour >= 0) {
        const std::size_t a = static_cast<std::size_t>(f.owner);
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        cf[a].push_back(CellFace{static_cast<int>(fi), f.neighbour, false});
        cf[b].push_back(CellFace{static_cast<int>(fi), f.owner, true});
      } else {
        const std::size_t a = static_cast<std::size_t>(f.owner);
        cf[a].push_back(CellFace{static_cast<int>(fi), -1, false});
      }
    }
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
      double hmin = mesh.h[a];
      if (f.neighbour >= 0) {
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        const Prim& wb = prim[b];
        wave = std::fmax(wave, std::fabs(wb.u * n[0] + wb.v * n[1] +
                                         wb.w * n[2]) +
                                  wb.a);
        rho_min = std::fmin(rho_min, wb.rho);
        hmin = std::fmin(hmin, mesh.h[b]);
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
    }
    // Block (5x5) Jacobi diagonal.  The scalar diagonal above keeps only the
    // spectral radius; the true Jacobian diagonal block of the Rusanov flux is
    // A+ = 0.5*(A + lambda I) per face (lambda = |u_n| + a), whose off-diagonal
    // entries carry the low-Mach pressure-density coupling (order 1/M^2) and the
    // momentum-energy coupling.  That coupling is exactly what a point Jacobi
    // drops, and it is the stiffness that stalls restarted GMRES at a ~1e-2
    // relative residual.  Inverting the full block is the classical block-Jacobi
    // preconditioner and captures the coupling without any sweeps.
    bdiag_inv.assign(nc, M5{});
    for (std::size_t c = 0; c < nc; ++c) {
      M5 dblk;
      m5_zero(dblk);
      double sumv = 0.0;
      for (const CellFace& e : cf[c]) {
        const std::size_t fi = static_cast<std::size_t>(e.face);
        const s2::FaceGeometry& f = mesh.faces[fi];
        double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
        // n is the owner-outward normal; flip it for the neighbour cell.
        double dot = 0.0;
        for (int k = 0; k < 3; ++k)
          dot += (mesh.centroid[3 * c + k] - mesh.face_centroid[3 * fi + k]) *
                 n[k];
        if (dot < 0.0) {
          n[0] = -n[0];
          n[1] = -n[1];
          n[2] = -n[2];
        }
        M5 A;
        jac_matrix(prim[c], n, gas, A);
        const double lam = lc[fi] / f.area;  // |u_n| + a
        for (int r = 0; r < 5; ++r) {
          for (int q = 0; q < 5; ++q) dblk[r * 5 + q] += 0.5 * A[r * 5 + q];
          dblk[r * 5 + r] += 0.5 * lam;  // (A + lambda I)/2
        }
        sumv += lv[fi];
      }
      for (int r = 0; r < 5; ++r) dblk[r * 5 + r] += sumv;
      M5 inv;
      if (!m5_inverse(dblk, inv)) m5_identity(inv);
      bdiag_inv[c] = inv;
    }
    if (std::getenv("S5_NEWTON_DEBUG")) {
      double dmin = diag[0], dmax = diag[0];
      for (double d : diag) { dmin = std::fmin(dmin, d); dmax = std::fmax(dmax, d); }
      std::fprintf(stderr, "  Lusgs diag range [%.3g, %.3g] ratio=%.3g\n",
                   dmin, dmax, dmin > 0.0 ? dmax / dmin : -1.0);
    }
    // Infer the structured cell grid (c = i + nx*j) from the y-centroids:
    // count how many cells share the minimum y-centroid (that is nx), then
    // ny = nc/nx.  The flat-plate mesh is a single structured quad layer.
    nx = 1;
    ny = 1;
    if (nc > 0) {
      double ymin = mesh.centroid[1];
      for (std::size_t c = 0; c < nc; ++c)
        ymin = std::fmin(ymin, mesh.centroid[3 * c + 1]);
      const double ymax = [&] {
        double m = ymin;
        for (std::size_t c = 0; c < nc; ++c)
          m = std::fmax(m, mesh.centroid[3 * c + 1]);
        return m;
      }();
      const double tol = 1e-9 * std::fmax(1.0, ymax - ymin);
      int count = 0;
      for (std::size_t c = 0; c < nc; ++c)
        if (std::fabs(mesh.centroid[3 * c + 1] - ymin) <= tol) ++count;
      if (count > 0 && nc % static_cast<std::size_t>(count) == 0) {
        nx = count;
        ny = static_cast<int>(nc / static_cast<std::size_t>(count));
      }
      if (std::getenv("S5_NEWTON_DEBUG"))
        std::fprintf(stderr, "  Lusgs grid inferred %dx%d (nc=%lld)\n", nx, ny,
                     mesh.n_cells);
    }
  }

  // Scalar (Jacobi) variant: only the cell diagonal is inverted.
  void apply_scalar(const Vec& rhs, Vec& out) const {
    const std::size_t nc = diag.size();
    out.assign(rhs.size(), 0.0);
    for (std::size_t c = 0; c < nc; ++c) {
      const double inv = 1.0 / diag[c];
      for (int k = 0; k < NV; ++k)
        out[NV * c + k] = rhs[NV * c + k] * inv;
    }
  }

  // Block (5x5) Jacobi variant: multiply by the stored inverse of the full
  // diagonal block, so the low-Mach pressure-density and momentum-energy
  // coupling inside the block is inverted exactly.
  void apply_block(const Vec& rhs, Vec& out) const {
    const std::size_t nc = bdiag_inv.size();
    out.assign(rhs.size(), 0.0);
    for (std::size_t c = 0; c < nc; ++c) {
      double o[5];
      m5_vec(bdiag_inv[c], &rhs[NV * c], o);
      for (int k = 0; k < NV; ++k) out[NV * c + k] = o[k];
    }
  }

  // Wall-normal line-implicit preconditioner: solve the block-tridiagonal
  // system along each wall-normal column exactly.  On a stretched boundary
  // layer the wall-normal coupling is ~aspect-ratio times stiffer than the
  // streamwise one, so a point preconditioner leaves the Krylov operator
  // dominated by a stiff 1-D chain; the line solve removes that anisotropy.
  // Cells are ordered c = i + nx*j, so each column is contiguous.
  void apply_line(const Vec& rhs, Vec& out) const {
    out.assign(rhs.size(), 0.0);
    const std::size_t nc = diag.size();
    std::vector<M5> B(static_cast<std::size_t>(ny)), L(static_cast<std::size_t>(ny)),
        U(static_cast<std::size_t>(ny));
    for (int i = 0; i < nx; ++i) {
      for (int j = 0; j < ny; ++j) {
        const std::size_t c = static_cast<std::size_t>(i) +
                              static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
        m5_zero(B[static_cast<std::size_t>(j)]);
        m5_zero(L[static_cast<std::size_t>(j)]);
        m5_zero(U[static_cast<std::size_t>(j)]);
        m5_identity(B[static_cast<std::size_t>(j)]);
        for (int k = 0; k < NV; ++k)
          B[static_cast<std::size_t>(j)][static_cast<std::size_t>(k * 5 + k)] =
              diag[c];
        for (const CellFace& e : cf[c]) {
          if (e.other < 0) continue;
          const s2::FaceGeometry& f =
              mesh_ref->faces[static_cast<std::size_t>(e.face)];
          const double nx_ = f.s[0] / f.area, ny_ = f.s[1] / f.area;
          if (std::fabs(ny_) <= std::fabs(nx_)) continue;  // streamwise face
          const double n[3] = {nx_, ny_, f.s[2] / f.area};
          const double sign = (f.owner == static_cast<long long>(c)) ? 1.0 : -1.0;
          const double no[3] = {sign * n[0], sign * n[1], sign * n[2]};
          M5 M;
          jac_matrix(prim[c], no, *gas_ref, M);
          const double a = lc[static_cast<std::size_t>(e.face)];
          const double b = lv[static_cast<std::size_t>(e.face)];
          M5 I;
          m5_identity(I);
          if (e.other == static_cast<long long>(c) - nx) {
            M5 T;
            for (std::size_t q = 0; q < 25; ++q) T[q] = 0.5 * M[q];
            m5_axpy(0.5 * omega * a + b, I, T);
            m5_axpy(1.0, T, L[static_cast<std::size_t>(j)]);
          } else {
            M5 T;
            for (std::size_t q = 0; q < 25; ++q) T[q] = 0.5 * M[q];
            m5_axpy(-(0.5 * omega * a + b), I, T);
            m5_axpy(1.0, T, U[static_cast<std::size_t>(j)]);
          }
        }
      }
      // Block Thomas: (B_j, L_j, U_j) with L_j coupling x_{j-1}, U_j x_{j+1}.
      std::vector<M5> Bp(static_cast<std::size_t>(ny));
      std::vector<std::array<double, 5>> rp(static_cast<std::size_t>(ny));
      Bp[0] = B[0];
      for (int k = 0; k < NV; ++k) {
        const std::size_t c = static_cast<std::size_t>(i);
        rp[0][static_cast<std::size_t>(k)] = rhs[NV * c + k];
      }
      bool ok = true;
      for (int j = 1; j < ny && ok; ++j) {
        M5 Binv;
        if (!m5_inverse(Bp[static_cast<std::size_t>(j - 1)], Binv)) {
          ok = false;
          break;
        }
        M5 t;
        m5_mul(L[static_cast<std::size_t>(j)], Binv, t);
        M5 t2;
        m5_mul(t, U[static_cast<std::size_t>(j - 1)], t2);
        Bp[static_cast<std::size_t>(j)] = B[static_cast<std::size_t>(j)];
        m5_axpy(-1.0, t2, Bp[static_cast<std::size_t>(j)]);
        double tmp[5];
        m5_vec(t, rp[static_cast<std::size_t>(j - 1)].data(), tmp);
        const std::size_t c = static_cast<std::size_t>(i) +
                              static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
        for (int k = 0; k < NV; ++k)
          rp[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] =
              rhs[NV * c + k] - tmp[k];
      }
      if (!ok) {
        // Fall back to the scalar diagonal for this column.
        for (int j = 0; j < ny; ++j) {
          const std::size_t c = static_cast<std::size_t>(i) +
                                static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
          const double inv = 1.0 / diag[c];
          for (int k = 0; k < NV; ++k) out[NV * c + k] = rhs[NV * c + k] * inv;
        }
        continue;
      }
      std::array<double, 5> xnext;
      if (!m5_solve(Bp[static_cast<std::size_t>(ny - 1)],
                    rp[static_cast<std::size_t>(ny - 1)].data(), xnext.data())) {
        for (int j = 0; j < ny; ++j) {
          const std::size_t c = static_cast<std::size_t>(i) +
                                static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
          const double inv = 1.0 / diag[c];
          for (int k = 0; k < NV; ++k) out[NV * c + k] = rhs[NV * c + k] * inv;
        }
        continue;
      }
      {
        const std::size_t c = static_cast<std::size_t>(i) +
                              static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny - 1);
        for (int k = 0; k < NV; ++k) out[NV * c + k] = xnext[static_cast<std::size_t>(k)];
      }
      for (int j = ny - 2; j >= 0; --j) {
        double ubx[5];
        m5_vec(U[static_cast<std::size_t>(j)], xnext.data(), ubx);
        double rhs2[5];
        for (int k = 0; k < NV; ++k)
          rhs2[k] = rp[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] - ubx[k];
        std::array<double, 5> xj;
        if (!m5_solve(Bp[static_cast<std::size_t>(j)], rhs2, xj.data())) break;
        const std::size_t c = static_cast<std::size_t>(i) +
                              static_cast<std::size_t>(nx) * static_cast<std::size_t>(j);
        for (int k = 0; k < NV; ++k) out[NV * c + k] = xj[static_cast<std::size_t>(k)];
        xnext = xj;
      }
    }
  }

  void apply(const Vec& rhs, Vec& out) const {
    const std::size_t nc = diag.size();
    std::vector<Delta> dstar(nc), dcell(nc);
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
        const Delta& dj = dstar[j];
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
      const double inv = 1.0 / diag[c];
      dstar[c].rho = r.rho * inv;
      dstar[c].mx = r.mx * inv;
      dstar[c].my = r.my * inv;
      dstar[c].mz = r.mz * inv;
      dstar[c].E = r.E * inv;
    }
    if (mode == 1) {  // forward-only: (D+L)^-1 rhs
      out.assign(rhs.size(), 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        out[NV * c + 0] = dstar[c].rho;
        out[NV * c + 1] = dstar[c].mx;
        out[NV * c + 2] = dstar[c].my;
        out[NV * c + 3] = dstar[c].mz;
        out[NV * c + 4] = dstar[c].E;
      }
      return;
    }
    for (std::size_t rev = nc; rev-- > 0;) {
      const std::size_t c = rev;
      Delta acc = dstar[c];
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
        const Delta& dj = dcell[j];
        Delta F = flux_jacobian(prim[j], no, *gas_ref, dj);
        const double ar = f.area;
        F.rho *= ar;
        F.mx *= ar;
        F.my *= ar;
        F.mz *= ar;
        F.E *= ar;
        const double a = lc[static_cast<std::size_t>(e.face)];
        const double inv = 1.0 / diag[c];
        acc.rho -= (0.5 * (F.rho - omega * a * dj.rho)) * inv;
        acc.mx -= (0.5 * (F.mx - omega * a * dj.mx)) * inv;
        acc.my -= (0.5 * (F.my - omega * a * dj.my)) * inv;
        acc.mz -= (0.5 * (F.mz - omega * a * dj.mz)) * inv;
        acc.E -= (0.5 * (F.E - omega * a * dj.E)) * inv;
      }
      dcell[c] = acc;
    }
    out.assign(rhs.size(), 0.0);
    for (std::size_t c = 0; c < nc; ++c) {
      out[NV * c + 0] = dcell[c].rho;
      out[NV * c + 1] = dcell[c].mx;
      out[NV * c + 2] = dcell[c].my;
      out[NV * c + 3] = dcell[c].mz;
      out[NV * c + 4] = dcell[c].E;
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
}  // namespace newton_detail

// Single-level overload: no coarse-grid hierarchy.
StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const StepControl& control, s2::Diagnostics& diag) {
  return steady_newton(states, op, std::vector<GridLevel>{}, control, diag);
}

StepReport steady_newton(std::vector<s2::Conservative>& states, Operator& op,
                         const std::vector<GridLevel>& levels,
                         const StepControl& control, s2::Diagnostics& diag) {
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

  const char* dbg = std::getenv("S5_NEWTON_DEBUG");
  const long long dbg_every = dbg ? std::atoi(dbg) : 0;
  int gmres_restart = 20;
  int gmres_max = 40;
  double gmres_tol = 1e-3;
  if (const char* s = std::getenv("S5_NEWTON_GMRES"))
    gmres_restart = std::max(2, std::atoi(s));
  if (const char* s = std::getenv("S5_NEWTON_GMRES_MAX"))
    gmres_max = std::max(1, std::atoi(s));
  if (const char* s = std::getenv("S5_NEWTON_GMRES_TOL"))
    gmres_tol = std::atof(s);
  // Finite-difference perturbation, relative to the component scale.  The
  // weakly coupled directions (uniform rho_E, rho_w) have a Jacobian response of
  // only ~1e-6 of the scale; with eps=1e-7 the numerator R(Q+eps v)-R(Q) is of
  // order 1e-6*eps ~ 1e-13, which is at the roundoff floor of the flux
  // accumulation (~1e-14 relative) so the FD derivative is pure noise and the
  // Arnoldi recurrence breaks down (estimated linear residual 1e-2 while the
  // true residual stays at 1).  A larger step keeps the difference above the
  // roundoff floor.  Tunable for the diagnosis.
  double eps_rel = 1e-7;
  if (const char* s = std::getenv("S5_NEWTON_EPS")) eps_rel = std::atof(s);
  // Pseudo-transient continuation: add diag/CFL to the Newton matrix, with
  // CFL grown by switched evolution relaxation as the residual falls.  Early
  // iterates are damped (well-conditioned) and late iterates approach exact
  // Newton, which is the standard cure for the near-singular steady Jacobian.
  double ptc_cfl0 = 0.0;
  if (const char* s = std::getenv("S5_NEWTON_PTC")) {
    const double v = std::atof(s);
    if (v > 0.0) ptc_cfl0 = v;
  }
  // Fixed-CFL pseudo-time variant (SER disabled): each step is an accurate
  // pseudo-time step, which sustains a much larger CFL than the LU-SGS
  // pseudo-time sweep.  Default 200 was the best measured setting.
  double ptc_fix = 200.0;
  if (const char* s = std::getenv("S5_NEWTON_PTCFIX"))
    ptc_fix = std::atof(s);

  // Per-component scales for the finite-difference perturbation.  Scaling by
  // the global max (rho_E) would perturb rho by a large relative amount and
  // make the directional derivative nonlinear.
  double scale[NV] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (const s2::Conservative& c : states) {
    const double u[NV] = {c.rho, c.rho_u, c.rho_v, c.rho_w, c.rho_E};
    for (int k = 0; k < NV; ++k) scale[k] = std::fmax(scale[k], std::fabs(u[k]));
  }
  for (int k = 0; k < NV; ++k)
    if (!(scale[k] > 0.0)) scale[k] = 1.0;

  double norm = rep.residual0;
  const auto t_begin = std::chrono::steady_clock::now();
  while (rep.steps < control.max_steps) {
    Lusgs pre;
    pre.build(mesh, gas, states);

    Vec rbase;
    pack_flux(R, rbase);
    // The convergence norm is volume weighted (R/V units), but the Krylov
    // system would otherwise weight every cell equally: the wall-normal cells
    // are ~1e4 times smaller, so their integrated residual dominates b and
    // makes the operator numerically stiff.  Row-scale the linear system with
    // sqrt(1/V) (the same weighting as the residual norm).  This is a pure
    // scaling of the linear solve and does not change the solution dx.
    std::vector<double> row_w(nc);
    for (std::size_t c = 0; c < nc; ++c)
      row_w[c] = std::sqrt(mesh.inv_volume[c]);
    Vec b(rbase.size());
    for (std::size_t c = 0; c < nc; ++c)
      for (int k = 0; k < NV; ++k)
        b[NV * c + k] = -rbase[NV * c + k] * row_w[c];

    // Pseudo-transient diagonal: coefficient diag/CFL (unscaled equation).
    // ptc_fix (S5_NEWTON_PTCFIX) uses a *fixed* CFL with no SER growth; each
    // step is then an accurate pseudo-time step, which is the control case
    // for whether the Krylov solve can sustain a large CFL.
    double ptc_diag = 0.0;
    if (ptc_fix > 0.0) {
      ptc_diag = 1.0 / ptc_fix;
    } else if (ptc_cfl0 > 0.0) {
      const double ratio = rep.residual0 / std::fmax(norm, 1e-300);
      const double cfl = std::fmin(1e10, ptc_cfl0 * ratio);
      ptc_diag = 1.0 / cfl;
    }

    // Right preconditioner P^-1 (selectable): 0 = identity, 1 = scalar
    // (Jacobi) diagonal, 2 = LU-SGS sweeps.  Jacobi was the best measured
    // setting; the LU-SGS sweep preconditioner was worse on this mesh.
    // Column (variable) scaling.  The conservative variables span about five
    // orders of magnitude in SI units (rho ~ 1, rho_E ~ 2.5e5), so the raw
    // Jacobian is badly column-scaled: its columns differ by the same factor
    // and any Krylov method loses accuracy on the small ones.  Solve for a
    // scaled increment u with physical increment dx = D u, D = diag(scale).
    // This is a pure change of unknowns (the exact Newton direction is
    // unchanged) and is the standard nondimensionalisation of the system.
    const int precond =
        std::getenv("S5_NEWTON_PRECOND") ? std::atoi(std::getenv("S5_NEWTON_PRECOND")) : 1;
    pre.mode = (precond == 3) ? 1 : ((precond == 4) ? 2 : 0);
    auto papply = [&](const Vec& v, Vec& out) {
      // Right preconditioner for the column-scaled, row-scaled operator
      // A = S J D.  Its diagonal is row_w[c] * diag(J)_kk * scale[k], so the
      // Jacobi inverse must divide by all three factors.  The row_w factor
      // was previously missing, which made the Jacobi preconditioner
      // inconsistent with the row-scaled system (GMRES then stalled at
      // lin_res~1 while the unpreconditioned solve still made progress).
      if (precond == 0) {
        out = v;
      } else if (precond == 1) {
        pre.apply_scalar(v, out);
        for (std::size_t c = 0; c < nc; ++c)
          for (int k = 0; k < NV; ++k)
            out[NV * c + k] /= row_w[c] * scale[k];
      } else if (precond == 6) {
        // Block-Jacobi: out = row_w^-1 * Dcol^-1 * J_cc^-1 v.
        pre.apply_block(v, out);
        for (std::size_t c = 0; c < nc; ++c)
          for (int k = 0; k < NV; ++k)
            out[NV * c + k] /= row_w[c] * scale[k];
      } else if (precond == 5) {
        pre.apply_line(v, out);
      } else {
        pre.apply(v, out);
      }
    };

    // Right-preconditioned product of the row-scaled PTC system. For
    // dx = D P^-1 v, matvec computes S (J + ptc_diag * diag) dx.
    s2::Diagnostics probe_diag;
    auto matvec = [&](const Vec& v, Vec& out) {
      Vec pv;
      papply(v, pv);
      Vec dxx(pv.size());
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k)
          dxx[NV * c + k] = scale[k] * pv[NV * c + k];
      double amax = 0.0;
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k)
          amax = std::fmax(amax, std::fabs(dxx[NV * c + k]) / scale[k]);
      if (amax == 0.0) {
        out.assign(v.size(), 0.0);
        return;
      }
      double eps = eps_rel / amax;
      for (int attempt = 0; attempt < 8; ++attempt) {
        std::vector<s2::Conservative> trial;
        add_direction(states, eps, dxx, trial);
        std::vector<s2::Flux> Rp;
        try {
          Rp = op.residual(trial, probe_diag);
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
        Vec rp;
        pack_flux(Rp, rp);
        out.assign(rp.size(), 0.0);
        for (std::size_t i = 0; i < rp.size(); ++i)
          out[i] = (rp[i] - rbase[i]) / eps * row_w[i / NV];
        s5::newton_detail::add_ptc_diagonal(
            out, dxx, row_w, pre.diag, ptc_diag, NV);
        if (std::getenv("S5_GMRES_DEBUG") &&
            std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 4) {
          const double eps2 = 0.1 * eps;
          std::vector<s2::Conservative> t2;
          add_direction(states, eps2, dxx, t2);
          std::vector<s2::Flux> R2;
          try {
            R2 = op.residual(t2, probe_diag);
          } catch (const S5Error&) {
            return;
          } catch (const s3::S3Error&) {
            return;
          }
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
        }
        if (std::getenv("S5_GMRES_DEBUG") &&
            std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 3)
          std::fprintf(stderr, "    |v|=%.3g |Pv|=%.3g |Jpv|=%.3g eps=%.3g\n",
                       vnorm(v), vnorm(pv), vnorm(out), eps);
        return;
      }
      out.assign(v.size(), 0.0);
    };
    Vec dx;
    if (std::getenv("S5_GMRES_DEBUG") &&
        std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 6) {
      // Linearity test of the matvec: for a linear operator J P^-1, the
      // product of 2v must be exactly twice the product of v.  A large
      // mismatch means the residual is not smooth enough for Krylov methods
      // (e.g. a limiter or a state-dependent BC branch).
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
      // Component of b along candidate near-null directions of J.  A uniform
      // shift of all cells leaves every interior face flux unchanged (the
      // fluxes cancel pairwise), so the uniform modes are (near-)null vectors:
      // if b has a large component there, no Krylov method can remove it.
      const char* names[5] = {"rho", "rho_u", "rho_v", "rho_w", "rho_E"};
      for (int k = 0; k < NV; ++k) {
        Vec d(NV * nc, 0.0);
        for (std::size_t c = 0; c < nc; ++c) d[NV * c + k] = 1.0;
        const double cosb = dot(d, b) / (vnorm(d) * vnorm(b));
        std::fprintf(stderr, "  null probe %-5s cos(d,b)=%.4f\n", names[k], cosb);
      }
      // Checkerboard (odd-even) mode in density requires nx; skip it here.
    }
    if (std::getenv("S5_GMRES_DEBUG") &&
        std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 7) {
      // Near-null directions of the raw (unpreconditioned) Jacobian J.  Each
      // candidate is a spatially uniform shift of one conservative component,
      // sized to that component's mean.  ratio = (||Jv||/||v||) / scaleJ,
      // with scaleJ from a smooth reference vector; ratio << 1 is a near-null
      // mode that no Krylov solve can resolve.
      auto raw_j = [&](const Vec& v, Vec& out) -> bool {
        double amax = 0.0;
        for (std::size_t c = 0; c < nc; ++c)
          for (int k = 0; k < NV; ++k)
            amax = std::fmax(amax, std::fabs(v[NV * c + k]) / scale[k]);
        if (amax == 0.0) {
          out.assign(v.size(), 0.0);
          return true;
        }
        double eps = eps_rel / amax;
        for (int attempt = 0; attempt < 8; ++attempt) {
          std::vector<s2::Conservative> trial;
          add_direction(states, eps, v, trial);
          try {
            std::vector<s2::Flux> Rp = op.residual(trial, probe_diag);
            Vec rp;
            pack_flux(Rp, rp);
            out.assign(rp.size(), 0.0);
            for (std::size_t i = 0; i < rp.size(); ++i)
              out[i] = (rp[i] - rbase[i]) / eps * row_w[i / NV];
            return true;
          } catch (const S5Error&) {
            eps *= 0.25;
          } catch (const s3::S3Error&) {
            eps *= 0.25;
          }
        }
        out.assign(v.size(), 0.0);
        return false;
      };
      Vec ref(NV * nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        ref[NV * c + 0] = 0.11 * std::sin(0.37 * static_cast<double>(c));
        ref[NV * c + 1] = 0.09 * std::cos(0.23 * static_cast<double>(c));
        ref[NV * c + 2] = 0.07 * std::sin(0.41 * static_cast<double>(c));
        ref[NV * c + 4] = 0.13 * std::cos(0.31 * static_cast<double>(c));
      }
      // Direct test of the stall hypothesis: if the row-scaled residual b is
      // itself a (near-)null direction, ||J b||/||b|| -> 0 and no Krylov update
      // can reduce it.  The raw component sums of R equal minus the net
      // boundary flux, so they identify an incompatible conservation mode.
      if (std::atoi(std::getenv("S5_GMRES_DEBUG")) >= 8) {
        Vec jb;
        const bool okb = raw_j(b, jb);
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
      raw_j(ref, jr);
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
        const bool ok = raw_j(v, jv);
        const double ratio =
            ok ? (vnorm(jv) / vnorm(v)) / scalej : -1.0;
        std::fprintf(stderr, "  Jvect %-5s ratio=%.4g ok=%d\n", nm[k], ratio,
                     static_cast<int>(ok));
      }
    }
    const int iters = gmres(b, dx, matvec, papply, gmres_max, gmres_restart,
                            gmres_tol);
    // gmres returns the scaled increment u with dx_physical = D u.
    for (std::size_t c = 0; c < nc; ++c)
      for (int k = 0; k < NV; ++k) dx[NV * c + k] *= scale[k];

    // Achieved residual of the row-scaled PTC system, using one extra
    // finite-difference Jacobian product and the same diagonal shift as matvec.
    double lin_res = 0.0;
    {
      // Recompute S J dx. The helper below adds the matching S*ptc_diag*diag
      // term before evaluating the full linear-system residual.
      Vec jdx(b.size(), 0.0);
      double amax = 0.0;
      for (std::size_t c = 0; c < nc; ++c)
        for (int k = 0; k < NV; ++k)
          amax = std::fmax(amax, std::fabs(dx[NV * c + k]) / scale[k]);
      if (amax > 0.0) {
        const double eps = eps_rel / amax;
        std::vector<s2::Conservative> trial;
        add_direction(states, eps, dx, trial);
        std::vector<s2::Flux> Rp;
        try {
          Rp = op.residual(trial, probe_diag);
          Vec rp;
          pack_flux(Rp, rp);
          for (std::size_t i = 0; i < rp.size(); ++i)
            jdx[i] = (rp[i] - rbase[i]) / eps * row_w[i / NV];
        } catch (const S5Error&) {
        } catch (const s3::S3Error&) {
        }
      }
      lin_res = s5::newton_detail::relative_system_residual(
          b, jdx, dx, row_w, pre.diag, ptc_diag, NV);
    }
    if (std::getenv("S5_NEWTON_DEBUG"))
      std::fprintf(stderr, "  linear res/b0 = %.3g  |dx|=%.3g\n", lin_res,
                   vnorm(dx));
    if (std::getenv("S5_NEWTON_DEBUG") &&
        std::atoi(std::getenv("S5_NEWTON_DEBUG")) >= 3) {
      // Identify the stalled mode: when lin_res~1 the returned dx is a right
      // null vector of J (J dx ~ 0).  Its largest scaled components and the
      // per-component sum reveal whether the null mode is a uniform shift, a
      // localised wall cell, or a boundary layer.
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

    // Positivity and decrease line search on the Newton direction.
    double alpha = 1.0;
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
        best = std::move(trial);
        best_R = std::move(Rt);
        accepted = true;
      }
      if (nrm <= (1.0 - 1e-4 * alpha) * norm) break;
      alpha *= 0.5;
    }
    if (!accepted) {
      rep.aborted = true;
      rep.abort_step = rep.steps;
      rep.abort_detail =
          "Newton line search found no decreasing admissible step";
      break;
    }
    states = std::move(best);
    R = std::move(best_R);
    norm = best_norm;
    ++rep.steps;
    rep.residual_final = norm;
    if (dbg_every > 0 || rep.steps <= 3)
      std::fprintf(stderr,
                   "Newton step=%lld ratio=%.6g gmres=%d alpha=%.3g\n",
                   rep.steps, norm / rep.residual0, iters, alpha);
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
