// S5 Navier-Stokes residual operator.
//
// The inviscid interior/periodic part is delegated to the frozen S3 assembler
// through a reduced read-only view; S3 source is not modified. S5 adds the
// viscous flux, wall/inflow/outflow/farfield boundary fluxes, the wall heat
// flux diagnostics and the optional cell-integrated source.
#include "s5_navier.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <limits>
#include <sstream>

#include "s3_reconstruct.hpp"
#include "s5_kernel.hpp"
#include "s5_parallel.hpp"

namespace s5 {
namespace {

void fail(ErrCode code, const std::string& msg, const std::string& ctx = "") {
  throw S5Error(code, msg, ctx);
}

// Characteristic (non-reflecting) inflow/outflow/farfield face state.
//
// A hard Dirichlet freestream on a subsonic boundary reflects the outgoing
// acoustic wave back into the domain (only four of five characteristics enter);
// this is the reflection the criteria section 5.7.4 warns about.  We construct
// the face state from the one-dimensional Riemann invariants normal to the
// face: the outgoing invariant is taken from the owner cell, the incoming ones
// from the freestream (inflow) or from p_back plus the outgoing entropy wave
// (outflow).  Tangential velocity is the incoming vorticity wave at inflow and
// the outgoing one at outflow.  A uniform freestream is reproduced exactly, so
// S5-I-11 / C-06a freestream checks are unchanged.
Prim bc_face_state(const Prim& w, const Gas& gas, const Freestream& fs,
                   double p_back, const double n[3], BcType t) {
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  const double gm1 = gas.gamma - 1.0;
  const double rho_in = fs.p / (gas.R * fs.T);
  if (!(rho_in > 0.0) || !std::isfinite(rho_in))
    fail(ErrCode::InvalidParameter, "invalid freestream density", "bc");
  const double c_in = std::sqrt(gas.gamma * fs.p / rho_in);
  const double un_in = fs.u * n[0] + fs.v * n[1] + fs.w * n[2];
  const bool farfield = (t == BcType::Farfield);
  const bool inflow = (t == BcType::SubsonicInflow) ||
                      (farfield && un_in < 0.0);
  // Diagnostic alternate closure (S5_BC_MODE=1): hard freestream Dirichlet on
  // the incoming part and zero-gradient extrapolation elsewhere.  This is the
  // classical subsonic inflow/outflow/farfield closure (reflective, so it is
  // not the production default); it exists to isolate whether the Newton
  // left-null mode comes from the characteristic invariants themselves.  A
  // uniform freestream is reproduced exactly by both closures.
  static const int bc_mode = [] {
    const char* s = std::getenv("S5_BC_MODE");
    return s ? std::atoi(s) : 0;
  }();
  if (bc_mode == 1) {
    Prim f;
    if (inflow) {
      f.rho = rho_in;
      f.p = fs.p;
      f.T = fs.T;
      f.a = c_in;
      f.u = fs.u;
      f.v = fs.v;
      f.w = fs.w;
    } else {
      f = w;  // zero-gradient extrapolation
    }
    return f;
  }
  Prim f;
  if (inflow) {
    // Four characteristics enter: entropy s=p/rho^gamma, tangential velocity
    // and the (q-c) Riemann invariant J- = q - 2c/(gamma-1), all from the
    // freestream.  The (q+c) invariant J+ = q + 2c/(gamma-1) leaves through the
    // owner cell.  A uniform freestream is reproduced exactly.
    const double s_in = fs.p / std::pow(rho_in, gas.gamma);
    const double j_plus = un + 2.0 * w.a / gm1;    // outgoing, from interior
    const double j_minus = un_in - 2.0 * c_in / gm1;  // incoming, freestream
    const double un_f = 0.5 * (j_plus + j_minus);
    const double c_f = 0.25 * gm1 * (j_plus - j_minus);
    if (!(c_f > 0.0) || !std::isfinite(c_f))
      fail(ErrCode::InvalidParameter, "non-positive characteristic speed",
           "inflow");
    const double rho = std::pow(c_f * c_f / (gas.gamma * s_in), 1.0 / gm1);
    if (!(rho > 0.0) || !std::isfinite(rho))
      fail(ErrCode::InvalidParameter, "invalid characteristic density",
           "inflow");
    f.p = rho * c_f * c_f / gas.gamma;
    f.T = f.p / (rho * gas.R);
    f.a = c_f;
    f.rho = rho;
    // Incoming vorticity wave: tangential velocity from the freestream.
    const double vt[3] = {fs.u - un_in * n[0], fs.v - un_in * n[1],
                          fs.w - un_in * n[2]};
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  } else if (t == BcType::SubsonicOutflow) {
    // Only the (q-c) wave enters; p_back fixes it.  Entropy and vorticity leave
    // with the owner state, so a uniform freestream is reproduced exactly.
    const double s_i = w.p / std::pow(w.rho, gas.gamma);
    const double rho_b = std::pow(p_back / s_i, 1.0 / gas.gamma);
    if (!(rho_b > 0.0) || !std::isfinite(rho_b))
      fail(ErrCode::InvalidParameter, "invalid outflow density", "outflow");
    const double c_b = std::sqrt(gas.gamma * p_back / rho_b);
    const double j_plus = un + 2.0 * w.a / gm1;  // outgoing
    const double un_f = j_plus - 2.0 * c_b / gm1;
    const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
    f.rho = rho_b;
    f.p = p_back;
    f.T = p_back / (rho_b * gas.R);
    f.a = c_b;
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  } else {
    // Farfield outflow: J- from the freestream (incoming), J+ from the interior
    // (outgoing), entropy and tangential velocity from the interior.
    const double s_i = w.p / std::pow(w.rho, gas.gamma);
    const double j_plus = un + 2.0 * w.a / gm1;
    const double j_minus = un_in - 2.0 * c_in / gm1;
    const double un_f = 0.5 * (j_plus + j_minus);
    const double c_f = 0.25 * gm1 * (j_plus - j_minus);
    if (!(c_f > 0.0) || !std::isfinite(c_f))
      fail(ErrCode::InvalidParameter, "non-positive characteristic speed",
           "farfield");
    const double rho = std::pow(c_f * c_f / (gas.gamma * s_i), 1.0 / gm1);
    if (!(rho > 0.0) || !std::isfinite(rho))
      fail(ErrCode::InvalidParameter, "invalid characteristic density",
           "farfield");
    f.p = rho * c_f * c_f / gas.gamma;
    f.T = f.p / (rho * gas.R);
    f.a = c_f;
    f.rho = rho;
    const double vt[3] = {w.u - un * n[0], w.v - un * n[1], w.w - un * n[2]};
    f.u = un_f * n[0] + vt[0];
    f.v = un_f * n[1] + vt[1];
    f.w = un_f * n[2] + vt[2];
  }
  if (!(f.rho > 0.0) || !(f.p > 0.0) || !(f.T > 0.0) ||
      !std::isfinite(f.u) || !std::isfinite(f.v) || !std::isfinite(f.w) ||
      !std::isfinite(f.a))
    fail(ErrCode::InvalidParameter, "invalid characteristic face state", "bc");
  return f;
}

}  // namespace

detail::WallReconstructionCache detail::make_wall_reconstruction_cache(
    double d1, double d2, double d3) {
  detail::WallReconstructionCache cache;
  cache.d1 = d1;
  cache.d2 = d2;
  cache.d3 = d3;

  // G2 coefficients and determinant depend only on the fixed wall distances.
  cache.g2_h1 = 2.0 * d1;
  cache.g2_h2 = 2.0 * (d2 - cache.g2_h1);
  cache.g2_a00 = 0.5 * cache.g2_h1;
  cache.g2_a01 = (1.0 / 3.0) * cache.g2_h1 * cache.g2_h1;
  cache.g2_a10 = cache.g2_h1 + 0.5 * cache.g2_h2;
  cache.g2_a11 = cache.g2_h1 * cache.g2_h1 +
                 cache.g2_h1 * cache.g2_h2 +
                 (1.0 / 3.0) * cache.g2_h2 * cache.g2_h2;
  cache.g2_determinant = cache.g2_a00 * cache.g2_a11 -
                         cache.g2_a01 * cache.g2_a10;

  // G3 cell-average matrix. Preserve the original width recurrence, interval
  // arithmetic, and matrix entry expressions; only move them to construction.
  double w[3];
  w[0] = 2.0 * d1;
  w[1] = 2.0 * (d2 - d1) - w[0];
  w[2] = 2.0 * (d3 - d2) - w[1];
  double lo = 0.0;
  cache.g3_widths_valid = true;
  for (int j = 0; j < 3; ++j) {
    const double h = w[j];
    const double A = lo;
    const double B = lo + h;
    if (!(h > 0.0) || !(B > A)) {
      cache.g3_widths_valid = false;
      break;
    }
    const double k1 = (B * B - A * A) / 2.0;
    const double k2 = (B * B * B - A * A * A) / 3.0;
    const double k3 = (B * B * B * B - A * A * A * A) / 4.0;
    cache.g3_matrix[j][0] = k1 / h;
    cache.g3_matrix[j][1] = k2 / h;
    cache.g3_matrix[j][2] = k3 / h;
    lo = B;
  }
  if (cache.g3_widths_valid) {
    const double M[3][3] = {{cache.g3_matrix[0][0], cache.g3_matrix[0][1],
                             cache.g3_matrix[0][2]},
                            {cache.g3_matrix[1][0], cache.g3_matrix[1][1],
                             cache.g3_matrix[1][2]},
                            {cache.g3_matrix[2][0], cache.g3_matrix[2][1],
                             cache.g3_matrix[2][2]}};
    cache.g3_determinant =
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
        M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
        M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
  }
  return cache;
}

double detail::wall_derivative(const WallReconstructionCache& geometry,
                               double phi_w, double phi1, double phi2,
                               bool has_second) {
  if (!(geometry.d1 > 0.0) || !std::isfinite(phi1))
    throw S5Error(ErrCode::InvalidParameter, "invalid wall distance/value",
                  "wall_derivative");
  if (!has_second || !(geometry.d2 > geometry.d1) || !std::isfinite(phi2))
    return (phi1 - phi_w) / geometry.d1;
  if (!(geometry.g2_h2 > 0.0)) return (phi1 - phi_w) / geometry.d1;
  if (!std::isfinite(geometry.g2_determinant) ||
      std::fabs(geometry.g2_determinant) < 1e-300)
    return (phi1 - phi_w) / geometry.d1;
  const double r0 = phi1 - phi_w;
  const double r1 = phi2 - phi_w;
  return (r0 * geometry.g2_a11 - r1 * geometry.g2_a01) /
         geometry.g2_determinant;
}

double detail::wall_derivative_avg(const WallReconstructionCache& geometry,
                                   double phi_w, double phi1, double phi2,
                                   double phi3) {
  if (!(geometry.d1 > 0.0) || !(geometry.d2 > geometry.d1) ||
      !(geometry.d3 > geometry.d2) || !std::isfinite(phi1) ||
      !std::isfinite(phi2) || !std::isfinite(phi3))
    return detail::wall_derivative(
        geometry, phi_w, phi1, phi2,
        std::isfinite(phi2) && geometry.d2 > geometry.d1);
  if (!geometry.g3_widths_valid)
    return detail::wall_derivative(geometry, phi_w, phi1, phi2, true);
  if (!std::isfinite(geometry.g3_determinant) ||
      std::fabs(geometry.g3_determinant) < 1e-300)
    return detail::wall_derivative(geometry, phi_w, phi1, phi2, true);
  const double rhs[3] = {phi1 - phi_w, phi2 - phi_w, phi3 - phi_w};
  const double (*M)[3] = geometry.g3_matrix;
  const double num =
      rhs[0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
      M[0][1] * (rhs[1] * M[2][2] - M[1][2] * rhs[2]) +
      M[0][2] * (rhs[1] * M[2][1] - M[1][1] * rhs[2]);
  const double b = num / geometry.g3_determinant;
  if (!std::isfinite(b))
    return detail::wall_derivative(geometry, phi_w, phi1, phi2, true);
  return b;
}

Prim primitive(const s2::Conservative& u, const Gas& gas) {
  return detail::to_primitive(u, gas);
}

s2::Conservative conservative(const Prim& w, const Gas& gas) {
  return detail::to_conservative(w, gas);
}

double residual_norm(const Mesh& mesh, const std::vector<s2::Flux>& residual) {
  double sum = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double v = mesh.volume[static_cast<std::size_t>(c)];
    const double inv = mesh.inv_volume[static_cast<std::size_t>(c)];
    const s2::Flux& f = residual[static_cast<std::size_t>(c)];
    const double m = f.mass * inv;
    const double x = f.mx * inv;
    const double y = f.my * inv;
    const double z = f.mz * inv;
    const double e = f.energy * inv;
    sum += v * (m * m + x * x + y * y + z * z + e * e);
  }
  return std::sqrt(sum);
}

Norms volume_norms(const Mesh& mesh, const std::vector<double>& err) {
  if (err.size() != static_cast<std::size_t>(mesh.n_cells))
    fail(ErrCode::CountMismatch, "error vector size mismatch", "norms");
  double total_v = 0.0, l1 = 0.0, l2 = 0.0, mx = 0.0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const double v = mesh.volume[static_cast<std::size_t>(c)];
    const double e = err[static_cast<std::size_t>(c)];
    total_v += v;
    l1 += v * e;
    l2 += v * e * e;
    mx = std::fmax(mx, e);
  }
  Norms n;
  n.l1 = total_v > 0.0 ? l1 / total_v : 0.0;
  n.l2 = total_v > 0.0 ? std::sqrt(l2 / total_v) : 0.0;
  n.linf = mx;
  return n;
}

double volume_l2(const Mesh& mesh, const std::vector<double>& err) {
  return volume_norms(mesh, err).l2;
}

s2::Flux cell_integral(const s2::Conservative& u, const Mesh& mesh,
                       long long cell) {
  const double v = mesh.volume[static_cast<std::size_t>(cell)];
  s2::Flux f;
  f.mass = u.rho * v;
  f.mx = u.rho_u * v;
  f.my = u.rho_v * v;
  f.mz = u.rho_w * v;
  f.energy = u.rho_E * v;
  return f;
}

Operator::Operator(const Mesh& mesh, const Gas& gas, const Options& opt)
    : mesh_(mesh), gas_(gas), opt_(opt) {
  gas_.validate("operator");
  if (!opt_.allow_zero_viscosity) {
    if (!(gas_.mu > 0.0))
      fail(ErrCode::InvalidGas, "mu must be positive (viscous S5 case)",
           "operator");
    if (!(gas_.kappa > 0.0))
      fail(ErrCode::InvalidGas, "kappa must be positive (viscous S5 case)",
           "operator");
  }
  if (mesh_.n_cells <= 0) fail(ErrCode::InvalidMesh, "empty mesh");
  if (mesh_.faces.size() <= 0) fail(ErrCode::InvalidMesh, "no faces");
  if (mesh_.volume.size() != static_cast<std::size_t>(mesh_.n_cells))
    fail(ErrCode::CountMismatch, "volume count mismatch");
  if (mesh_.bc.size() != mesh_.faces.size() ||
      mesh_.wall_index.size() != mesh_.faces.size() ||
      mesh_.face_centroid.size() != 3 * mesh_.faces.size())
    fail(ErrCode::CountMismatch, "face table size mismatch");
  // The interface flux is a verification parameter, not a fixed choice: the
  // criteria fix recon=Upwind4 but leave the flux open. The low-Mach steady
  // cases use Roe (Rusanov's a*drho mass dissipation corrupts a low-Mach steady
  // field), and MMS uses Rusanov. The scheme actually used is recorded in JSON.
  if (opt_.scheme != s3::FluxScheme::Rusanov &&
      opt_.scheme != s3::FluxScheme::Roe &&
      opt_.scheme != s3::FluxScheme::Central)
    fail(ErrCode::InvalidParameter, "unknown interface flux scheme",
         "scheme");
  if (opt_.recon != s3::Reconstruction::Upwind4 &&
      opt_.recon != s3::Reconstruction::FirstOrder &&
      opt_.recon != s3::Reconstruction::MUSCL2)
    fail(ErrCode::InvalidParameter, "unknown reconstruction");
  for (const WallGroup& w : mesh_.walls) {
    if (w.isothermal) {
      if (!std::isfinite(w.T_wall) || !(w.T_wall > 0.0))
        fail(ErrCode::InvalidParameter, "non-positive isothermal wall T",
             w.name);
    }
    if (w.moving)
      for (int i = 0; i < 3; ++i)
        if (!std::isfinite(w.velocity[i]))
          fail(ErrCode::InvalidParameter, "non-finite wall velocity", w.name);
  }
  for (std::size_t fi = 0; fi < mesh_.faces.size(); ++fi) {
    const BcType t = mesh_.bc[fi];
    if (t == BcType::NoSlipWall) {
      const int wi = mesh_.wall_index[fi];
      if (wi < 0 || static_cast<std::size_t>(wi) >= mesh_.walls.size())
        fail(ErrCode::InvalidParameter, "wall face has no wall group",
             "face=" + std::to_string(fi));
    }
    if (t != BcType::Interior && t != BcType::Periodic &&
        t != BcType::NoSlipWall && t != BcType::SlipWall &&
        t != BcType::SubsonicInflow && t != BcType::SubsonicOutflow &&
        t != BcType::Farfield)
      fail(ErrCode::UnsupportedBc, "unsupported boundary type");
  }
  if ((!std::isfinite(opt_.inflow.p) || !(opt_.inflow.p > 0.0)) &&
      (std::find(mesh_.bc.begin(), mesh_.bc.end(), BcType::SubsonicInflow) !=
           mesh_.bc.end() ||
       std::find(mesh_.bc.begin(), mesh_.bc.end(), BcType::Farfield) !=
           mesh_.bc.end() ||
       std::find(mesh_.bc.begin(), mesh_.bc.end(), BcType::SubsonicOutflow) !=
           mesh_.bc.end()))
    fail(ErrCode::InvalidParameter, "freestream pressure must be positive");
  s3_gas_ = gas_.ideal();
  build_reduced_s3();
  build_adjacency();
  build_face_distances();
  build_gradient_geometry();
  build_wall_geometry();
  residual_.assign(static_cast<std::size_t>(mesh_.n_cells), s2::Flux{});
  prim_.resize(static_cast<std::size_t>(mesh_.n_cells));
  grad_u_.resize(static_cast<std::size_t>(mesh_.n_cells));
  grad_v_.resize(static_cast<std::size_t>(mesh_.n_cells));
  grad_w_.resize(static_cast<std::size_t>(mesh_.n_cells));
  grad_T_.resize(static_cast<std::size_t>(mesh_.n_cells));
}

void Operator::build_reduced_s3() {
  s3_view_.n_cells = mesh_.n_cells;
  s3_view_.faces.clear();
  s3_view_.interior_faces = 0;
  s3_view_.boundary_faces = 0;
  std::vector<long long> map(mesh_.faces.size(), -1);
  std::vector<double> face_centroid;
  std::vector<long long> reduced_boundary;
  for (std::size_t fi = 0; fi < mesh_.faces.size(); ++fi) {
    const BcType t = mesh_.bc[fi];
    if (t != BcType::Interior && t != BcType::Periodic) continue;
    map[fi] = static_cast<long long>(s3_view_.faces.size());
    s3_view_.faces.push_back(mesh_.faces[fi]);
    face_centroid.push_back(mesh_.face_centroid[3 * fi + 0]);
    face_centroid.push_back(mesh_.face_centroid[3 * fi + 1]);
    face_centroid.push_back(mesh_.face_centroid[3 * fi + 2]);
    if (t == BcType::Interior)
      ++s3_view_.interior_faces;
    else {
      ++s3_view_.boundary_faces;
      reduced_boundary.push_back(map[fi]);
    }
  }
  s3_bc_.boundary_kind.assign(reduced_boundary.size(), s3::BcKind::Periodic);
  for (const PeriodicPair& pp : mesh_.periodic) {
    if (map[static_cast<std::size_t>(pp.face_a)] < 0 ||
        map[static_cast<std::size_t>(pp.face_b)] < 0)
      fail(ErrCode::InvalidMesh, "periodic pair face is not tagged Periodic",
           "pair");
    s3::PeriodicExchange ex;
    ex.face_a = map[static_cast<std::size_t>(pp.face_a)];
    ex.face_b = map[static_cast<std::size_t>(pp.face_b)];
    ex.cell_a = pp.cell_a;
    ex.cell_b = pp.cell_b;
    s3_bc_.periodic.push_back(ex);
  }
  s3_geom_.volume = mesh_.volume;
  s3_geom_.inv_volume = mesh_.inv_volume;
  s3_geom_.min_volume = 0.0;
  for (double v : mesh_.volume) {
    if (s3_geom_.min_volume == 0.0 || v < s3_geom_.min_volume)
      s3_geom_.min_volume = v;
  }
  s3_geom_.centroid = mesh_.centroid;
  s3_geom_.face_centroid = face_centroid;
  s3_assembler_ = std::make_unique<s3::detail::ResidualAssembler>(
      s3_view_, s3_bc_, s3_gas_, s3_geom_);
}

void Operator::build_adjacency() {
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  adj_.assign(nc, {});
  for (std::size_t fi = 0; fi < mesh_.faces.size(); ++fi) {
    const s2::FaceGeometry& f = mesh_.faces[fi];
    if (f.neighbour < 0) continue;
    Adj a;
    a.other = f.neighbour;
    for (int k = 0; k < 3; ++k)
      a.d[k] = mesh_.centroid[3 * static_cast<std::size_t>(f.neighbour) + k] -
               mesh_.centroid[3 * static_cast<std::size_t>(f.owner) + k];
    adj_[static_cast<std::size_t>(f.owner)].push_back(a);
    Adj b;
    b.other = f.owner;
    for (int k = 0; k < 3; ++k) b.d[k] = -a.d[k];
    adj_[static_cast<std::size_t>(f.neighbour)].push_back(b);
  }
  for (const PeriodicPair& pp : mesh_.periodic) {
    if (pp.cell_a == pp.cell_b) continue;
    const std::size_t f3a = static_cast<std::size_t>(3 * pp.face_a);
    const std::size_t f3b = static_cast<std::size_t>(3 * pp.face_b);
    const std::size_t c3a = static_cast<std::size_t>(3 * pp.cell_a);
    const std::size_t c3b = static_cast<std::size_t>(3 * pp.cell_b);
    Adj a;
    a.other = pp.cell_b;
    Adj b;
    b.other = pp.cell_a;
    for (int k = 0; k < 3; ++k) {
      a.d[k] = (mesh_.face_centroid[f3a + k] - mesh_.centroid[c3a + k]) +
               (mesh_.centroid[c3b + k] - mesh_.face_centroid[f3b + k]);
      b.d[k] = -a.d[k];
    }
    adj_[static_cast<std::size_t>(pp.cell_a)].push_back(a);
    adj_[static_cast<std::size_t>(pp.cell_b)].push_back(b);
  }
}

void Operator::build_face_distances() {
  const std::size_t nf = mesh_.faces.size();
  d_owner_.assign(nf, 0.0);
  d_other_.assign(nf, 0.0);
  for (std::size_t fi = 0; fi < nf; ++fi) {
    const s2::FaceGeometry& f = mesh_.faces[fi];
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    auto dist = [&](long long cell) {
      double s = 0.0;
      for (int k = 0; k < 3; ++k)
        s += (mesh_.face_centroid[3 * fi + k] -
              mesh_.centroid[3 * static_cast<std::size_t>(cell) + k]) *
             n[k];
      return s;
    };
    if (f.owner >= 0) d_owner_[fi] = dist(f.owner);
    if (f.neighbour >= 0) d_other_[fi] = dist(f.neighbour);
  }
}

void Operator::build_gradient_geometry() {
  gradient_geometry_.assign(static_cast<std::size_t>(mesh_.n_cells), {});
  for (long long c = 0; c < mesh_.n_cells; ++c) {
    const auto& neighbors = adj_[static_cast<std::size_t>(c)];
    // This is the ATA accumulation order used by the legacy scalar LS helper;
    // only the geometry-only pseudoinverse moves out of the residual loop.
    double ata[3][3] = {{0.0, 0.0, 0.0},
                        {0.0, 0.0, 0.0},
                        {0.0, 0.0, 0.0}};
    for (const Adj& a : neighbors)
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) ata[i][j] += a.d[i] * a.d[j];
    double inverse[3][3];
    detail::LeastSquaresGeometryCache& cache =
        gradient_geometry_[static_cast<std::size_t>(c)];
    cache.rank = s3::detail::sym3_pseudoinverse(ata, inverse);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        cache.pseudoinverse[static_cast<std::size_t>(3 * i + j)] =
            inverse[i][j];
  }
}

void Operator::build_wall_geometry() {
  wall_geometry_.assign(mesh_.faces.size(), {});
  for (std::size_t fi = 0; fi < mesh_.faces.size(); ++fi) {
    if (mesh_.bc[fi] != BcType::NoSlipWall) continue;
    const s2::FaceGeometry& f = mesh_.faces[fi];
    const long long first = f.owner;
    const double n[3] = {-f.s[0] / f.area, -f.s[1] / f.area,
                         -f.s[2] / f.area};
    auto most_aligned = [&](long long cell, long long excluded) {
      double best = -1.0;
      long long pick = -1;
      for (const Adj& a : adj_[static_cast<std::size_t>(cell)]) {
        if (a.other == excluded) continue;
        const double len = std::sqrt(a.d[0] * a.d[0] + a.d[1] * a.d[1] +
                                     a.d[2] * a.d[2]);
        if (!(len > 0.0)) continue;
        const double alignment =
            (a.d[0] * n[0] + a.d[1] * n[1] + a.d[2] * n[2]) / len;
        if (alignment > best) {
          best = alignment;
          pick = a.other;
        }
      }
      return best > 0.75 ? pick : -1;
    };

    detail::WallFaceGeometryCache& cache = wall_geometry_[fi];
    cache.second_cell = most_aligned(first, -1);
    if (cache.second_cell >= 0)
      cache.third_cell = most_aligned(cache.second_cell, first);

    double d2 = 0.0;
    if (cache.second_cell >= 0) {
      const std::size_t c1 = static_cast<std::size_t>(first);
      const std::size_t c2 = static_cast<std::size_t>(cache.second_cell);
      double dist = 0.0;
      for (int k = 0; k < 3; ++k)
        dist += (mesh_.centroid[3 * c2 + static_cast<std::size_t>(k)] -
                 mesh_.centroid[3 * c1 + static_cast<std::size_t>(k)]) *
                n[k];
      d2 = d_owner_[fi] + dist;
    }
    double d3 = 0.0;
    if (cache.second_cell >= 0 && cache.third_cell >= 0) {
      const std::size_t c2 = static_cast<std::size_t>(cache.second_cell);
      const std::size_t c3 = static_cast<std::size_t>(cache.third_cell);
      double dist = 0.0;
      for (int k = 0; k < 3; ++k)
        dist += (mesh_.centroid[3 * c3 + static_cast<std::size_t>(k)] -
                 mesh_.centroid[3 * c2 + static_cast<std::size_t>(k)]) *
                n[k];
      d3 = d2 + dist;
    }
    cache.reconstruction = detail::make_wall_reconstruction_cache(
        d_owner_[fi], d2, d3);
  }
}

void Operator::compute_primitives(const std::vector<s2::Conservative>& states,
                                  s2::Diagnostics& diag) {
  (void)diag;
  if (states.size() != static_cast<std::size_t>(mesh_.n_cells))
    fail(ErrCode::CountMismatch, "state count mismatch", "residual");
  const std::size_t count = static_cast<std::size_t>(mesh_.n_cells);
  const int threads = detail::configured_threads();
  if (threads > 1 && count >= 2048) {
    primitive_errors_.resize(count);
    std::fill(primitive_errors_.begin(), primitive_errors_.end(),
              std::exception_ptr{});
    detail::parallel_chunks(
        count, 512, threads,
        [this, &states](std::size_t begin, std::size_t end) {
          for (std::size_t c = begin; c < end; ++c) {
            try {
              const s2::Conservative& u = states[c];
              if (!std::isfinite(u.rho) || !std::isfinite(u.rho_u) ||
                  !std::isfinite(u.rho_v) || !std::isfinite(u.rho_w) ||
                  !std::isfinite(u.rho_E))
                throw S5Error(ErrCode::NonFiniteState,
                              "non-finite conservative state",
                              "cell=" + std::to_string(c));
              if (!(u.rho > 0.0))
                throw S5Error(ErrCode::NonPositiveState,
                              "non-positive density",
                              "cell=" + std::to_string(c));
              try {
                prim_[c] = detail::to_primitive(u, gas_);
              } catch (const S5Error& e) {
                throw S5Error(e.code, e.what(),
                              e.context + " cell=" + std::to_string(c));
              }
            } catch (...) {
              primitive_errors_[c] = std::current_exception();
            }
          }
        });
    for (const std::exception_ptr& error : primitive_errors_)
      if (error) std::rethrow_exception(error);
    return;
  }
  for (long long c = 0; c < mesh_.n_cells; ++c) {
    const s2::Conservative& u = states[static_cast<std::size_t>(c)];
    if (!std::isfinite(u.rho) || !std::isfinite(u.rho_u) ||
        !std::isfinite(u.rho_v) || !std::isfinite(u.rho_w) ||
        !std::isfinite(u.rho_E))
      fail(ErrCode::NonFiniteState, "non-finite conservative state",
           "cell=" + std::to_string(c));
    if (!(u.rho > 0.0))
      fail(ErrCode::NonPositiveState, "non-positive density",
           "cell=" + std::to_string(c));
    try {
      prim_[static_cast<std::size_t>(c)] = detail::to_primitive(u, gas_);
    } catch (const S5Error& e) {
      throw S5Error(e.code, e.what(), e.context + " cell=" + std::to_string(c));
    }
  }
}

void Operator::compute_gradients() {
  auto compute_cell = [this](std::size_t c) {
    const auto& nb = adj_[static_cast<std::size_t>(c)];
    const detail::LeastSquaresGeometryCache& geometry =
        gradient_geometry_[static_cast<std::size_t>(c)];
    auto grad_of = [&](auto value_of, Grad& out) {
      const double base = value_of(prim_[static_cast<std::size_t>(c)]);
      if (nb.empty()) {
        out.g[0] = out.g[1] = out.g[2] = 0.0;
        out.usable = false;
        return;
      }
      double b[3] = {0.0, 0.0, 0.0};
      // Keep the legacy neighbor order and per-component scalar accumulation.
      for (const Adj& a : nb) {
        const double dq = value_of(prim_[static_cast<std::size_t>(a.other)]) -
                          base;
        for (int i = 0; i < 3; ++i) b[i] += a.d[i] * dq;
      }
      double g[3] = {0.0, 0.0, 0.0};
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          g[i] += geometry.pseudoinverse[static_cast<std::size_t>(3 * i + j)] *
                  b[j];
      out.g[0] = g[0];
      out.g[1] = g[1];
      out.g[2] = g[2];
      out.usable = geometry.rank > 0;
    };
    grad_of([](const Prim& w) { return w.u; },
            grad_u_[static_cast<std::size_t>(c)]);
    grad_of([](const Prim& w) { return w.v; },
            grad_v_[static_cast<std::size_t>(c)]);
    grad_of([](const Prim& w) { return w.w; },
            grad_w_[c]);
    grad_of([](const Prim& w) { return w.T; },
            grad_T_[c]);
  };
  const std::size_t count = static_cast<std::size_t>(mesh_.n_cells);
  const int threads = detail::configured_threads();
  if (threads > 1 && count >= 2048) {
    detail::parallel_chunks(count, 512, threads,
                            [&compute_cell](std::size_t begin,
                                            std::size_t end) {
                              for (std::size_t c = begin; c < end; ++c)
                                compute_cell(c);
                            });
  } else {
    for (std::size_t c = 0; c < count; ++c) compute_cell(c);
  }
}

const std::vector<s2::Flux>& Operator::residual(
    const std::vector<s2::Conservative>& states, s2::Diagnostics& diag) {
  compute_primitives(states, diag);
  s3::FluxParams params;
  params.recon = opt_.recon;
  const std::vector<s2::Flux>& inv =
      s3_assembler_->assemble(states, opt_.scheme, params, diag, true);
  residual_ = inv;
  compute_gradients();

  boundary_flux_ = s2::Flux{};
  wall_measures_.clear();
  const auto& U = states;
  const std::size_t face_count = mesh_.faces.size();
  const int threads = detail::configured_threads();
  if (threads > 1 && face_count >= 2048) {
    face_work_.resize(face_count);
    detail::parallel_chunks(
        face_count, 512, threads,
        [this](std::size_t begin, std::size_t end) {
          for (std::size_t fi = begin; fi < end; ++fi) {
            FaceWork& work = face_work_[fi];
            work.active = false;
            work.error = nullptr;
            const s2::FaceGeometry& f = mesh_.faces[fi];
            const BcType t = mesh_.bc[fi];
            try {
              if (t == BcType::Interior) {
                const std::size_t a = static_cast<std::size_t>(f.owner);
                const std::size_t b = static_cast<std::size_t>(f.neighbour);
                const double n[3] = {f.s[0] / f.area, f.s[1] / f.area,
                                     f.s[2] / f.area};
                double gu[3], gv[3], gw[3], gT[3];
                for (int k = 0; k < 3; ++k) {
                  gu[k] = 0.5 * (grad_u_[a].g[k] + grad_u_[b].g[k]);
                  gv[k] = 0.5 * (grad_v_[a].g[k] + grad_v_[b].g[k]);
                  gw[k] = 0.5 * (grad_w_[a].g[k] + grad_w_[b].g[k]);
                  gT[k] = 0.5 * (grad_T_[a].g[k] + grad_T_[b].g[k]);
                }
                const double uf = 0.5 * (prim_[a].u + prim_[b].u);
                const double vf = 0.5 * (prim_[a].v + prim_[b].v);
                const double wf = 0.5 * (prim_[a].w + prim_[b].w);
                work.flux = detail::visc_flux(n, f.area, gu, gv, gw, gT,
                                              uf, vf, wf, gas_);
                work.active = true;
              } else if (t == BcType::NoSlipWall) {
                work.flux = wall_flux(static_cast<long long>(fi), work.measure);
                work.active = true;
              } else if (t == BcType::SlipWall) {
                work.flux = slip_flux(static_cast<long long>(fi));
                work.active = true;
              } else if (t != BcType::Periodic) {
                work.flux = bc_flux(static_cast<long long>(fi));
                work.active = true;
              }
            } catch (...) {
              work.error = std::current_exception();
            }
          }
        });
    for (const FaceWork& work : face_work_)
      if (work.error) std::rethrow_exception(work.error);
    // Preserve the serial face order for residual, boundary totals, and wall
    // diagnostics; only independent flux evaluation is parallel.
    for (std::size_t fi = 0; fi < face_count; ++fi) {
      const FaceWork& work = face_work_[fi];
      if (!work.active) continue;
      const s2::FaceGeometry& f = mesh_.faces[fi];
      const BcType t = mesh_.bc[fi];
      if (t == BcType::Interior) {
        const std::size_t a = static_cast<std::size_t>(f.owner);
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        residual_[a].mass -= work.flux.mass;
        residual_[a].mx -= work.flux.mx;
        residual_[a].my -= work.flux.my;
        residual_[a].mz -= work.flux.mz;
        residual_[a].energy -= work.flux.energy;
        residual_[b].mass += work.flux.mass;
        residual_[b].mx += work.flux.mx;
        residual_[b].my += work.flux.my;
        residual_[b].mz += work.flux.mz;
        residual_[b].energy += work.flux.energy;
      } else {
        detail::add(residual_[static_cast<std::size_t>(f.owner)], work.flux);
        detail::add(boundary_flux_, work.flux);
        if (t == BcType::NoSlipWall) wall_measures_.push_back(work.measure);
      }
    }
  } else {
    for (std::size_t fi = 0; fi < face_count; ++fi) {
      const s2::FaceGeometry& f = mesh_.faces[fi];
      const BcType t = mesh_.bc[fi];
      if (t == BcType::Interior) {
        const std::size_t a = static_cast<std::size_t>(f.owner);
        const std::size_t b = static_cast<std::size_t>(f.neighbour);
        const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
        double gu[3], gv[3], gw[3], gT[3];
        for (int k = 0; k < 3; ++k) {
          gu[k] = 0.5 * (grad_u_[a].g[k] + grad_u_[b].g[k]);
          gv[k] = 0.5 * (grad_v_[a].g[k] + grad_v_[b].g[k]);
          gw[k] = 0.5 * (grad_w_[a].g[k] + grad_w_[b].g[k]);
          gT[k] = 0.5 * (grad_T_[a].g[k] + grad_T_[b].g[k]);
        }
        const double uf = 0.5 * (prim_[a].u + prim_[b].u);
        const double vf = 0.5 * (prim_[a].v + prim_[b].v);
        const double wf = 0.5 * (prim_[a].w + prim_[b].w);
        const s2::Flux Fv =
            detail::visc_flux(n, f.area, gu, gv, gw, gT, uf, vf, wf, gas_);
        residual_[a].mass -= Fv.mass;
        residual_[a].mx -= Fv.mx;
        residual_[a].my -= Fv.my;
        residual_[a].mz -= Fv.mz;
        residual_[a].energy -= Fv.energy;
        residual_[b].mass += Fv.mass;
        residual_[b].mx += Fv.mx;
        residual_[b].my += Fv.my;
        residual_[b].mz += Fv.mz;
        residual_[b].energy += Fv.energy;
      } else if (t == BcType::Periodic) {
        continue;  // inviscid pair handled by S3; viscous pair below
      } else if (t == BcType::NoSlipWall) {
        WallMeasure meas;
        const s2::Flux out = wall_flux(static_cast<long long>(fi), meas);
        const std::size_t a = static_cast<std::size_t>(f.owner);
        detail::add(residual_[a], out);
        detail::add(boundary_flux_, out);
        wall_measures_.push_back(meas);
      } else if (t == BcType::SlipWall) {
        const s2::Flux out = slip_flux(static_cast<long long>(fi));
        detail::add(residual_[static_cast<std::size_t>(f.owner)], out);
        detail::add(boundary_flux_, out);
      } else {  // inflow / outflow / farfield
        const s2::Flux out = bc_flux(static_cast<long long>(fi));
        detail::add(residual_[static_cast<std::size_t>(f.owner)], out);
        detail::add(boundary_flux_, out);
      }
    }
  }

  // Viscous periodic pairs (the inviscid pair was applied once by S3).
  for (const PeriodicPair& pp : mesh_.periodic) {
    if (pp.cell_a == pp.cell_b) continue;
    const std::size_t a = static_cast<std::size_t>(pp.cell_a);
    const std::size_t b = static_cast<std::size_t>(pp.cell_b);
    const s2::FaceGeometry& f =
        mesh_.faces[static_cast<std::size_t>(pp.face_a)];
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    double gu[3], gv[3], gw[3], gT[3];
    for (int k = 0; k < 3; ++k) {
      gu[k] = 0.5 * (grad_u_[a].g[k] + grad_u_[b].g[k]);
      gv[k] = 0.5 * (grad_v_[a].g[k] + grad_v_[b].g[k]);
      gw[k] = 0.5 * (grad_w_[a].g[k] + grad_w_[b].g[k]);
      gT[k] = 0.5 * (grad_T_[a].g[k] + grad_T_[b].g[k]);
    }
    const double uf = 0.5 * (prim_[a].u + prim_[b].u);
    const double vf = 0.5 * (prim_[a].v + prim_[b].v);
    const double wf = 0.5 * (prim_[a].w + prim_[b].w);
    const s2::Flux Fv =
        detail::visc_flux(n, f.area, gu, gv, gw, gT, uf, vf, wf, gas_);
    residual_[a].mx -= Fv.mx;
    residual_[a].my -= Fv.my;
    residual_[a].mz -= Fv.mz;
    residual_[a].energy -= Fv.energy;
    residual_[b].mx += Fv.mx;
    residual_[b].my += Fv.my;
    residual_[b].mz += Fv.mz;
    residual_[b].energy += Fv.energy;
  }

  if (opt_.source) {
    for (long long c = 0; c < mesh_.n_cells; ++c) {
      const s2::Flux s =
          opt_.source(c, U[static_cast<std::size_t>(c)]);
      if (!detail::finite_flux(s))
        fail(ErrCode::NonFiniteState, "non-finite source", "cell=" + std::to_string(c));
      residual_[static_cast<std::size_t>(c)].mass -= s.mass;
      residual_[static_cast<std::size_t>(c)].mx -= s.mx;
      residual_[static_cast<std::size_t>(c)].my -= s.my;
      residual_[static_cast<std::size_t>(c)].mz -= s.mz;
      residual_[static_cast<std::size_t>(c)].energy -= s.energy;
    }
  }
  for (long long c = 0; c < mesh_.n_cells; ++c)
    if (!detail::finite_flux(residual_[static_cast<std::size_t>(c)]))
      fail(ErrCode::NonFiniteState, "non-finite residual",
           "cell=" + std::to_string(c));
  return residual_;
}

s2::Flux Operator::wall_flux(long long face, WallMeasure& meas) const {
  const std::size_t fi = static_cast<std::size_t>(face);
  const s2::FaceGeometry& f = mesh_.faces[fi];
  const std::size_t c1 = static_cast<std::size_t>(f.owner);
  const int wi = mesh_.wall_index[fi];
  const WallGroup& wg = mesh_.walls[static_cast<std::size_t>(wi)];
  const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
  const detail::WallFaceGeometryCache& wall = wall_geometry_[fi];
  const long long c2l = wall.second_cell;
  const long long c3l = wall.third_cell;
  const detail::WallReconstructionCache& reconstruction = wall.reconstruction;

  const double uw[3] = {wg.moving ? wg.velocity[0] : 0.0,
                        wg.moving ? wg.velocity[1] : 0.0,
                        wg.moving ? wg.velocity[2] : 0.0};
  const Prim& q1 = prim_[c1];
  double G[3][3];
  const double* cell_g[3] = {grad_u_[c1].g, grad_v_[c1].g, grad_w_[c1].g};
  for (int i = 0; i < 3; ++i) {
    const double* gi = cell_g[i];
    const double phi_w = uw[i];
    const double phi1 = (i == 0 ? q1.u : (i == 1 ? q1.v : q1.w));
    const double phi2 =
        c2l >= 0 ? (i == 0 ? prim_[static_cast<std::size_t>(c2l)].u
                           : (i == 1 ? prim_[static_cast<std::size_t>(c2l)].v
                                     : prim_[static_cast<std::size_t>(c2l)].w))
                 : phi1;
    const double phi3 =
        c3l >= 0 ? (i == 0 ? prim_[static_cast<std::size_t>(c3l)].u
                           : (i == 1 ? prim_[static_cast<std::size_t>(c3l)].v
                                     : prim_[static_cast<std::size_t>(c3l)].w))
                 : phi2;
    const double b = c3l >= 0
                         ? detail::wall_derivative_avg(reconstruction, phi_w,
                                                       phi1, phi2, phi3)
                         : detail::wall_derivative(reconstruction, phi_w, phi1,
                                                   phi2, c2l >= 0);
    const double gn = gi[0] * n[0] + gi[1] * n[1] + gi[2] * n[2];
    for (int j = 0; j < 3; ++j)
      G[i][j] = (gi[j] - gn * n[j]) - b * n[j];
  }
  double m[3];
  detail::stress_velocity(n, G[0], G[1], G[2], gas_.mu, m);
  double qn = 0.0;
  if (wg.isothermal) {
    const double T2 = c2l >= 0 ? prim_[static_cast<std::size_t>(c2l)].T : q1.T;
    const double T3 = c3l >= 0 ? prim_[static_cast<std::size_t>(c3l)].T : T2;
    const double dT =
        c3l >= 0 ? detail::wall_derivative_avg(reconstruction, wg.T_wall, q1.T,
                                               T2, T3)
                 : detail::wall_derivative(reconstruction, wg.T_wall, q1.T, T2,
                                           c2l >= 0);
    // q . n = -kappa dT/dn and dT/dn = -dT/ds.
    qn = gas_.kappa * dT;
  } else {
    qn = 0.0;  // adiabatic: exact +0.0
  }
  const double work = uw[0] * m[0] + uw[1] * m[1] + uw[2] * m[2];
  s2::Flux out;
  out.mass = 0.0;
  out.mx = (q1.p * n[0] - m[0]) * f.area;
  out.my = (q1.p * n[1] - m[1]) * f.area;
  out.mz = (q1.p * n[2] - m[2]) * f.area;
  out.energy = (qn - work) * f.area;
  meas.face = face;
  meas.wall = wi;
  meas.isothermal = wg.isothermal;
  meas.T_face = wg.isothermal ? wg.T_wall : q1.T;
  meas.Q_w = qn;
  meas.W_w = -work;
  meas.tau_n = std::sqrt(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
  meas.tau_t = detail::tangential_traction_norm(m, n);
  meas.mass_flux = out.mass;  // exact +0.0: no penetration
  meas.velocity_wall[0] = uw[0];
  meas.velocity_wall[1] = uw[1];
  meas.velocity_wall[2] = uw[2];
  return out;
}

s2::Flux Operator::slip_flux(long long face) const {
  const std::size_t fi = static_cast<std::size_t>(face);
  const s2::FaceGeometry& f = mesh_.faces[fi];
  const std::size_t a = static_cast<std::size_t>(f.owner);
  const Prim& w = prim_[a];
  const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
  const double un = w.u * n[0] + w.v * n[1] + w.w * n[2];
  Prim g = w;
  g.u = w.u - 2.0 * un * n[0];
  g.v = w.v - 2.0 * un * n[1];
  g.w = w.w - 2.0 * un * n[2];
  const s2::Conservative gc = detail::to_conservative(g, gas_);
  const s2::Conservative lc = detail::to_conservative(w, gas_);
  return detail::rusanov(lc, w, gc, g, f);
}

s2::Flux Operator::bc_flux(long long face) const {
  const std::size_t fi = static_cast<std::size_t>(face);
  const s2::FaceGeometry& f = mesh_.faces[fi];
  const std::size_t a = static_cast<std::size_t>(f.owner);
  const Prim& w = prim_[a];
  const BcType t = mesh_.bc[fi];
  const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
  Prim face_w = bc_face_state(w, gas_, opt_.inflow, opt_.p_back, n, t);
  const s2::Conservative state =
      detail::to_conservative(face_w, gas_);
  const s2::Conservative owner_state = detail::to_conservative(w, gas_);
  s2::Flux out = detail::rusanov(owner_state, w, state, face_w, f);
  // Viscous flux.  The cell least-squares gradient is built from interior
  // neighbours only, so it is blind to the characteristic face state: a
  // spatially uniform offset of the conservative state would give a zero
  // normal derivative and hence no boundary viscous flux, leaving the steady
  // operator with a near-null uniform mode (measured: rho_w / rho_E ratios
  // 1e-6 relative to rho=1.8).  Blazek (§9.5) replaces the normal derivative
  // at a boundary face by the one-sided difference to the face state,
  // d(phi)/dn = (phi_face - phi_owner)/d1, while retaining the tangential
  // part of the cell gradient.  A uniform freestream still gives a zero
  // one-sided difference, so exactness is preserved.
  double G[3][3], gT[3];
  for (int k = 0; k < 3; ++k) {
    G[0][k] = grad_u_[a].g[k];
    G[1][k] = grad_v_[a].g[k];
    G[2][k] = grad_w_[a].g[k];
    gT[k] = grad_T_[a].g[k];
  }
  const double d1 = d_owner_[fi];
  if (d1 > 0.0) {
    const double phi_owner[4] = {w.u, w.v, w.w, w.T};
    const double phi_face[4] = {face_w.u, face_w.v, face_w.w, face_w.T};
    double* Gg[4] = {G[0], G[1], G[2], gT};
    for (int i = 0; i < 4; ++i) {
      const double gn =
          Gg[i][0] * n[0] + Gg[i][1] * n[1] + Gg[i][2] * n[2];
      const double dphidn = (phi_face[i] - phi_owner[i]) / d1;
      const double corr = dphidn - gn;
      for (int k = 0; k < 3; ++k) Gg[i][k] += corr * n[k];
    }
  }
  const s2::Flux Fv =
      detail::visc_flux(n, f.area, G[0], G[1], G[2], gT, w.u, w.v, w.w, gas_);
  out.mass -= Fv.mass;
  out.mx -= Fv.mx;
  out.my -= Fv.my;
  out.mz -= Fv.mz;
  out.energy -= Fv.energy;
  return out;
}

void Operator::cell_gradient(long long cell, double gu[3], double gv[3],
                             double gw[3], double gT[3]) const {
  if (cell < 0 || cell >= mesh_.n_cells)
    fail(ErrCode::CountMismatch, "cell index out of range", "gradient");
  const std::size_t c = static_cast<std::size_t>(cell);
  for (int k = 0; k < 3; ++k) {
    gu[k] = grad_u_[c].g[k];
    gv[k] = grad_v_[c].g[k];
    gw[k] = grad_w_[c].g[k];
    gT[k] = grad_T_[c].g[k];
  }
}

s2::Flux Operator::face_viscous_flux(long long face) const {
  if (face < 0 || static_cast<std::size_t>(face) >= mesh_.faces.size())
    fail(ErrCode::CountMismatch, "face index out of range", "viscous flux");
  const s2::FaceGeometry& f = mesh_.faces[static_cast<std::size_t>(face)];
  if (f.neighbour < 0)
    fail(ErrCode::InvalidParameter,
         "face_viscous_flux requires an interior or periodic-owner face",
         "viscous flux");
  const std::size_t a = static_cast<std::size_t>(f.owner);
  const std::size_t b = static_cast<std::size_t>(f.neighbour);
  const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
  double gu[3], gv[3], gw[3], gT[3];
  for (int k = 0; k < 3; ++k) {
    gu[k] = 0.5 * (grad_u_[a].g[k] + grad_u_[b].g[k]);
    gv[k] = 0.5 * (grad_v_[a].g[k] + grad_v_[b].g[k]);
    gw[k] = 0.5 * (grad_w_[a].g[k] + grad_w_[b].g[k]);
    gT[k] = 0.5 * (grad_T_[a].g[k] + grad_T_[b].g[k]);
  }
  const double uf = 0.5 * (prim_[a].u + prim_[b].u);
  const double vf = 0.5 * (prim_[a].v + prim_[b].v);
  const double wf = 0.5 * (prim_[a].w + prim_[b].w);
  return detail::visc_flux(n, f.area, gu, gv, gw, gT, uf, vf, wf, gas_);
}

void Operator::stable_dt_all(const std::vector<s2::Conservative>& states,
                             double cfl, std::vector<double>& dt) const {
  if (!(cfl > 0.0) || !std::isfinite(cfl))
    fail(ErrCode::InvalidParameter, "cfl must be positive");
  if (states.size() != static_cast<std::size_t>(mesh_.n_cells))
    fail(ErrCode::CountMismatch, "state count mismatch", "stable_dt_all");
  const std::size_t nc = static_cast<std::size_t>(mesh_.n_cells);
  std::vector<double> speed_sum(nc, 0.0);
  std::vector<Prim> w(nc);
  for (std::size_t c = 0; c < nc; ++c)
    w[c] = detail::to_primitive(states[c], gas_);
  for (const s2::FaceGeometry& f : mesh_.faces) {
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    const Prim& a = w[static_cast<std::size_t>(f.owner)];
    double wave = std::fabs(a.u * n[0] + a.v * n[1] + a.w * n[2]) + a.a;
    if (f.neighbour >= 0) {
      const Prim& b = w[static_cast<std::size_t>(f.neighbour)];
      wave = std::fmax(wave, std::fabs(b.u * n[0] + b.v * n[1] + b.w * n[2]) +
                                 b.a);
    }
    speed_sum[static_cast<std::size_t>(f.owner)] += wave * f.area;
    if (f.neighbour >= 0)
      speed_sum[static_cast<std::size_t>(f.neighbour)] += wave * f.area;
  }
  dt.assign(nc, 0.0);
  for (std::size_t c = 0; c < nc; ++c) {
    const Prim& q = w[c];
    const double nu = gas_.mu / q.rho;
    const double alpha = gas_.kappa / (q.rho * gas_.cp());
    const double h = mesh_.h[c];
    const double dt_diff = cfl * h * h / (2.0 * (nu + alpha));
    const double dt_ac = cfl * mesh_.volume[c] / speed_sum[c];
    dt[c] = std::fmin(dt_ac, dt_diff);
    if (!std::isfinite(dt[c]) || !(dt[c] > 0.0))
      fail(ErrCode::InvalidParameter, "non-positive local dt", "stable_dt_all");
  }
}

double Operator::stable_dt(const std::vector<s2::Conservative>& states,
                           double cfl, s2::Diagnostics& diag) const {
  if (!(cfl > 0.0) || !std::isfinite(cfl))
    fail(ErrCode::InvalidParameter, "cfl must be positive");
  if (states.size() != static_cast<std::size_t>(mesh_.n_cells))
    fail(ErrCode::CountMismatch, "state count mismatch", "stable_dt");
  double dt = std::numeric_limits<double>::infinity();
  std::vector<double> speed_sum(static_cast<std::size_t>(mesh_.n_cells), 0.0);
  std::vector<Prim> w(static_cast<std::size_t>(mesh_.n_cells));
  for (long long c = 0; c < mesh_.n_cells; ++c) {
    w[static_cast<std::size_t>(c)] =
        detail::to_primitive(states[static_cast<std::size_t>(c)], gas_);
  }
  for (const s2::FaceGeometry& f : mesh_.faces) {
    const double n[3] = {f.s[0] / f.area, f.s[1] / f.area, f.s[2] / f.area};
    const Prim& a = w[static_cast<std::size_t>(f.owner)];
    double wave = std::fabs(a.u * n[0] + a.v * n[1] + a.w * n[2]) + a.a;
    if (f.neighbour >= 0) {
      const Prim& b = w[static_cast<std::size_t>(f.neighbour)];
      wave = std::fmax(wave, std::fabs(b.u * n[0] + b.v * n[1] + b.w * n[2]) +
                                 b.a);
    }
    speed_sum[static_cast<std::size_t>(f.owner)] += wave * f.area;
    if (f.neighbour >= 0)
      speed_sum[static_cast<std::size_t>(f.neighbour)] += wave * f.area;
  }
  for (long long c = 0; c < mesh_.n_cells; ++c) {
    const Prim& q = w[static_cast<std::size_t>(c)];
    const double nu = gas_.mu / q.rho;
    const double alpha = gas_.kappa / (q.rho * gas_.cp());
    const double h = mesh_.h[static_cast<std::size_t>(c)];
    const double dt_diff = cfl * h * h / (2.0 * (nu + alpha));
    const double dt_ac = cfl * mesh_.volume[static_cast<std::size_t>(c)] /
                         speed_sum[static_cast<std::size_t>(c)];
    dt = std::fmin(dt, std::fmin(dt_ac, dt_diff));
  }
  if (!std::isfinite(dt) || !(dt > 0.0))
    fail(ErrCode::InvalidParameter, "non-positive or non-finite dt", "stable_dt");
  return dt;
}

}  // namespace s5
