// S2 flux/residual implementation. Physical flux uses the area vector directly:
//   mass      = rho (u·s)
//   momentum  = rho u_i (u·s) + p s_i
//   energy    = (rho E + p)(u·s)
// Central flux is 0.5*(F_L+F_R) with the same owner-outward s for both states.
// Residual accounting is owner += F, neighbour -= F. No volume division, no
// time integration, no boundary ghost values.
#include "s2_flux.hpp"

#include <cmath>
#include <sstream>
#include <string>

namespace s2 {
namespace {

[[noreturn]] void fail(Diagnostics& diag, ErrCode code, long long cell,
                       long long face, int component, const std::string& detail) {
  diag.record(code, cell, face, component, detail);
  std::ostringstream ctx;
  if (cell >= 0) ctx << "cell=" << cell;
  if (face >= 0) ctx << (ctx.tellp() > 0 ? " " : "") << "face=" << face;
  if (component >= 0)
    ctx << (ctx.tellp() > 0 ? " " : "") << "component=" << component;
  if (ctx.tellp() == 0) ctx << "flux";
  throw S2Error(code, detail, ctx.str());
}

void check_finite_flux(const Flux& f, Diagnostics& diag, long long face) {
  const double v[5] = {f.mass, f.mx, f.my, f.mz, f.energy};
  for (int i = 0; i < 5; ++i)
    if (!std::isfinite(v[i]))
      fail(diag, ErrCode::NonFiniteState, -1, face, i,
           "non-finite flux component");
}

Flux average(const Flux& a, const Flux& b) {
  Flux f;
  f.mass = 0.5 * (a.mass + b.mass);
  f.mx = 0.5 * (a.mx + b.mx);
  f.my = 0.5 * (a.my + b.my);
  f.mz = 0.5 * (a.mz + b.mz);
  f.energy = 0.5 * (a.energy + b.energy);
  return f;
}

}  // namespace

Flux physical_flux(const Conservative& u, const double s[3],
                   const IdealGas& gas, Diagnostics& diag) {
  Primitive w;
  conservative_to_primitive(u, gas, w, diag);
  for (int i = 0; i < 3; ++i)
    if (!std::isfinite(s[i]))
      fail(diag, ErrCode::FaceGeometry, -1, -1, i,
           "non-finite face area vector");

  const double vn = w.u * s[0] + w.v * s[1] + w.w * s[2];
  Flux f;
  f.mass = w.rho * vn;
  f.mx = w.rho * w.u * vn + w.p * s[0];
  f.my = w.rho * w.v * vn + w.p * s[1];
  f.mz = w.rho * w.w * vn + w.p * s[2];
  f.energy = (u.rho_E + w.p) * vn;
  check_finite_flux(f, diag, -1);
  return f;
}

Flux central_flux(const Conservative& left, const Conservative& right,
                  const FaceGeometry& face, const IdealGas& gas,
                  Diagnostics& diag) {
  if (face.owner < 0 || face.neighbour < 0 || face.owner == face.neighbour)
    fail(diag, ErrCode::FaceGeometry, -1, face.owner, -1,
         "central flux requires two distinct interior owners");
  for (int i = 0; i < 3; ++i)
    if (!std::isfinite(face.s[i]))
      fail(diag, ErrCode::FaceGeometry, -1, face.owner, i,
           "non-finite face area vector");
  if (!std::isfinite(face.area) || !(face.area > 0.0))
    fail(diag, ErrCode::FaceGeometry, -1, face.owner, -1,
         "face area must be positive and finite");

  const Flux a = physical_flux(left, face.s, gas, diag);
  const Flux b = physical_flux(right, face.s, gas, diag);
  Flux f = average(a, b);
  check_finite_flux(f, diag, face.owner);
  return f;
}

void add_face_residual(const FaceGeometry& face, const Flux& f,
                       std::vector<Flux>& residual) {
  if (face.owner < 0 || static_cast<std::size_t>(face.owner) >= residual.size() ||
      face.neighbour < 0 ||
      static_cast<std::size_t>(face.neighbour) >= residual.size())
    throw S2Error(ErrCode::IndexOutOfRange,
                  "residual face index out of range");
  Flux& o = residual[static_cast<std::size_t>(face.owner)];
  o.mass += f.mass;
  o.mx += f.mx;
  o.my += f.my;
  o.mz += f.mz;
  o.energy += f.energy;
  Flux& n = residual[static_cast<std::size_t>(face.neighbour)];
  n.mass -= f.mass;
  n.mx -= f.mx;
  n.my -= f.my;
  n.mz -= f.mz;
  n.energy -= f.energy;
}

std::vector<Flux> assemble_residual(const MeshView& view,
                                    const std::vector<Conservative>& states,
                                    const IdealGas& gas, Diagnostics& diag) {
  if (states.size() != static_cast<std::size_t>(view.n_cells) ||
      view.n_cells < 0)
    fail(diag, ErrCode::CountMismatch, -1, -1, -1,
         "state count does not match mesh cell count");
  std::string why;
  if (!valid_gas(gas, &why))
    fail(diag, ErrCode::InvalidGas, -1, -1, -1, why);

  const long long errors_before = diag.total_errors();
  diag.cells_checked += view.n_cells;
  for (long long c = 0; c < view.n_cells; ++c) {
    const Conservative& u = states[static_cast<std::size_t>(c)];
    validate_conservative(u, gas, diag, c);
  }
  if (diag.total_errors() > errors_before)
    throw S2Error(diag.first_code, diag.first_detail,
                  "cell=" + std::to_string(diag.first_cell));

  std::vector<Flux> residual(static_cast<std::size_t>(view.n_cells));
  for (std::size_t fi = 0; fi < view.faces.size(); ++fi) {
    const FaceGeometry& f = view.faces[fi];
    const long long face = static_cast<long long>(fi);
    if (f.owner < 0 || static_cast<std::size_t>(f.owner) >= residual.size() ||
        (f.neighbour >= 0 &&
         static_cast<std::size_t>(f.neighbour) >= residual.size()))
      fail(diag, ErrCode::IndexOutOfRange, -1, face, -1,
           "face owner/neighbour index out of range");
    if (f.neighbour < 0) continue;  // boundary faces are listed, not fluxed
    if (!(f.owner < f.neighbour))
      fail(diag, ErrCode::FaceGeometry, -1, face, -1,
           "owner must be lower than neighbour");
    const Conservative& L = states[static_cast<std::size_t>(f.owner)];
    const Conservative& R = states[static_cast<std::size_t>(f.neighbour)];
    const Flux flux = central_flux(L, R, f, gas, diag);
    add_face_residual(f, flux, residual);
    ++diag.interior_faces;
  }
  return residual;
}

Flux sum_flux(const std::vector<Flux>& residual) {
  Flux total;
  for (const Flux& f : residual) {
    total.mass += f.mass;
    total.mx += f.mx;
    total.my += f.my;
    total.mz += f.mz;
    total.energy += f.energy;
  }
  return total;
}

double flux_l1(const Flux& f) {
  return std::fabs(f.mass) + std::fabs(f.mx) + std::fabs(f.my) + std::fabs(f.mz) +
         std::fabs(f.energy);
}

}  // namespace s2
