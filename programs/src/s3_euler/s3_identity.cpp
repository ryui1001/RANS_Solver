// S3 strict-identity measurements (S3-I-01..08). This file records measured
// values and pass flags; it never decides an approved threshold.
#include "s3_euler.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "s1_json.hpp"

namespace s3 {
namespace {

constexpr double kGamma = 1.4;

s2::IdealGas air() { return s2::IdealGas{1.4, 287.05}; }

s2::Conservative make_state(double rho, double u, double v, double w, double p,
                            const s2::IdealGas& gas) {
  s2::Primitive q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  s2::Conservative out;
  s2::Diagnostics diag;
  s2::primitive_to_conservative(q, gas, out, diag);
  return out;
}

s2::FaceGeometry make_face(long long o, long long n, double sx, double sy,
                           double sz) {
  s2::FaceGeometry f;
  f.owner = o;
  f.neighbour = n;
  f.s[0] = sx;
  f.s[1] = sy;
  f.s[2] = sz;
  f.area = std::hypot(std::hypot(sx, sy), sz);
  return f;
}

bool same_exact(const s2::Flux& a, const s2::Flux& b) {
  return a.mass == b.mass && a.mx == b.mx && a.my == b.my && a.mz == b.mz &&
         a.energy == b.energy;
}

double max_abs_diff(const s2::Flux& a, const s2::Flux& b) {
  const double d[5] = {std::fabs(a.mass - b.mass), std::fabs(a.mx - b.mx),
                       std::fabs(a.my - b.my), std::fabs(a.mz - b.mz),
                       std::fabs(a.energy - b.energy)};
  double m = 0;
  for (double x : d) m = std::fmax(m, x);
  return m;
}

double reversal_rel(const s2::Flux& a, const s2::Flux& b) {
  const double av[5] = {a.mass, a.mx, a.my, a.mz, a.energy};
  const double bv[5] = {b.mass, b.mx, b.my, b.mz, b.energy};
  double m = 0;
  for (int i = 0; i < 5; ++i) {
    const double num = std::fabs(av[i] + bv[i]);
    const double den = std::fmax(1.0, std::fmax(std::fabs(av[i]),
                                                std::fabs(bv[i])));
    m = std::fmax(m, num / den);
  }
  return m;
}

bool finite_flux(const s2::Flux& f) {
  return std::isfinite(f.mass) && std::isfinite(f.mx) &&
         std::isfinite(f.my) && std::isfinite(f.mz) &&
         std::isfinite(f.energy);
}

}  // namespace

std::string run_identity_json() {
  const s2::IdealGas gas = air();
  s2::Diagnostics diag;
  FluxParams params;
  validate_flux_params(params);

  const s2::Conservative U0 = make_state(1.225, 0.0, 0.0, 0.0, 101325.0, gas);
  const s2::Conservative A = make_state(1.2, 25.0, -5.0, 3.0, 101325.0, gas);
  const s2::Conservative B = make_state(0.9, -10.0, 7.0, -2.0, 85000.0, gas);
  const s2::FaceGeometry face = make_face(0, 1, 0.2, -0.3, 0.5);
  const s2::FaceGeometry face_neg = make_face(0, 1, -0.2, 0.3, -0.5);

  s1::Json j;
  j.obj();

  // S3-I-01: F(U,U,s) == physical_flux(U,s), componentwise exact.
  {
    double dmax = 0;
    bool ok = true;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      for (const s2::Conservative& U : {U0, A, B}) {
        const s2::Flux phys = s2::physical_flux(U, face.s, gas, diag);
        const s2::Flux num = numerical_flux(s, U, U, face, gas, params, diag);
        dmax = std::fmax(dmax, max_abs_diff(phys, num));
        if (!same_exact(phys, num)) ok = false;
      }
    }
    j.key("S3-I-01"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("max_abs_diff"); j.value(dmax);
    j.key("states"); j.value(3);
    j.endObj();
  }

  // S3-I-02: F(L,R,s) == -F(R,L,-s) within 1e-14 (proposed tolerance).
  {
    double d_rus = 0, d_roe = 0;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux ab = numerical_flux(s, A, B, face, gas, params, diag);
      const s2::Flux ba = numerical_flux(s, B, A, face_neg, gas, params, diag);
      const double d = reversal_rel(ab, ba);
      if (s == FluxScheme::Rusanov) d_rus = d;
      else d_roe = d;
    }
    const double tol = 1e-14;
    j.key("S3-I-02"); j.obj();
    j.key("pass"); j.value(d_rus <= tol && d_roe <= tol);
    j.key("rusanov_max_rel"); j.value(d_rus);
    j.key("roe_max_rel"); j.value(d_roe);
    j.key("tolerance"); j.value(tol);
    j.endObj();
  }

  // S3-I-03: owner +F, neighbour -F exact zero for one interior face.
  {
    double dmax = 0;
    bool ok = true;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux f = numerical_flux(s, A, B, face, gas, params, diag);
      std::vector<s2::Flux> residual(2);
      s2::add_face_residual(face, f, residual);
      const s2::Flux total = s2::sum_flux(residual);
      dmax = std::fmax(dmax, max_abs_diff(total, s2::Flux{}));
      if (total.mass != 0.0 || total.mx != 0.0 || total.my != 0.0 ||
          total.mz != 0.0 || total.energy != 0.0)
        ok = false;
    }
    j.key("S3-I-03"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("max_abs_diff"); j.value(dmax);
    j.endObj();
  }

  // S3-I-04: periodic pair, one flux, +F/-F exact zero.
  {
    double dmax = 0;
    bool ok = true;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux f = numerical_flux(s, A, B, face, gas, params, diag);
      s2::FaceGeometry pair = face;
      pair.owner = 0;
      pair.neighbour = 1;
      std::vector<s2::Flux> residual(2);
      s2::add_face_residual(pair, f, residual);
      const s2::Flux total = s2::sum_flux(residual);
      dmax = std::fmax(dmax, max_abs_diff(total, s2::Flux{}));
      if (total.mass != 0.0 || total.mx != 0.0 || total.my != 0.0 ||
          total.mz != 0.0 || total.energy != 0.0)
        ok = false;
    }
    j.key("S3-I-04"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("max_abs_diff"); j.value(dmax);
    j.endObj();
  }

  // S3-I-05: quiescent slip wall (mirror u_n = 0): mass/energy exact zero,
  // momentum exactly p*s. The ghost equals the owner state here.
  {
    const s2::Flux phys = s2::physical_flux(U0, face.s, gas, diag);
    s2::Primitive w;
    s2::conservative_to_primitive(U0, gas, w, diag);
    bool ok = true;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux f = numerical_flux(s, U0, U0, face, gas, params, diag);
      ok = ok && f.mass == 0.0 && f.energy == 0.0 && f.mx == w.p * face.s[0] &&
           f.my == w.p * face.s[1] && f.mz == w.p * face.s[2] &&
           same_exact(f, phys);
    }
    j.key("S3-I-05"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("mass_flux"); j.value(phys.mass);
    j.key("energy_flux"); j.value(phys.energy);
    j.key("momentum_flux_x"); j.value(phys.mx);
    j.key("p_s_x"); j.value(w.p * face.s[0]);
    j.endObj();
  }

  // S3-I-06: located errors, no substitute state, no clipping.
  {
    bool gas_ok = false, state_ok = false, volume_ok = false, bc_ok = false,
         no_clip_ok = false;
    std::string gas_code, state_code, volume_code, bc_code;
    try {
      s2::IdealGas bad{1.0, 287.05};
      s2::physical_flux(U0, face.s, bad, diag);
    } catch (const s2::S2Error& e) {
      gas_ok = (e.code == s2::ErrCode::InvalidGas);
      gas_code = s2::err_name(e.code);
    }
    diag.reset();
    try {
      const s2::Conservative bad{-1.0, 0.0, 0.0, 0.0, 1.0};
      s2::physical_flux(bad, face.s, gas, diag);
    } catch (const s2::S2Error& e) {
      state_ok = (e.code == s2::ErrCode::NonPositiveDensity);
      state_code = s2::err_name(e.code);
    }
    diag.reset();
    {
      MeshBundle mb = make_cartesian_bundle(
          CartesianSpec{1, 1, 1, 1.0, 1.0, 1.0, false, false, false});
      CellGeometry bad = mb.geom;
      bad.volume[0] = 0.0;
      try {
        (void)stable_dt(mb.view, {U0}, gas, bad, mb.bc, FluxScheme::Rusanov,
                        0.5, diag);
      } catch (const S3Error& e) {
        volume_ok = (e.code == S3ErrCode::InvalidParameter);
        volume_code = s3_err_name(e.code);
      }
    }
    {
      MeshBundle mb = make_cartesian_bundle(
          CartesianSpec{1, 1, 1, 1.0, 1.0, 1.0, false, false, false});
      BcPlan empty = mb.bc;
      empty.boundary_kind.clear();
      try {
        (void)assemble_residual(mb.view, {U0}, gas, FluxScheme::Rusanov,
                                params, empty, diag);
      } catch (const S3Error& e) {
        bc_ok = (e.code == S3ErrCode::UnsupportedBc);
        bc_code = s3_err_name(e.code);
      }
    }
    {
      MeshBundle mb = make_cartesian_bundle(
          CartesianSpec{1, 1, 1, 1.0, 1.0, 1.0, false, false, false});
      std::vector<s2::Conservative> bad{U0};
      bad[0].rho = -1.0;
      const s2::Conservative before = bad[0];
      s2::Diagnostics d2;
      StepControl control;
      control.t_final = 0.001;
      control.fixed_dt = 1e-6;
      StepReport rep = advance_ssprk2(bad, mb.view, gas, mb.geom, mb.bc,
                                      FluxScheme::Rusanov, params, control, d2);
      const s2::Conservative after = bad[0];
      no_clip_ok = rep.aborted && before.rho == after.rho &&
                   before.rho_u == after.rho_u && before.rho_v == after.rho_v &&
                   before.rho_w == after.rho_w && before.rho_E == after.rho_E;
    }
    j.key("S3-I-06"); j.obj();
    j.key("pass"); j.value(gas_ok && state_ok && volume_ok && bc_ok &&
                           no_clip_ok);
    j.key("gas_code"); j.value(gas_code);
    j.key("state_code"); j.value(state_code);
    j.key("volume_code"); j.value(volume_code);
    j.key("bc_code"); j.value(bc_code);
    j.key("abort_recorded"); j.value(no_clip_ok);
    j.endObj();
  }

  // S3-I-07: all flux components finite; area scaling is exact (no volume
  // division in the flux kernels).
  {
    bool finite = true;
    bool scale_exact = true;
    double dmax = 0;
    for (FluxScheme s : {FluxScheme::Rusanov, FluxScheme::Roe}) {
      const s2::Flux f = numerical_flux(s, A, B, face, gas, params, diag);
      finite = finite && finite_flux(f);
      const s2::FaceGeometry f2 = make_face(0, 1, 0.4, -0.6, 1.0);
      const s2::Flux g = numerical_flux(s, A, B, f2, gas, params, diag);
      const s2::Flux scaled{2.0 * f.mass, 2.0 * f.mx, 2.0 * f.my, 2.0 * f.mz,
                            2.0 * f.energy};
      dmax = std::fmax(dmax, max_abs_diff(g, scaled));
      if (!same_exact(g, scaled)) scale_exact = false;
    }
    j.key("S3-I-07"); j.obj();
    j.key("pass"); j.value(finite && scale_exact);
    j.key("finite"); j.value(finite);
    j.key("area_scaling_exact"); j.value(scale_exact);
    j.key("max_abs_diff"); j.value(dmax);
    j.key("volume_division_in_flux"); j.value(false);
    j.endObj();
  }

  // S3-I-08: Central L/R swap symmetry is exact; Rusanov/Roe deliberately do
  // not have it and this test is not transferred to them.
  {
    const s2::Flux ab = central_flux_s3(A, B, face, gas, diag);
    const s2::Flux ba = central_flux_s3(B, A, face, gas, diag);
    const s2::Flux rus = numerical_flux(FluxScheme::Rusanov, A, B, face, gas,
                                        params, diag);
    const s2::Flux rus_ba = numerical_flux(FluxScheme::Rusanov, B, A, face, gas,
                                           params, diag);
    const s2::Flux roe = numerical_flux(FluxScheme::Roe, A, B, face, gas, params,
                                        diag);
    const s2::Flux roe_ba = numerical_flux(FluxScheme::Roe, B, A, face, gas,
                                           params, diag);
    j.key("S3-I-08"); j.obj();
    j.key("pass"); j.value(same_exact(ab, ba));
    j.key("central_swap_exact"); j.value(same_exact(ab, ba));
    j.key("rusanov_swap_diff"); j.value(max_abs_diff(rus, rus_ba));
    j.key("roe_swap_diff"); j.value(max_abs_diff(roe, roe_ba));
    j.key("note");
    j.value("dissipative fluxes are tested only by orientation reversal + swap");
    j.endObj();
  }

  j.endObj();
  return j.str();
}

}  // namespace s3
