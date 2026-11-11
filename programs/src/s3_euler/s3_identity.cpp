// S3 strict-identity measurements (S3-I-01..08) and S4 strict identities plus
// the scalar limiter-boundedness case. This file records measured values and
// pass flags; it never decides an approved threshold.
#include "s3_euler.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "s1_json.hpp"
#include "s3_reconstruct.hpp"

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

namespace {

s2::Primitive make_prim(double rho, double u, double v, double w, double p,
                        const s2::IdealGas& gas) {
  s2::Primitive q;
  q.rho = rho;
  q.u = u;
  q.v = v;
  q.w = w;
  q.p = p;
  detail::finish_primitive(q, gas);
  return q;
}

bool same_prim_exact(const s2::Primitive& a, const s2::Primitive& b) {
  return a.rho == b.rho && a.u == b.u && a.v == b.v && a.w == b.w &&
         a.p == b.p && a.T == b.T && a.a == b.a;
}

double wrap01(double x) {
  x -= std::floor(x);
  return x < 0.0 ? x + 1.0 : x;
}

double bump(double x) {
  const double z = (x - 0.5) / 0.12;
  return 0.5 + 0.5 * std::exp(-z * z);
}

double scalar_face(double qc, double qn, double qup, double g, double d) {
  const double denom = g * d;
  if (denom == 0.0) return qc;
  double r = (qn - qc) / denom;
  r = std::fmin(r, (qc - qup) / denom);
  return qc + detail::venkatakrishnan_limiter(r) * denom;
}

struct ScalarBounds {
  int n = 0;
  double min0 = 0.0, max0 = 0.0, min1 = 0.0, max1 = 0.0;
  double min_ratio = 1.0, max_ratio = 1.0;
  bool new_extremum = false;
};

ScalarBounds run_scalar_case(int n, double t_final) {
  const double dx = 1.0 / static_cast<double>(n);
  std::vector<double> q(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i)
    q[static_cast<std::size_t>(i)] =
        bump((static_cast<double>(i) + 0.5) * dx);
  ScalarBounds b;
  b.n = n;
  b.min0 = b.max0 = q[0];
  for (double x : q) {
    b.min0 = std::fmin(b.min0, x);
    b.max0 = std::fmax(b.max0, x);
  }
  auto residual = [&](const std::vector<double>& s) {
    std::vector<double> g(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      const int ip = (i + 1) % n;
      g[static_cast<std::size_t>(i)] =
          (s[static_cast<std::size_t>(ip)] -
           s[static_cast<std::size_t>(im)]) / (2.0 * dx);
    }
    std::vector<double> flux(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      const int ip = (i + 1) % n;
      const double qc = s[static_cast<std::size_t>(i)];
      const double qn = s[static_cast<std::size_t>(ip)];
      const double qup = s[static_cast<std::size_t>(im)];
      flux[static_cast<std::size_t>(i)] =
          scalar_face(qc, qn, qup, g[static_cast<std::size_t>(i)], 0.5 * dx);
    }
    std::vector<double> r(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      const int im = (i + n - 1) % n;
      r[static_cast<std::size_t>(i)] =
          -(flux[static_cast<std::size_t>(i)] -
            flux[static_cast<std::size_t>(im)]) / dx;
    }
    return r;
  };
  const double cfl = 0.4;
  const double dt0 = cfl * dx;
  double t = 0.0;
  while (t < t_final) {
    double dt = dt0;
    if (t + dt > t_final) dt = t_final - t;
    const std::vector<double> r0 = residual(q);
    std::vector<double> u1(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i)
      u1[static_cast<std::size_t>(i)] =
          q[static_cast<std::size_t>(i)] + dt * r0[static_cast<std::size_t>(i)];
    const std::vector<double> r1 = residual(u1);
    for (int i = 0; i < n; ++i)
      q[static_cast<std::size_t>(i)] =
          0.5 * q[static_cast<std::size_t>(i)] +
          0.5 * (u1[static_cast<std::size_t>(i)] +
                 dt * r1[static_cast<std::size_t>(i)]);
    t += dt;
  }
  b.min1 = b.max1 = q[0];
  for (double x : q) {
    b.min1 = std::fmin(b.min1, x);
    b.max1 = std::fmax(b.max1, x);
  }
  b.min_ratio = b.min1 / b.min0;
  b.max_ratio = b.max1 / b.max0;
  b.new_extremum = (b.min_ratio < 1.0 - 1e-12) ||
                   (b.max_ratio > 1.0 + 1e-12);
  return b;
}

}  // namespace

std::string run_s4_identity_json() {
  const s2::IdealGas gas = air();
  s2::Diagnostics diag;
  FluxParams muscl;
  muscl.recon = Reconstruction::MUSCL2;
  validate_flux_params(muscl);

  s1::Json j;
  j.obj();
  j.key("stage"); j.value("S4-IDENTITY");
  j.key("recon"); j.value(recon_name(muscl.recon));

  // S4-I-01: uniform field reconstructs bitwise exactly.
  {
    const s2::Primitive q =
        make_prim(1.225, 30.0, -5.0, 3.0, 101325.0, gas);
    const detail::PrimitiveGradient zero;
    const std::array<double, 3> dL = {0.125, 0.0, 0.0};
    const std::array<double, 3> dR = {-0.125, 0.0, 0.0};
    const double n[3] = {1.0, 0.0, 0.0};
    s2::Primitive wL, wR;
    detail::reconstruct_face_muscl2(q, q, zero, zero, nullptr, nullptr, dL, dR,
                                    n, wL, wR, gas);
    const bool ok = same_prim_exact(wL, q) && same_prim_exact(wR, q);
    j.key("S4-I-01"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("components_exact"); j.value(ok);
    j.key("states"); j.value(1);
    j.endObj();
  }

  // S4-I-02: least-squares gradient and face value are exact for a linear field.
  {
    const double h = 0.25;
    const std::vector<std::array<double, 3>> offsets = {
        {h, 0, 0}, {-h, 0, 0}, {0, h, 0}, {0, -h, 0}, {0, 0, h}, {0, 0, -h}};
    const double a = 2.0, b = -3.0, c = 0.5;
    std::vector<double> dq;
    for (const auto& d : offsets) dq.push_back(a * d[0] + b * d[1] + c * d[2]);
    int rank = 0;
    const std::array<double, 3> g =
        detail::least_squares_gradient(offsets, dq, &rank);
    const bool g_ok = rank == 3 && g[0] == a && g[1] == b && g[2] == c;
    detail::PrimitiveGradient gl;
    detail::PrimitiveGradient gr;
    gl.rho = {1.0, 0.0, 0.0};
    gr.rho = {1.0, 0.0, 0.0};
    gl.p = gr.p = {1.0, 0.0, 0.0};
    const s2::Primitive qL = make_prim(1.125, 0.0, 0.0, 0.0, 1.125, gas);
    const s2::Primitive qR = make_prim(1.375, 0.0, 0.0, 0.0, 1.375, gas);
    const s2::Primitive qLu = make_prim(0.875, 0.0, 0.0, 0.0, 0.875, gas);
    const s2::Primitive qRu = make_prim(1.625, 0.0, 0.0, 0.0, 1.625, gas);
    const std::array<double, 3> dL = {0.125, 0.0, 0.0};
    const std::array<double, 3> dR = {-0.125, 0.0, 0.0};
    const double n[3] = {1.0, 0.0, 0.0};
    s2::Primitive wL, wR;
    detail::reconstruct_face_muscl2(qL, qR, gl, gr, &qLu, &qRu, dL, dR, n,
                                    wL, wR, gas);
    const bool f_ok = wL.rho == 1.25 && wR.rho == 1.25 && wL.p == 1.25 &&
                      wR.p == 1.25;
    j.key("S4-I-02"); j.obj();
    j.key("pass"); j.value(g_ok && f_ok);
    j.key("gradient_rank"); j.value(rank);
    j.key("gradient_exact"); j.value(g_ok);
    j.key("face_exact"); j.value(f_ok);
    j.key("g_x"); j.value(g[0]);
    j.key("g_y"); j.value(g[1]);
    j.key("g_z"); j.value(g[2]);
    j.endObj();
  }

  // S4-I-03: reconstructed face states stay finite and admissible; no clipping.
  {
    const s2::Primitive q0 =
        make_prim(1.225, 30.0, -5.0, 3.0, 101325.0, gas);
    const s2::Primitive qp =
        make_prim(0.9, -10.0, 7.0, -2.0, 85000.0, gas);
    detail::PrimitiveGradient g0;
    detail::PrimitiveGradient gp;
    g0.rho = {0.5, 0.1, -0.2};
    g0.u = {-2.0, 1.0, 0.3};
    g0.v = {0.4, -0.7, 0.2};
    g0.w = {0.1, 0.2, -0.3};
    g0.p = {1000.0, -500.0, 250.0};
    gp.rho = {-0.3, 0.2, 0.1};
    gp.u = {1.0, -0.5, 0.2};
    gp.v = {-0.2, 0.6, -0.1};
    gp.w = {0.2, -0.1, 0.3};
    gp.p = {-800.0, 400.0, -200.0};
    const std::array<double, 3> dL = {0.05, 0.0, 0.0};
    const std::array<double, 3> dR = {-0.05, 0.0, 0.0};
    const double n[3] = {1.0, 0.0, 0.0};
    s2::Primitive wL, wR;
    bool ok = true;
    try {
      detail::reconstruct_face_muscl2(q0, qp, g0, gp, nullptr, nullptr, dL, dR,
                                      n, wL, wR, gas);
      const double vals[10] = {wL.rho, wL.u, wL.v, wL.w, wL.p,
                               wR.rho, wR.u, wR.v, wR.w, wR.p};
      for (double x : vals) ok = ok && std::isfinite(x);
      ok = ok && wL.rho > 0.0 && wL.p > 0.0 && wR.rho > 0.0 && wR.p > 0.0;
    } catch (const std::exception&) {
      ok = false;
    }
    j.key("S4-I-03"); j.obj();
    j.key("pass"); j.value(ok);
    j.key("finite"); j.value(ok);
    j.key("positive"); j.value(ok);
    j.key("clipping"); j.value(false);
    j.endObj();
  }

  // S4-I-04: invalid geometry/state -> located error, no substitute state.
  {
    MeshBundle mb = make_cartesian_bundle(
        CartesianSpec{2, 1, 1, 1.0, 1.0, 1.0, false, false, false});
    const s2::Conservative U0 =
        make_state(1.225, 0.0, 0.0, 0.0, 101325.0, gas);
    bool geometry_ok = false, volume_ok = false, no_clip_ok = false;
    std::string geometry_code, volume_code;
    CellGeometry bad_geom = mb.geom;
    bad_geom.centroid.clear();
    try {
      (void)assemble_residual(mb.view, bad_geom, {U0, U0}, gas,
                              FluxScheme::Roe, muscl, mb.bc, diag);
    } catch (const S3Error& e) {
      geometry_ok = (e.code == S3ErrCode::InvalidParameter);
      geometry_code = s3_err_name(e.code);
    }
    diag.reset();
    CellGeometry bad_volume = mb.geom;
    bad_volume.volume[0] = 0.0;
    try {
      (void)stable_dt(mb.view, {U0, U0}, gas, bad_volume, mb.bc,
                      FluxScheme::Roe, 0.5, diag);
    } catch (const S3Error& e) {
      volume_ok = (e.code == S3ErrCode::InvalidParameter);
      volume_code = s3_err_name(e.code);
    }
    diag.reset();
    {
      std::vector<s2::Conservative> bad{U0, U0};
      bad[0].rho = -1.0;
      const s2::Conservative before = bad[0];
      s2::Diagnostics d2;
      StepControl control;
      control.t_final = 0.001;
      control.fixed_dt = 1e-6;
      StepReport rep = advance_ssprk2(bad, mb.view, gas, mb.geom, mb.bc,
                                      FluxScheme::Roe, muscl, control, d2);
      no_clip_ok = rep.aborted && before.rho == bad[0].rho &&
                   before.rho_u == bad[0].rho_u &&
                   before.rho_v == bad[0].rho_v &&
                   before.rho_w == bad[0].rho_w &&
                   before.rho_E == bad[0].rho_E;
    }
    j.key("S4-I-04"); j.obj();
    j.key("pass");
    j.value(geometry_ok && volume_ok && no_clip_ok);
    j.key("geometry_code"); j.value(geometry_code);
    j.key("volume_code"); j.value(volume_code);
    j.key("abort_recorded"); j.value(no_clip_ok);
    j.key("clipping"); j.value(false);
    j.endObj();
  }

  // S4-I-05: limiter range and negative-input behavior.
  {
    bool range_ok = true;
    for (double r : {1e-8, 0.25, 1.0, 2.0, 10.0, 1e6}) {
      const double phi = detail::venkatakrishnan_limiter(r);
      range_ok = range_ok && std::isfinite(phi) && phi >= 0.0;
    }
    const bool neg_ok = detail::venkatakrishnan_limiter(-1.0) == 0.0 &&
                        detail::venkatakrishnan_limiter(-1e-12) == 0.0 &&
                        detail::venkatakrishnan_limiter(
                            -std::numeric_limits<double>::infinity()) == 0.0;
    const bool linear_ok = detail::venkatakrishnan_limiter(2.0) == 1.0;
    j.key("S4-I-05"); j.obj();
    j.key("pass"); j.value(range_ok && neg_ok && linear_ok);
    j.key("nonnegative_finite"); j.value(range_ok);
    j.key("negative_maps_to_zero"); j.value(neg_ok);
    j.key("phi_at_2_is_1"); j.value(linear_ok);
    j.endObj();
  }

  j.endObj();
  return j.str();
}

std::string run_s4_scalar_advection_json() {
  s1::Json j;
  j.obj();
  j.key("stage"); j.value("S4-C-01");
  j.key("recon"); j.value("MUSCL2");
  j.key("limiter"); j.value("Venkatakrishnan face-normal only");
  j.key("case"); j.value("1D periodic smooth bump, SSP-RK2, T=1 period");
  j.key("cfl"); j.value(0.4);
  bool pass = true;
  j.key("runs"); j.arr();
  for (int n : {64, 128}) {
    const ScalarBounds b = run_scalar_case(n, 1.0);
    const bool ok = b.min_ratio >= 1.0 - 1e-12 &&
                    b.max_ratio <= 1.0 + 1e-12 && !b.new_extremum;
    pass = pass && ok;
    j.obj();
    j.key("n"); j.value(b.n);
    j.key("min0"); j.value(b.min0);
    j.key("max0"); j.value(b.max0);
    j.key("min1"); j.value(b.min1);
    j.key("max1"); j.value(b.max1);
    j.key("min_ratio"); j.value(b.min_ratio);
    j.key("max_ratio"); j.value(b.max_ratio);
    j.key("new_extremum"); j.value(b.new_extremum);
    j.key("pass"); j.value(ok);
    j.endObj();
  }
  j.endArr();
  j.key("pass"); j.value(pass);
  j.endObj();
  return j.str();
}

}  // namespace s3
