// s3_euler_cli: runs the S3 verification harness or the strict-identity
// measurements and prints one JSON document. There is no default scheme in the
// library; the harness deliberately enumerates Rusanov/Roe/Central.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

#include "s3_euler.hpp"

namespace {

void usage() {
  std::fprintf(stderr,
               "usage: s3_euler_cli verify --out FILE [--unit-cube FILE]\n"
               "       [--max-grid N] [--quick] [--eps-grid N]\n"
               "       [--recon FirstOrder|Upwind4|MUSCL2]\n"
               "       [--limiter strict|vk-eps] [--limiter-k K]\n"
               "       [--upwind-bound on|off]\n"
               "       s3_euler_cli identity --out FILE\n"
               "       s3_euler_cli s4-identity --out FILE\n"
               "       s3_euler_cli s4-scalar-advection --out FILE\n"
               "       s3_euler_cli s4-diagnostic --out FILE\n"
               "          [--recon MUSCL2 --limiter strict|vk-eps ...]\n"
               "       s3_euler_cli s4-bench --out FILE\n"
               "          [--recon MUSCL2 --limiter strict|vk-eps ...]\n"
               "  --recon defaults to Upwind4 (S3 compatibility); S4 explicitly\n"
               "  requests MUSCL2 and must also state --limiter (no implicit\n"
               "  limiter). --limiter-k defaults to the gated value 1.0; other\n"
               "  values are diagnostic records only. --upwind-bound defaults\n"
               "  to on. --eps-grid N is a diagnostic-only A-04 measurement at\n"
               "  V5 grid N; it never writes the gated verify.json.\n");
}

bool write_file(const std::string& path, const std::string& text) {
  std::ofstream out(path, std::ios::binary);
  if (!out) return false;
  out << text;
  out << "\n";
  return static_cast<bool>(out);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    usage();
    return 2;
  }
  const std::string cmd = argv[1];
  std::string out_path;
  s3::VerifyOptions opt;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    auto need = [&](const char* name) -> const char* {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "missing value for %s\n", name);
        std::exit(2);
      }
      return argv[++i];
    };
    if (a == "--out") out_path = need("--out");
    else if (a == "--unit-cube") opt.unit_cube = need("--unit-cube");
    else if (a == "--max-grid") opt.max_grid = std::atoi(need("--max-grid"));
    else if (a == "--quick") opt.quick = true;
    else if (a == "--eps-grid") opt.eps_grid = std::atoi(need("--eps-grid"));
    else if (a == "--recon") {
      const char* name = need("--recon");
      if (!s3::parse_recon(name, opt.reconstruction)) {
        std::fprintf(stderr, "unknown reconstruction: %s\n", name);
        return 2;
      }
    } else if (a == "--limiter") {
      const char* name = need("--limiter");
      if (!s3::parse_limiter(name, opt.limiter)) {
        std::fprintf(stderr, "unknown limiter: %s\n", name);
        return 2;
      }
    } else if (a == "--limiter-k") {
      opt.limiter_k = std::atof(need("--limiter-k"));
    } else if (a == "--upwind-bound") {
      const std::string v = need("--upwind-bound");
      if (v == "on") opt.upwind_bound = true;
      else if (v == "off") opt.upwind_bound = false;
      else {
        std::fprintf(stderr, "--upwind-bound must be on|off\n");
        return 2;
      }
    } else {
      std::fprintf(stderr, "unknown argument: %s\n", a.c_str());
      usage();
      return 2;
    }
  }

  if ((cmd == "verify" || cmd == "s4-diagnostic" || cmd == "s4-bench") &&
      opt.reconstruction == s3::Reconstruction::MUSCL2 &&
      opt.limiter == s3::Limiter::Unset) {
    std::fprintf(stderr,
                 "--recon MUSCL2 requires --limiter strict|vk-eps "
                 "(no implicit limiter)\n");
    return 2;
  }

  try {
    std::string text;
    if (cmd == "verify") {
      text = s3::run_verification_json(opt);
    } else if (cmd == "identity") {
      text = s3::run_identity_json();
    } else if (cmd == "s4-identity") {
      text = s3::run_s4_identity_json();
    } else if (cmd == "s4-scalar-advection") {
      text = s3::run_s4_scalar_advection_json();
    } else if (cmd == "s4-diagnostic") {
      text = s3::run_s4_diagnostic_json(opt);
    } else if (cmd == "s4-bench") {
      text = s3::run_s4_bench_json(opt);
    } else {
      usage();
      return 2;
    }
    if (!out_path.empty()) {
      if (!write_file(out_path, text)) {
        std::fprintf(stderr, "cannot write %s\n", out_path.c_str());
        return 2;
      }
    }
    std::printf("%s\n", text.c_str());
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "s3_euler_cli: %s\n", e.what());
    return 1;
  }
}
