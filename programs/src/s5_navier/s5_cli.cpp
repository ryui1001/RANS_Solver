// s5_navier_cli: runs one S5 verification harness section and writes one JSON
// document. No thresholds are stored in the library; the acceptance driver
// reads the approved criteria document and re-derives every pass.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>

#include "s5_navier.hpp"

namespace {

void usage() {
  std::fprintf(stderr,
               "usage: s5_navier_cli identity --out FILE [--dataset DIR]\n"
               "       s5_navier_cli cases    --out FILE [--dataset DIR]\n"
               "       s5_navier_cli mms      --out FILE [--quick]\n"
               "       s5_navier_cli blasius  --out FILE [--dataset DIR] [--quick]\n");
}

bool write_file(const std::string& path, const std::string& text) {
  std::ofstream out(path);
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
  const std::string mode = argv[1];
  std::string out;
  s5::VerifyOptions opt;
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--out" && i + 1 < argc) {
      out = argv[++i];
    } else if (a == "--dataset" && i + 1 < argc) {
      opt.dataset_dir = argv[++i];
    } else if (a == "--quick") {
      opt.quick = true;
    } else {
      std::fprintf(stderr, "unknown argument: %s\n", a.c_str());
      usage();
      return 2;
    }
  }
  if (out.empty()) {
    usage();
    return 2;
  }
  std::string json;
  try {
    if (mode == "identity")
      json = s5::run_identity_json();
    else if (mode == "cases")
      json = s5::run_cases_json(opt);
    else if (mode == "mms")
      json = s5::run_mms_json(opt);
    else if (mode == "blasius")
      json = s5::run_blasius_json(opt);
    else {
      usage();
      return 2;
    }
  } catch (const s5::S5Error& e) {
    std::fprintf(stderr, "S5 error: %s (%s) context=%s\n", e.what(),
                 s5::err_name(e.code), e.context.c_str());
    return 1;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  if (!write_file(out, json)) {
    std::fprintf(stderr, "cannot write %s\n", out.c_str());
    return 1;
  }
  std::printf("%s\n", json.c_str());
  return 0;
}
