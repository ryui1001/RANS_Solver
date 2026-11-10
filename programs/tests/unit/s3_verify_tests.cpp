// S3 verification harness smoke test: the quick mode must emit the approved
// metadata, exercise V1..V7 with all three schemes and never abort a case.
#include <cstdio>
#include <string>

#include "s1_json.hpp"
#include "s2_test_util.hpp"
#include "s3_euler.hpp"

using s1json::Parser;
using s1json::Value;

namespace {

void check_metadata(const Value& root) {
  CHECK(root.at("stage").as_str() == std::string("S3-IMPLEMENT"));
  CHECK(root.at("criteria_status").as_str() == std::string("human_approved"));
  CHECK(root.at("scheme_default").as_str() == std::string("none"));
  CHECK(root.at("central_flux_scope").as_str() ==
        std::string("diagnostic_only"));
}

void check_identity(const Value& root) {
  const Value& id = root.at("identity");
  const char* keys[] = {"S3-I-01", "S3-I-02", "S3-I-03", "S3-I-04",
                        "S3-I-05", "S3-I-06", "S3-I-07", "S3-I-08"};
  for (const char* k : keys) {
    CHECK(id.has(k));
    CHECK(id.at(k).at("pass").b);
  }
}

void check_cases(const Value& root) {
  const char* ids[] = {"V1", "V2", "V3", "V4", "V5", "V6", "V7"};
  for (const char* id : ids) {
    CHECK(root.at("cases").has(id));
    const Value& c = root.at("cases").at(id);
    for (const char* s : {"Rusanov", "Roe", "Central"}) {
      CHECK(c.at("schemes").has(s));
      const Value& m = c.at("schemes").at(s);
      if (std::string(s) == "Central") {
        // Diagnostic baseline: it may abort (no dissipation) and is recorded
        // honestly; it is never an eligibility/selection input.
        CHECK(m.has("aborted"));
      } else {
        CHECK(!m.at("aborted").b);
        CHECK(m.at("steps").as_num() > 0);
        CHECK(m.at("final_time").as_num() > 0);
      }
    }
  }
  // V1 uniform flow is exactly unchanged (Cartesian periodic residual = 0).
  CHECK(root.at("cases").at("V1").at("schemes").at("Rusanov")
            .at("max_state_change")
            .as_num() == 0.0);
  // V7 must use the S1 unit-cube fixture when supplied.
  CHECK(root.at("cases").at("V7").at("used_s1_unit_cube").b);
  // Central is still emitted as a diagnostic only.
  CHECK(root.at("cases").at("V4").at("schemes").has("Central"));
}

void check_scalar_order(const Value& root) {
  const Value& s = root.at("scalar_rk2");
  const std::vector<Value>& p = s.at("p_obs").as_arr();
  CHECK(p.size() >= 2);
  for (const Value& v : p) CHECK(v.as_num() >= 1.8 && v.as_num() <= 2.2);
}

void check_residual(const Value& root) {
  const Value& r = root.at("residual");
  CHECK(r.has("V1_n32"));
  CHECK(r.has("V7_n1"));
  for (const char* s : {"Rusanov", "Roe"}) {
    CHECK(r.at("V1_n32").at(s).at("max_abs_component").as_num() == 0.0);
    CHECK(r.at("V1_n32").at(s).at("max_over_flux").as_num() <= 1e-12);
    CHECK(r.at("V7_n1").at(s).at("max_over_flux").as_num() <= 1e-12);
    CHECK(r.at("V7_n1").at(s).at("wall_momentum_rel").as_num() <= 1e-12);
  }
}

void check_inadmissible(const Value& root) {
  for (const char* s : {"Rusanov", "Roe"}) {
    const Value& m = root.at("inadmissible").at(s);
    CHECK(m.at("aborted").b);
    CHECK(m.at("state_unchanged").b);
    CHECK(!m.at("clipping").b);
    CHECK(m.at("abort_cell").as_num() >= 0);
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::printf("usage: s3_verify_tests UNIT_CUBE.cgns\n");
    return 2;
  }
  s3::VerifyOptions opt;
  opt.unit_cube = argv[1];
  opt.max_grid = 32;
  const std::string text = s3::run_verification_json(opt);
  Value root;
  try {
    root = Parser(text).parse();
  } catch (const std::exception& e) {
    std::printf("FAIL JSON parse: %s\n", e.what());
    ++s2test::failures;
    s2test::summary("s3_verify_tests");
    return 1;
  }
  check_metadata(root);
  check_identity(root);
  check_cases(root);
  check_scalar_order(root);
  check_residual(root);
  check_inadmissible(root);
  s2test::summary("s3_verify_tests");
  return s2test::failures == 0 ? 0 : 1;
}
