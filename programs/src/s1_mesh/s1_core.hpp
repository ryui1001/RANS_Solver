// s1_core.hpp - shared model/utilities for the S1 mesh-IO module.
//
// Scope: CGNS read/write of unstructured hex/tet volume grids, exact face
// census, compensated geometry kernels, BC preservation and physical mapping.
// Numerical conventions are documented in docs/s1_notes.md and mirror
// programs/tests/s1/fixtures/analytical.json ("conventions").
#pragma once

#include <cmath>
#include <cstdint>
#include <cstdint>
#include <cstdio>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace s1 {

// ---------------------------------------------------------------------------
// Structured errors (R9: every failure is a code + message + context + cause).
// Exit codes: 0 ok, 1 structured error, 2 usage error (docs/s1_notes.md sec.3).
// ---------------------------------------------------------------------------
enum class ErrCode {
  FileNotFound,
  IoError,
  TruncatedFile,
  NotAnAdfFile,
  UnsupportedZoneType,
  UnsupportedElement,
  IndexOutOfRange,
  CountMismatch,
  NonFiniteCoordinate,
  DuplicateCell,
  NonManifoldFace,
  DegenerateCell,
  BcRangeOutOfBounds,
  BcMatchesNoFace,
  BcUnmapped,
  BcAmbiguousMapping,
  BcUnusedConfigEntry,
  CgnsError,
};

inline const char* name(ErrCode c) {
  switch (c) {
    case ErrCode::FileNotFound: return "FileNotFound";
    case ErrCode::IoError: return "IoError";
    case ErrCode::TruncatedFile: return "TruncatedFile";
    case ErrCode::NotAnAdfFile: return "NotAnAdfFile";
    case ErrCode::UnsupportedZoneType: return "UnsupportedZoneType";
    case ErrCode::UnsupportedElement: return "UnsupportedElement";
    case ErrCode::IndexOutOfRange: return "IndexOutOfRange";
    case ErrCode::CountMismatch: return "CountMismatch";
    case ErrCode::NonFiniteCoordinate: return "NonFiniteCoordinate";
    case ErrCode::DuplicateCell: return "DuplicateCell";
    case ErrCode::NonManifoldFace: return "NonManifoldFace";
    case ErrCode::DegenerateCell: return "DegenerateCell";
    case ErrCode::BcRangeOutOfBounds: return "BcRangeOutOfBounds";
    case ErrCode::BcMatchesNoFace: return "BcMatchesNoFace";
    case ErrCode::BcUnmapped: return "BcUnmapped";
    case ErrCode::BcAmbiguousMapping: return "BcAmbiguousMapping";
    case ErrCode::BcUnusedConfigEntry: return "BcUnusedConfigEntry";
    case ErrCode::CgnsError: return "CgnsError";
  }
  return "Unknown";
}

struct S1Error : std::runtime_error {
  ErrCode code;
  std::string context;  // located detail (zone/file/index...)
  std::string cause;    // preserved underlying message (e.g. ADF text)
  S1Error(ErrCode c, std::string msg, std::string ctx = "", std::string why = "")
      : std::runtime_error(msg), code(c), context(std::move(ctx)), cause(std::move(why)) {}
};

// ---------------------------------------------------------------------------
// Minimal JSON writer (output side only; expectations live on the Python side).
// ---------------------------------------------------------------------------
class Json {
 public:
  explicit Json(bool root = true) : root_(root) {}
  void key(const std::string& k) {
    comma();
    str(k);
    buf_ << ": ";
    need_value_ = true;
  }
  void value(double v) {
    comma();
    if (std::isnan(v)) buf_ << "\"NaN\"";
    else if (std::isinf(v)) buf_ << (v < 0 ? "\"-Inf\"" : "\"Inf\"");
    else {
      char b[40];
      std::snprintf(b, sizeof b, "%.17g", v);
      buf_ << b;
    }
    need_value_ = false;
  }
  void value(long long v) { comma(); buf_ << v; need_value_ = false; }
  void value(long v) { comma(); buf_ << v; need_value_ = false; }
  void value(unsigned v) { comma(); buf_ << v; need_value_ = false; }
  void value(unsigned long long v) { comma(); buf_ << v; need_value_ = false; }
  void value(int v) { value((long long)v); }
  void value(size_t v) { comma(); buf_ << v; need_value_ = false; }
  void value(bool v) { comma(); buf_ << (v ? "true" : "false"); need_value_ = false; }
  void value(const char* v) { value(std::string(v)); }
  void value(const std::string& v) { comma(); str(v); need_value_ = false; }
  void null() { comma(); buf_ << "null"; need_value_ = false; }
  void raw(const std::string& s) { comma(); buf_ << s; need_value_ = false; }  // pre-rendered JSON

  Json& obj() {
    comma();
    buf_ << '{';
    first_stack_.push_back(first_);
    first_ = true;
    need_value_ = false;
    return *this;
  }
  void endObj() {
    buf_ << '}';
    first_ = first_stack_.empty() ? false : first_stack_.back();
    if (!first_stack_.empty()) first_stack_.pop_back();
    need_value_ = false;
  }
  Json& arr() {
    comma();
    buf_ << '[';
    first_stack_.push_back(first_);
    first_ = true;
    need_value_ = false;
    return *this;
  }
  void endArr() {
    buf_ << ']';
    first_ = first_stack_.empty() ? false : first_stack_.back();
    if (!first_stack_.empty()) first_stack_.pop_back();
    need_value_ = false;
  }
  std::string str() const { return buf_.str(); }

 private:
  void comma() {
    if (!first_ && !need_value_) buf_ << ", ";
    first_ = false;
  }
  void str(const std::string& v) {
    buf_ << '"';
    for (char c : v) {
      switch (c) {
        case '"': buf_ << "\\\""; break;
        case '\\': buf_ << "\\\\"; break;
        case '\n': buf_ << "\\n"; break;
        case '\r': buf_ << "\\r"; break;
        case '\t': buf_ << "\\t"; break;
        default:
          if ((unsigned char)c < 0x20) {
            char b[8];
            std::snprintf(b, sizeof b, "\\u%04x", c);
            buf_ << b;
          } else
            buf_ << c;
      }
    }
    buf_ << '"';
  }
  std::ostringstream buf_;
  bool root_;
  bool first_ = true;
  bool need_value_ = false;
  std::vector<bool> first_stack_;
};

// ---------------------------------------------------------------------------
// Double-double (double-float) arithmetic: Dekker/Knuth TwoSum + FMA TwoProd.
// Rationale (docs/s1_notes.md sec.5, criteria closure_rel = 1e-12): a naive
// double kernel reports volume 0 for the sliver fixture whose exact volume is
// 5e-13; compensated accumulation keeps every R6/R10 margin at ~1e-30.
// ---------------------------------------------------------------------------
struct DD {
  double hi = 0.0, lo = 0.0;

  static DD two_sum(double a, double b) {
    double s = a + b;
    double bb = s - a;
    double e = (a - (s - bb)) + (b - bb);
    return {s, e};
  }
  static DD two_prod(double a, double b) {
    double p = a * b;
#if defined(__STDCPP_FLOAT128_T__) || 1
    double e = std::fma(a, b, -p);  // exact product residual on IEEE754-fma
#else
    double e = a * b - p;
#endif
    return {p, e};
  }
  DD& operator+=(double v) {
    DD t = two_sum(hi, v);
    lo += t.lo;
    // renormalize
    double nh = t.hi + lo;
    lo = lo - (nh - t.hi);
    hi = nh;
    return *this;
  }
  DD& operator+=(const DD& o) { return *this = add(o); }
  DD add(const DD& o) const {
    DD r = two_sum(hi, o.hi);
    r.lo += lo + o.lo;
    double nh = r.hi + r.lo;
    r.lo = r.lo - (nh - r.hi);
    r.hi = nh;
    return r;
  }
  double d() const { return hi + lo; }
};

}  // namespace s1
