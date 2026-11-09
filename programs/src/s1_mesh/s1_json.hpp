#pragma once
// Minimal read-only JSON subset parser (objects/arrays/strings/numbers/bools).
// Used for in-memory analytical fixture specs; expectations live on the
// Python side (docs/s1_design.md 10.2 rule). Strict: trailing junk throws.
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace s1json {

struct Value {
  enum class Type { Null, Bool, Num, Str, Arr, Obj } type = Type::Null;
  bool b = false;
  double num = 0.0;
  std::string str;
  std::vector<Value> arr;
  std::map<std::string, Value> obj;

  bool has(const std::string& k) const { return type == Type::Obj && obj.count(k); }
  const Value& at(const std::string& k) const {
    static const Value null_value;
    auto it = obj.find(k);
    return it == obj.end() ? null_value : it->second;
  }
  const char* as_str() const { if (type != Type::Str) throw std::runtime_error("json: expected string"); return str.c_str(); }
  double as_num() const {
    if (type == Type::Num) return num;
    if (type == Type::Str) { try { return std::stod(str); } catch (...) { throw std::runtime_error("json: bad number string"); } }
    throw std::runtime_error("json: expected number");
  }
  const std::vector<Value>& as_arr() const {
    if (type != Type::Arr) throw std::runtime_error("json: expected array");
    return arr;
  }
};

class Parser {
 public:
  explicit Parser(const std::string& text) : t_(text) {}
  Value parse() {
    Value v = value();
    ws();
    if (i_ != t_.size()) fail("trailing characters");
    return v;
  }

 private:
  const std::string& t_;
  std::size_t i_ = 0;

  [[noreturn]] void fail(const std::string& what) {
    throw std::runtime_error("json parse error at offset " + std::to_string(i_) + ": " + what);
  }
  void ws() {
    while (i_ < t_.size() && (t_[i_] == ' ' || t_[i_] == '\t' || t_[i_] == '\n' || t_[i_] == '\r')) ++i_;
  }
  char peek() { if (i_ >= t_.size()) fail("unexpected end"); return t_[i_]; }
  char get() { char c = peek(); ++i_; return c; }
  bool lit(const char* s) {
    std::size_t n = 0;
    while (s[n]) ++n;
    if (t_.compare(i_, n, s) == 0) { i_ += n; return true; }
    return false;
  }
  Value value() {
    ws();
    char c = peek();
    if (c == '{') return object();
    if (c == '[') return array();
    if (c == '"') return string();
    if (lit("true")) { Value v; v.type = Value::Type::Bool; v.b = true; return v; }
    if (lit("false")) { Value v; v.type = Value::Type::Bool; v.b = false; return v; }
    if (lit("null")) { Value v; return v; }
    return number();
  }
  Value object() {
    Value v; v.type = Value::Type::Obj;
    get();  // '{'
    ws();
    if (peek() == '}') { get(); return v; }
    for (;;) {
      ws();
      std::string k = string_ref();
      ws();
      if (get() != ':') fail("expected ':'");
      v.obj[k] = value();
      ws();
      char c = get();
      if (c == '}') return v;
      if (c != ',') fail("expected ',' or '}'");
    }
  }
  Value array() {
    Value v; v.type = Value::Type::Arr;
    get();  // '['
    ws();
    if (peek() == ']') { get(); return v; }
    for (;;) {
      v.arr.push_back(value());
      ws();
      char c = get();
      if (c == ']') return v;
      if (c != ',') fail("expected ',' or ']'");
    }
  }
  std::string string_ref() {
    if (get() != '"') fail("expected string");
    std::string out;
    for (;;) {
      char c = get();
      if (c == '"') return out;
      if (c == '\\') {
        char e = get();
        switch (e) {
          case '"': out += '"'; break;
          case '\\': out += '\\'; break;
          case '/': out += '/'; break;
          case 'n': out += '\n'; break;
          case 't': out += '\t'; break;
          case 'r': out += '\r'; break;
          case 'u': {
            unsigned code = 0;
            for (int k = 0; k < 4; ++k) {
              char h = get();
              code <<= 4;
              if (h >= '0' && h <= '9') code |= h - '0';
              else if (h >= 'a' && h <= 'f') code |= h - 'a' + 10;
              else if (h >= 'A' && h <= 'F') code |= h - 'A' + 10;
              else fail("bad \\u escape");
            }
            if (code < 0x80) out += static_cast<char>(code);
            else if (code < 0x800) {
              out += static_cast<char>(0xC0 | (code >> 6));
              out += static_cast<char>(0x80 | (code & 0x3F));
            } else {
              out += static_cast<char>(0xE0 | (code >> 12));
              out += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
              out += static_cast<char>(0x80 | (code & 0x3F));
            }
            break;
          }
          default: fail("bad escape");
        }
      } else {
        out += c;
      }
    }
  }
  Value string() {
    Value v; v.type = Value::Type::Str; v.str = string_ref(); return v;
  }
  Value number() {
    std::size_t start = i_;
    if (i_ < t_.size() && (t_[i_] == '-' || t_[i_] == '+')) ++i_;
    while (i_ < t_.size()) {
      char c = t_[i_];
      if ((c >= '0' && c <= '9') || c == '.' || c == 'e' || c == 'E' || c == '-' || c == '+') ++i_;
      else break;
    }
    if (start == i_) fail("expected value");
    Value v; v.type = Value::Type::Num;
    // strtod (not std::stod): ERANGE is legitimate here (subnormal 5e-324 and
    // DBL_MAX appear as fixture inputs); the returned value is correct.
    const std::string tok = t_.substr(start, i_ - start);
    char* endp = nullptr;
    errno = 0;
    v.num = std::strtod(tok.c_str(), &endp);
    if (endp != tok.c_str() + tok.size()) fail("bad number");
    return v;
  }
};

inline Value parse(const std::string& text) { return Parser(text).parse(); }

}  // namespace s1json
