#pragma once
#include "third_party/picosha2.h"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
namespace ss3 {
namespace fs = std::filesystem;
inline void require(bool ok, const std::string &message) {
  if (!ok)
    throw std::invalid_argument(message);
}
inline std::string read(const fs::path &p) {
  std::ifstream f(p, std::ios::binary);
  require(bool(f), "Cannot read " + p.string());
  std::ostringstream s;
  s << f.rdbuf();
  require(!f.bad(), "Read failed: " + p.string());
  return s.str();
}
inline std::string text(std::string s) {
  if (s.compare(0, 3, "\xef\xbb\xbf") == 0)
    s.erase(0, 3);
  for (size_t p = 0; (p = s.find("\\r\\n", p)) != std::string::npos;)
    s.replace(p, 4, "\n");
  return s;
}
inline double number(const std::string &s) {
  std::istringstream in(s);
  in.imbue(std::locale::classic());
  double x;
  require(bool(in >> x) && std::isfinite(x) &&
              in.peek() == std::char_traits<char>::eof(),
          "Invalid/nonfinite SS3 number: " + s);
  return x;
}
inline int integer(double x) {
  require(std::isfinite(x) && x == std::trunc(x) &&
              x >= std::numeric_limits<int>::min() &&
              x <= std::numeric_limits<int>::max(),
          "Expected integer");
  return int(x);
}
class Reader {
  std::vector<std::vector<std::string>> rows;
  size_t i = 0;
  std::string label;

public:
  Reader(const fs::path &path) : label(path.string()) {
    std::istringstream in(text(read(path)));
    std::string line;
    bool ended = false;
    while (std::getline(in, line)) {
      line = line.substr(0, line.find('#'));
      std::istringstream words(line);
      std::vector<std::string> r;
      std::string t;
      while (words >> t)
        r.push_back(t);
      if (r.empty())
        continue;
      require(!ended, label + ": trailing content after ENDDATA");
      if (r == std::vector<std::string>{"ENDDATA"}) {
        ended = true;
        continue;
      }
      rows.push_back(r);
    }
  }
  std::vector<std::string> take(int width = -1) {
    require(i < rows.size(), label + ": unexpected EOF");
    auto r = rows[i++];
    require(width < 0 || r.size() == size_t(width),
            label + ": unexpected row width at active row " +
                std::to_string(i));
    return r;
  }
  std::vector<double> numbers(int width = -1) {
    auto r = take(width);
    std::vector<double> v;
    for (auto &x : r)
      v.push_back(number(x));
    return v;
  }
  double scalar() { return numbers(1)[0]; }
  void expect(double v) {
    require(scalar() == v,
            label + ": unsupported setting, expected " + std::to_string(v));
  }
  void expect_row(const std::vector<double> &v) {
    require(numbers(int(v.size())) == v, label + ": unsupported control row");
  }
  std::vector<std::vector<double>> table(int width) {
    std::vector<std::vector<double>> v;
    for (;;) {
      auto r = numbers(width);
      if (r[0] == -9999)
        return v;
      v.push_back(r);
      require(v.size() <= 100000, "SS3 table too long");
    }
  }
  void end() { require(i == rows.size(), label + ": unconsumed input"); }
};
struct Spec {
  double lower, upper, value;
  int phase;
};
inline Spec spec(Reader &r, int width = 14) {
  auto v = r.numbers(width);
  require(v[0] <= v[1] && v[2] >= v[0] && v[2] <= v[1],
          "Parameter outside control bounds");
  int phase = integer(v[6]);
  require(phase <= 0 || v[5] == 0, "Active parameter priors are unsupported");
  if (width == 14)
    for (int i : {7, 8, 12, 13})
      require(v[i] == 0, "Time-varying parameter options unsupported");
  return {v[0], v[1], v[2], phase};
}
class Parameters {
  std::map<std::string, std::vector<double>> blocks;
  std::set<std::string> used;

public:
  Parameters(const fs::path &path, int expected_active) {
    std::istringstream in(text(read(path)));
    std::string line, key;
    require(bool(std::getline(in, line)), "Empty parameter file");
    if (!line.empty() && line.back() == '\r')
      line.pop_back();
    std::smatch m;
    require(
        std::regex_match(
            line, m,
            std::regex("# Number of parameters = ([0-9]+) Objective function "
                       "value = (\\S+)  Maximum gradient component = (\\S+)")),
        "Unsupported parameter header");
    require(integer(number(m[1])) == expected_active,
            "Saved parameter dimension mismatch");
    number(m[2]);
    number(m[3]);
    while (std::getline(in, line)) {
      if (!line.empty() && line.back() == '\r')
        line.pop_back();
      if (line.rfind("# ", 0) == 0) {
        require(line.back() == ':', "Malformed parameter block");
        key = line.substr(2, line.size() - 3);
        require(blocks.emplace(key, std::vector<double>{}).second,
                "Duplicate parameter block: " + key);
      } else if (line.find_first_not_of(" \t\r") != std::string::npos) {
        require(!key.empty(), "Unlabeled saved parameters");
        std::istringstream row(line);
        std::string token;
        while (row >> token)
          blocks[key].push_back(number(token));
      }
    }
    require(take("dummy_parm", 1)[0] == 1 && take("checksum999", 1)[0] == 999,
            "Saved parameter checksums");
  }
  std::vector<double> take(const std::string &key, size_t n) {
    auto it = blocks.find(key);
    require(it != blocks.end() && it->second.size() == n,
            "Missing/wrong-sized parameter block: " + key);
    require(used.insert(key).second, "Repeated parameter block request");
    return it->second;
  }
  void end() {
    require(used.size() == blocks.size(),
            "Unexpected extra saved parameter blocks");
  }
};
template <class P>
inline void apply(std::vector<P> &p, const std::vector<double> &values) {
  require(p.size() == values.size(), "Saved vector size");
  for (size_t i = 0; i < p.size(); ++i) {
    require(values[i] >= p[i].lower && values[i] <= p[i].upper,
            "Saved parameter outside bounds: " + p[i].name);
    p[i].value = values[i];
  }
}
inline std::string quote(const std::string &s) {
  std::ostringstream o;
  o << '"';
  for (unsigned char c : s) {
    if (c == '"' || c == '\\')
      o << '\\' << char(c);
    else if (c < 32)
      o << "\\u" << std::hex << std::setw(4) << std::setfill('0') << int(c)
        << std::dec;
    else
      o << char(c);
  }
  o << '"';
  return o.str();
}
inline std::string hash(const std::string &b) {
  return picosha2::hash256_hex_string(b);
}
inline void write_new(const fs::path &p, const std::string &s) {
  require(!p.empty() && !fs::exists(p),
          "Refusing to replace output: " + p.string());
  if (!p.parent_path().empty())
    fs::create_directories(p.parent_path());
  std::ofstream f(p, std::ios::binary);
  require(bool(f), "Cannot write " + p.string());
  f << s;
  f.close();
  require(bool(f), "Write failed: " + p.string());
}
} // namespace ss3
