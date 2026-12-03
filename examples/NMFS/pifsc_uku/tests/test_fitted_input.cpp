#include "extensions/fit_io.hpp"
#include <cstdio>
#include <iostream>
#include <sstream>
int main() {
  try {
    const std::string source = "reference/validation/fitted_parameters.csv";
    uku::fitted_data(source);
    std::ifstream f(source);
    std::ostringstream s;
    s << f.rdbuf();
    const auto original = s.str();
    int count = 0;
    auto reject = [&](std::string text) {
      std::string path = "build/bad_fitted_input.csv";
      {
        std::ofstream out(path);
        out << text;
      }
      bool bad = false;
      try {
        uku::fitted_data(path);
      } catch (const std::exception &) {
        bad = true;
      }
      std::remove(path.c_str());
      if (!bad)
        throw std::runtime_error("malformed fitted point accepted");
      ++count;
    };
    auto change = [&](const std::string &key, const std::string &value) {
      auto text = original;
      auto start = text.find(',', text.find(key)) + 1,
           end = text.find('\n', start);
      text.replace(start, end - start, value);
      reject(text);
    };
    reject(original.substr(0, 100));
    reject(original + "extra,0\n");
    auto text = original;
    text[0] = 'X';
    reject(text);
    change("SR_LN(R0)", "nan");
    change("SR_LN(R0)", "100");
    change("Main_RecrDev_2022", "1");
    std::cout << "Fitted point accepted; " << count
              << " invalid fitted files rejected.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
