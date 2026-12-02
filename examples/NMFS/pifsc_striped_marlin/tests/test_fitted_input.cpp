#include "marlin/fit_io.hpp"
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
int main() {
  try {
    auto data = marlin::fitted_data();
    if (data.parameters.size() != 2605)
      throw std::runtime_error("fitted input count");
    std::ifstream in("build/fitted_parameters.csv");
    std::ostringstream stream;
    stream << in.rdbuf();
    const auto original = stream.str();
    int count = 0;
    auto rejects = [&](std::string text) {
      const std::string path = "build/test-malformed-fit.csv";
      {
        std::ofstream out(path);
        out << text;
      }
      bool failed = false;
      try {
        marlin::fitted_data(path);
      } catch (const std::runtime_error &) {
        failed = true;
      }
      std::remove(path.c_str());
      if (!failed)
        throw std::runtime_error("malformed fit accepted");
      ++count;
    };
    rejects(original.substr(0, 100));
    rejects(original + "extra,0\n");
    auto changed = original;
    auto start = changed.find("L_at_Amin");
    changed.replace(start, 1, "X");
    rejects(changed);
    changed = original;
    start = changed.find(',', changed.find("L_at_Amin")) + 1;
    auto end = changed.find('\n', start);
    changed.replace(start, end - start, "nan");
    rejects(changed);
    changed = original;
    start = changed.find(',', changed.find("L_at_Amin")) + 1;
    end = changed.find('\n', start);
    changed.replace(start, end - start, "-1");
    rejects(changed);
    std::cout << "Fitted input accepted; " << count
              << " malformed fits rejected.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
