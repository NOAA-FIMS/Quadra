#include "marlin/input.hpp"
#include <cstdio>
#include <iostream>
#include <sstream>

int main() {
  try {
    auto d = marlin::imported_data();
    if (d.parameters.size() != 2605 || d.f_parameters.size() != 2407)
      throw std::runtime_error("original input dimensions");
    std::ifstream source("build/model_input.txt");
    std::ostringstream buf;
    buf << source.rdbuf();
    std::string original = buf.str();
    int rejected = 0;
    auto rejects = [&](const std::string &text) {
      const std::string path = "build/test-malformed-input.txt";
      {
        std::ofstream out(path);
        out << text;
      }
      bool threw = false;
      try {
        marlin::imported_data(path);
      } catch (const std::runtime_error &) {
        threw = true;
      }
      std::remove(path.c_str());
      if (!threw)
        throw std::runtime_error("malformed input accepted");
      ++rejected;
    };
    rejects("BAD_FORMAT\n");
    rejects(original.substr(0, 100));
    rejects(original + "extra\n");
    auto bad_count = original;
    bad_count.replace(bad_count.find("2605"), 4, "-1");
    rejects(bad_count);
    auto nonfinite = original;
    auto name_end = nonfinite.find(' ', nonfinite.find("L_at_Amin"));
    auto value_end = nonfinite.find(' ', name_end + 1);
    nonfinite.replace(name_end + 1, value_end - name_end - 1, "nan");
    rejects(nonfinite);
    std::cout << "Native input: original accepted; " << rejected
              << " malformed variants rejected.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
