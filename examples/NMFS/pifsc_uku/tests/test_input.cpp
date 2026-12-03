#include "uku/data.hpp"
#include <cstdio>
#include <iostream>
#include <sstream>
int main() {
  try {
    uku::load();
    std::ifstream f("build/model_input.txt");
    std::ostringstream stream;
    stream << f.rdbuf();
    const auto original = stream.str();
    int count = 0;
    auto rejects = [&](const std::string &text) {
      std::string path = "build/bad_native_input.txt";
      {
        std::ofstream out(path);
        out << text;
      }
      bool failed = false;
      try {
        uku::load(path);
      } catch (const std::exception &) {
        failed = true;
      }
      std::remove(path.c_str());
      if (!failed)
        throw std::runtime_error("malformed input accepted");
      ++count;
    };
    auto replace = [&](const std::string &old, const std::string &value) {
      auto text = original;
      auto at = text.find(old);
      if (at == std::string::npos)
        throw std::runtime_error("test token missing");
      text.replace(at, old.size(), value);
      rejects(text);
    };
    rejects(original.substr(0, 100));
    rejects(original + "extra\n");
    replace("UKU1 496", "UKU1 495");
    replace("catches 385", "catches 386");
    replace("40.43500525", "nan");
    replace("40.43500525", "-1");
    replace("Main_RecrDev_2022", "Wrong_RecrDev_2022");
    replace("weight_bins 32", "weight_bins 31");
    std::cout << "Native input accepted; " << count
              << " malformed variants rejected.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
