#include "marlin/fit_io.hpp"
#include "marlin/management.hpp"
#include <iostream>
int main() {
  try {
    auto d = marlin::fitted_data();
    std::vector<double> p;
    for (auto &spec : d.parameters)
      p.push_back(spec.value);
    marlin::Population<double> pop(d, p);
    marlin::ReferencePoints ref(pop, p);
    auto virgin = ref(0), msy = ref.msy(), bt = ref.target(.3, true),
         spr = ref.target(.3, false);
    auto check = [](bool ok, const std::string &label) {
      if (!ok)
        throw std::runtime_error(label);
    };
    check(std::abs(virgin.ssb - pop.virgin_ssb) < 1e-8,
          "virgin equilibrium mismatch");
    check(virgin.yield == 0 && virgin.annual_f == 0, "zero F yield");
    check(std::abs(bt.ssb / virgin.ssb - .3) < 1e-10 &&
              std::abs(spr.spr - .3) < 1e-10,
          "reference roots");
    check(msy.yield > ref(msy.scale * .99).yield &&
              msy.yield > ref(msy.scale * 1.01).yield,
          "MSY local maximum");
    marlin::Pattern zero{}, terminal{};
    for (int s = 0; s < 4; ++s)
      terminal[s] = pop.at(2022, s).apical;
    auto nofish = marlin::project(pop, p, zero, 100),
         fished = marlin::project(pop, p, terminal, 10),
         atmsy = marlin::project(pop, p, ref.rates(msy.scale), 100);
    check(nofish[0].ssb == fished[0].ssb,
          "January SSB precedes future fishing");
    check(std::abs(nofish.back().ssb - virgin.ssb) < 1,
          "unfished projection equilibrium");
    check(std::abs(atmsy.back().ssb - msy.ssb) < 1,
          "MSY projection equilibrium");
    check(nofish[9].ssb > fished.back().ssb && nofish[9].yield == 0,
          "fishing response");
    check(std::abs(fished[0].yield - 1391.99) < .01, "SS3 2023 forecast catch");
    std::cout << "Management: zero fishing, roots, yield maximum, equilibrium "
                 "limits, and SS3 forecast catch passed.\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
