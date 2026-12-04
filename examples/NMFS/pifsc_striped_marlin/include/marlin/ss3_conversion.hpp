#pragma once
#include "model.hpp"
#include "parameter_names.hpp"
#include "utilities/ss3_reader.hpp"
namespace marlin {
inline void validate_native(const Data &d) {
  using ss3::require;
  require(d.parameters.size() == 2605 && d.mortality.size() == 11 &&
              d.rec_options.size() == 13 && d.selection.size() == 16 &&
              d.f_parameters.size() == 2407,
          "Marlin control dimensions");
  auto shape = [&](const auto &v, int n, int w) {
    require(v.size() == size_t(n), "Unsupported observation count");
    for (auto &r : v) {
      require(r.size() == size_t(w), "Native row width");
      for (double x : r)
        require(std::isfinite(x), "Nonfinite observation");
    }
  };
  shape(d.catches, 4320, 5);
  shape(d.indices, 44, 5);
  shape(d.lengths, 460, 69);
  shape(d.ages, 75, 20);
  shape(d.weights, 296, 102);
  shape(d.length_controls, 16, 7);
  shape(d.age_controls, 16, 7);
  shape(d.age_error, 2, 11);
  shape(d.variance, 112, 3);
  require(d.length_bins.size() == 63 && d.weight_bins.size() == 95,
          "Composition bins");
  for (size_t i = 0; i < 63; ++i)
    require(d.length_bins[i] == 20 + 5 * double(i), "Length bin grid");
  for (size_t i = 0; i < 95; ++i)
    require(d.weight_bins[i] > 0 &&
                (!i || d.weight_bins[i] > d.weight_bins[i - 1]),
            "Weight bins must increase");
  for (double m : d.mortality)
    require(m > 0, "Positive mortality required");
  auto p = [&](int i) { return d.parameters[i].value; };
  require(p(0) > 0 && p(1) > p(0) && p(2) > 0 && p(3) > 0 && p(4) > 0 &&
              p(5) > 0 && p(6) > 0 && p(8) < 0 && p(14) > .2 && p(14) < 1 &&
              p(15) > 0,
          "Invalid biological parameter domain");
  require(d.rec_options == std::vector<double>{1942, 2, 0, 1, 1962, 2006, 2021,
                                               2021, .5, 0, -5, 5, 0},
          "Unsupported recruitment controls");
  std::set<std::tuple<int, int, int>> catchkeys;
  for (auto &r : d.catches) {
    int y = ss3::integer(r[0]), s = ss3::integer(r[1]), f = ss3::integer(r[2]);
    require((y == -999 || (y >= 1952 && y <= 2022)) && s >= 1 && s <= 4 &&
                f >= 1 && f <= 15 && r[3] >= 0 && r[4] > 0 &&
                catchkeys.emplace(y, s, f).second,
            "Catch row/key");
    if (y >= 1952)
      require((r[3] > 0) == bool(d.f_parameters.count({y, s, f})),
              "Catch/F key mismatch");
  }
  for (auto &r : d.indices)
    require(r[0] == std::floor(r[0]) && std::abs(r[0]) >= 1952 &&
                std::abs(r[0]) <= 2022 && r[1] >= 1 && r[1] <= 12 &&
                r[2] == 16 && r[3] > 0 && r[4] > 0,
            "Unsupported survey observation");
  auto comp = [&](const auto &v, int prefix, int nc, int fc, int yc) {
    for (auto &r : v) {
      require(r[yc] == std::floor(r[yc]) && std::abs(r[yc]) >= 1952 &&
                  std::abs(r[yc]) <= 2022 && r[fc] == std::floor(r[fc]) &&
                  r[fc] >= 1 && r[fc] <= 16 && r[nc] > 0,
              "Composition header");
      double sum = 0;
      for (size_t j = prefix; j < r.size(); ++j) {
        require(r[j] >= 0, "Negative composition");
        sum += r[j];
      }
      require(sum > 0, "Empty composition");
    }
  };
  comp(d.lengths, 6, 5, 2, 0);
  comp(d.ages, 9, 8, 2, 0);
  comp(d.weights, 7, 6, 3, 1);
  for (auto &r : d.lengths)
    require(r[1] >= 1 && r[1] <= 12 && r[3] == 0 && r[4] == 0,
            "Length observation timing/sex/partition");
  for (auto &r : d.ages)
    require(r[1] >= 1 && r[1] <= 12 && r[3] == 0 && r[4] == 0 && r[5] == 1 &&
                r[6] == std::floor(r[6]) && r[7] == std::floor(r[7]) &&
                r[6] >= 1 && r[7] >= r[6] && r[7] <= 331,
            "Age observation settings");
  for (auto &r : d.weights)
    require(r[0] == 1 && r[2] >= 1 && r[2] <= 12 && r[4] == 0 && r[5] == 0,
            "Weight observation settings");
  for (int f = 0; f < 16; ++f) {
    auto s = d.selection[f];
    require(s.offset >= 2509 && s.offset <= 2571, "Selection offset");
    require((s.pattern == 5 && s.mirror >= 1 && s.mirror <= f) ||
                (s.pattern == 1 && s.mirror == 0) ||
                (s.pattern == 24 && s.mirror == 0),
            "Selection pattern/mirror");
    require(d.age_controls[f][4] == 0 && d.length_controls[f][4] == 0,
            "Dirichlet compositions unsupported");
    for (auto *ctl : {&d.age_controls[f], &d.length_controls[f]})
      require((*ctl)[1] >= 0 && (*ctl)[2] == 0 && (*ctl)[3] == 0 &&
                  (*ctl)[5] == 0 && (*ctl)[6] > 0,
              "Unsupported composition controls");
    if (s.pattern == 24)
      require(p(s.offset + 4) == -999, "Ascending endpoint unsupported");
  }
  for (double sd : d.age_error[1])
    require(sd > 0, "Age-error SD must be positive");
  for (auto &r : d.variance)
    require(r[0] == std::floor(r[0]) && r[0] >= 1 && r[0] <= 7 &&
                r[1] == std::floor(r[1]) && r[1] >= 1 && r[1] <= 16 &&
                r[2] >= 0,
            "Variance adjustment");
  for (int i = 2573; i < 2605; i += 2)
    require(d.parameters[i].value == 0 && d.parameters[i + 1].value == 10 &&
                d.parameters[i].phase < 0 && d.parameters[i + 1].phase < 0,
            "Nonconstant age selection unsupported");
  require(d.parameters[9].value == 1 && d.parameters[10].value == 1 &&
              d.parameters[11].value == 1 && d.parameters[12].value == .5 &&
              d.parameters[16].value == 0 && d.parameters[17].value == 0,
          "Unsupported fixed biology/SR conventions");
  double sum = 0;
  for (int i = 28; i <= 97; ++i)
    sum += d.parameters[i].value;
  require(std::abs(sum) < 1e-8, "Main recruitment deviations must sum to zero");
  // Current number-frequency translation handles a length interval split at one
  // kg boundary.
  auto wt = [&](double l) {
    return d.parameters[5].value * std::pow(l, d.parameters[6].value);
  };
  for (int b = 0; b < 331; ++b) {
    int crossings = 0;
    for (size_t j = 1; j < 95; ++j)
      if (d.weight_bins[j] > wt(5 + b) && d.weight_bins[j] < wt(6 + b))
        ++crossings;
    require(crossings <= 1,
            "Weight-bin translation would cross multiple boundaries");
  }
  Model m(d);
  m.initial_vector();
}
inline Data convert_ss3(const ss3::fs::path &data, const ss3::fs::path &control,
                        const ss3::fs::path &parameters = {}) {
  using ss3::require;
  ss3::Reader r(data);
  Data d;
  for (int v : {1952, 2022, 4})
    r.expect(v);
  r.expect_row({3, 3, 3, 3});
  for (int v : {2, 1, 1, 10, 1, 16})
    r.expect(v);
  for (int f = 1; f <= 16; ++f) {
    auto row = r.take(6);
    for (int j = 0; j < 5; ++j) {
      double expected = j == 0   ? (f == 16 ? 3 : 1)
                        : j == 1 ? (f == 16 ? 1 : -1)
                        : j == 2 ? 1
                        : j == 3 ? 2
                                 : 0;
      require(ss3::number(row[j]) == expected,
              "Fleet units/timing/structure unsupported");
    }
  }
  d.catches = r.table(5);
  for (int f = 1; f <= 16; ++f)
    r.expect_row({double(f), 0, 0, 0});
  d.indices = r.table(5);
  for (int v : {0, 0, 2, 1, 5, 335, 1})
    r.expect(v);
  for (int i = 0; i < 16; ++i)
    d.length_controls.push_back(r.numbers(7));
  r.expect(63);
  d.length_bins = r.numbers(63);
  d.lengths = r.table(69);
  r.expect(11);
  std::vector<double> ages;
  for (int i = 0; i <= 10; ++i)
    ages.push_back(i);
  r.expect_row(ages);
  r.expect(1);
  for (int i = 0; i < 2; ++i)
    d.age_error.push_back(r.numbers(11));
  for (int i = 0; i < 16; ++i)
    d.age_controls.push_back(r.numbers(7));
  r.expect(1);
  d.ages = r.table(20);
  for (int v : {0, 0, 1, 95, 2, 1})
    r.expect(v);
  r.expect(.001);
  r.expect(296);
  d.weight_bins = r.numbers(95);
  for (int i = 0; i < 296; ++i)
    d.weights.push_back(r.numbers(102));
  for (int v : {0, 0, 0, 999})
    r.expect(v);
  r.end();
  ss3::Reader c(control);
  for (int v : {0, 1, 1, 4, 1, 1, 0})
    c.expect(v);
  c.expect_row({1, 1, 1, 0});
  c.expect(1);
  c.expect(1);
  c.expect_row({1951, 1951});
  c.expect(1);
  c.expect_row({1, 1, 1, 1, 1});
  c.expect(4);
  d.mortality = c.numbers(11);
  for (int v : {1, 0, 10, -999, 0, 0, 2, 1, 1, 3, 0, 1})
    c.expect(v);
  auto add = [&](const std::string &name, ss3::Spec s) {
    d.parameters.push_back({name, s.value, s.lower, s.upper, s.phase});
  };
  for (auto &name : mg_names)
    add(name, ss3::spec(c));
  c.expect_row({0, 0, 0, 0, 0, 0, 0, 0, 0, 0});
  for (int v : {3, 0, 0})
    c.expect(v);
  for (auto &name : sr_names)
    add(name, ss3::spec(c));
  for (int v : {1, 1952, 2021, 1, 1})
    c.expect(v);
  const std::vector<double> rec = {1942, 2,  0, 1,  1962, 2006, 2021,
                                   2021, .5, 0, -5, 5,    0};
  for (double x : rec) {
    c.expect(x);
    d.rec_options.push_back(x);
  }
  for (int a = 10; a >= 1; --a)
    add("Early_InitAge_" + std::to_string(a), {-5, 5, 0, 2});
  for (int y = 1952; y <= 2021; ++y)
    add("Main_RecrDev_" + std::to_string(y), {-5, 5, 0, 1});
  add("Late_RecrDev_2022", {-5, 5, 0, 9});
  add("ForeRecr_2023", {-5, 5, 0, 9});
  c.expect(.2);
  for (int v : {-2010, 4, 20})
    c.expect(v);
  auto fc = c.table(3);
  require(fc.size() == 15, "F fleet setup count");
  for (int f = 0; f < 15; ++f)
    require(fc[f][0] == f + 1 && fc[f][1] > 0 && fc[f][1] < 20 &&
                fc[f][2] == (f == 14 ? 5 : 99),
            "Unsupported F fleet phase");
  c.expect(4);
  std::set<std::tuple<int, int, int>> fishing;
  for (auto &row : d.catches)
    if (row[0] >= 1952 && row[3] > 0)
      fishing.emplace(ss3::integer(row[2]), ss3::integer(row[0]),
                      ss3::integer(row[1]));
  for (auto [f, y, s] : fishing) {
    d.f_parameters[{y, s, f}] = int(d.parameters.size());
    add("F_fleet_" + std::to_string(f) + "_YR_" + std::to_string(y) + "_s_" +
            std::to_string(s),
        {0, 20, fc[f - 1][1], f == 15 ? 5 : -99});
  }
  require(d.parameters.size() == 2507, "F parameter count");
  require(c.table(6) == std::vector<std::vector<double>>{{16, 1, 0, 1, 0, 1}},
          "Survey Q setup");
  for (auto &name : q_names)
    add(name, ss3::spec(c));
  int offset = 2509;
  const std::vector<int> patterns = {24, 24, 24, 24, 5, 24, 24, 5,
                                     24, 1,  5,  5,  5, 5,  5,  24},
                         mirrors = {0, 0, 0, 0, 4, 0, 0, 7,
                                    0, 0, 1, 2, 3, 4, 2, 0};
  for (int f = 0; f < 16; ++f) {
    c.expect_row({double(patterns[f]), 0, 0, double(mirrors[f])});
    d.selection.push_back({patterns[f], mirrors[f], offset});
    offset += patterns[f] == 24 ? 6 : 2;
  }
  for (int f = 0; f < 16; ++f)
    c.expect_row({11, 0, 0, 0});
  for (auto &name : selection_names)
    add(name, ss3::spec(c));
  c.expect(0);
  c.expect(0);
  d.variance = c.table(3);
  c.expect(1);
  c.expect(1);
  auto lambdas = c.table(5);
  require(lambdas.size() == 16, "Survey lambda layout");
  for (int f = 1; f <= 16; ++f)
    require(lambdas[f - 1] ==
                std::vector<double>{1, double(f), 1, f == 16 ? 1. : 0., 1},
            "Likelihood lambdas unsupported");
  c.expect(0);
  c.expect(999);
  c.end();
  int maxphase = 0;
  for (size_t i = 0; i < d.parameters.size(); ++i)
    if (i != 98 && i != 99)
      maxphase = std::max(maxphase, d.parameters[i].phase);
  d.parameters[98].phase = d.parameters[99].phase = maxphase + 1;
  if (!parameters.empty()) {
    ss3::Parameters saved(parameters, 224);
    std::vector<double> v;
    auto append = [&](const std::string &key, int n) {
      auto a = saved.take(key, n);
      v.insert(v.end(), a.begin(), a.end());
    };
    for (int i = 1; i <= 13; ++i)
      append("MGparm[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 5; ++i)
      append("SR_parm[" + std::to_string(i) + "]", 1);
    append("recdev_early", 10);
    append("recdev1", 70);
    append("Fcast_recruitments", 2);
    for (int i = 1; i <= 2407; ++i)
      append("F_rate[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 2; ++i)
      append("Q_parm[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 96; ++i)
      append("selparm[" + std::to_string(i) + "]", 1);
    saved.end();
    ss3::apply(d.parameters, v);
  }
  validate_native(d);
  return d;
}
inline std::string native_text(const Data &d) {
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out << std::setprecision(17) << "MARLIN_INPUT_V1\n"
      << d.parameters.size() << '\n';
  for (auto &p : d.parameters)
    out << p.name << ' ' << p.value << ' ' << p.lower << ' ' << p.upper << ' '
        << p.phase << '\n';
  auto vector = [&](const auto &v) {
    out << v.size() << '\n';
    for (auto x : v)
      out << x << ' ';
    out << '\n';
  };
  for (auto *v : {&d.mortality, &d.rec_options, &d.length_bins, &d.weight_bins})
    vector(*v);
  for (auto &s : d.selection)
    out << s.pattern << ' ' << s.mirror << ' ' << s.offset << '\n';
  out << d.f_parameters.size() << '\n';
  for (auto [key, i] : d.f_parameters) {
    auto [y, s, f] = key;
    out << y << ' ' << s << ' ' << f << ' ' << i << '\n';
  }
  for (auto *group :
       {&d.catches, &d.indices, &d.lengths, &d.ages, &d.weights,
        &d.length_controls, &d.age_controls, &d.age_error, &d.variance}) {
    out << group->size() << '\n';
    for (auto &r : *group)
      vector(r);
  }
  out << "999\n";
  return out.str();
}
} // namespace marlin
