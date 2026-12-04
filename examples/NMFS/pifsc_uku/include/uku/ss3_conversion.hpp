#pragma once
#include "model.hpp"
#include "parameter_names.hpp"
#include "utilities/ss3_reader.hpp"
namespace uku {
inline void validate_native(const Data &d) {
  using ss3::require;
  require(d.parameters.size() == 496 && d.catches.size() == 385 &&
              d.indices.size() == 125 && d.weights.size() == 76 &&
              d.f_parameters.size() == 370,
          "Unsupported uku dimensions");
  std::set<std::pair<int, int>> keys;
  for (auto &r : d.catches) {
    int y = ss3::integer(r[0]), f = ss3::integer(r[2]);
    require((y == -999 || (y >= 1948 && y <= 2023)) && r[1] == 1 && f >= 1 &&
                f <= 7 && r[3] >= 0 && r[4] > 0 && keys.emplace(y, f).second,
            "Invalid/duplicate catch row");
    require(y == -999 || (r[3] > 0) == bool(d.f_parameters.count({y, f - 1})),
            "Catch/F mapping");
  }
  for (auto &r : d.indices)
    require(
        r[0] == std::floor(r[0]) && std::abs(r[0]) >= 1948 &&
            std::abs(r[0]) <= 2023 && r[1] == 1 &&
            (r[2] == 1 || r[2] == 2 || r[2] == 3 || r[2] == 4 || r[2] == 7) &&
            r[3] > 0 && r[4] > 0,
        "Unsupported uku index");
  for (size_t i = 0; i < d.weights.size(); ++i) {
    auto &r = d.weights[i];
    require(r[0] == 1 && r[1] == 1948 + double(i) && r[2] == 1 && r[3] == 1 &&
                r[4] == 0 && r[5] == 2 && r[6] > 0,
            "Weight composition header");
    double sum = 0;
    for (size_t j = 7; j < r.size(); ++j) {
      require(r[j] >= 0, "Negative composition");
      sum += r[j];
    }
    require(sum > 0, "Empty composition");
  }
  for (size_t i = 0; i < 32; ++i)
    require(d.weight_bins[i] > 0 &&
                (!i || d.weight_bins[i] > d.weight_bins[i - 1]),
            "Weight bins must increase");
  for (int i = 0; i < 14; ++i)
    require(d.parameters[i].phase < 0, "Uku biological estimation unsupported");
  auto p = [&](int i) { return d.parameters[i].value; };
  require(p(0) > 0 && p(1) > 1 && p(2) > p(1) && p(3) > 0 && p(4) > 0 &&
              p(6) > 0 && p(7) > 0 && p(9) < 0 && p(13) > 0 && p(13) < 1 &&
              p(15) > .2 && p(15) < 1 && p(16) > 0,
          "Invalid biological parameter domain");
  require(d.parameters[4].value == d.parameters[5].value &&
              d.parameters[17].value == 0 && d.parameters[18].value == 0,
          "Unsupported biology/SR option");
  double sum = 0;
  for (int i = 29; i <= 103; ++i)
    sum += d.parameters[i].value;
  require(std::abs(sum) < 1e-8, "Main recruitment deviations must sum to zero");
  Model m(d);
  m.initial_vector();
}
inline Data convert_ss3(const ss3::fs::path &data, const ss3::fs::path &control,
                        const ss3::fs::path &parameters = {}) {
  using ss3::require;
  ss3::Reader r(data);
  Data d;
  for (double v : {1948, 2023, 1, 12, 2, 1, -1, 32, 1, 7})
    r.expect(v);
  for (int i = 0; i < 7; ++i) {
    auto f = r.take(6);
    require(std::vector<std::string>(f.begin(), f.begin() + 5) ==
                std::vector<std::string>{"1", "-1", "1", "1", "0"},
            "Unsupported fleet units/timing");
  }
  auto rows = [&](auto &out, int width) {
    for (auto &v : r.table(width)) {
      typename std::decay_t<decltype(out)>::value_type a{};
      std::copy(v.begin(), v.end(), a.begin());
      out.push_back(a);
    }
  };
  rows(d.catches, 5);
  for (int f = 1; f <= 7; ++f)
    r.expect_row({double(f), f == 7 ? 0. : 1., 0, 0});
  rows(d.indices, 5);
  for (double v : std::vector<double>{0, 0, 2, 1, 1, 113, 0, 0, 0, 0, 1, 32, 2,
                                      1, 1e-9, 76})
    r.expect(v);
  {
    auto v = r.numbers(32);
    std::copy(v.begin(), v.end(), d.weight_bins.begin());
  }
  for (int i = 0; i < 76; ++i) {
    auto v = r.numbers(39);
    std::array<double, 39> a{};
    std::copy(v.begin(), v.end(), a.begin());
    d.weights.push_back(a);
  }
  for (int v : {0, 0, 0, 999})
    r.expect(v);
  r.end();
  ss3::Reader c(control);
  for (int v : {0, 1, 1, 4, 1, 1, 0})
    c.expect(v);
  c.expect_row({1, 1, 1, 0});
  c.expect(0);
  c.expect(1);
  c.expect_row({1, 1, 1, 1, 1});
  for (int v : {0, 1, 3, 32, -999, 0, 0, 0, 1, 2, 1, 0, 1})
    c.expect(v);
  auto add = [&](const std::string &name, ss3::Spec s) {
    d.parameters.push_back({name, s.lower, s.upper, s.value, s.phase});
  };
  for (int i = 0; i < 14; ++i) {
    auto s = ss3::spec(c);
    if (i == 12) {
      require(s.lower == 1 && s.upper == 1 && s.value == 1 && s.phase < 0,
              "Cohort growth setting");
      s.lower = .1;
      s.upper = 10;
    }
    add(mg_names[i], s);
  }
  c.expect_row({0, 0, 0, 0, 0, 0, 0, 0, 0, 0});
  for (int v : {3, 0, 0})
    c.expect(v);
  for (int i = 0; i < 5; ++i)
    add(sr_names[i], ss3::spec(c));
  for (int v : {1, 1948, 2022, 2, 1})
    c.expect(v);
  for (double v : {-10., 1., 0., 1., 1932.6, 1982., 1987.5, 2012.3, .5241, 0.,
                   -10., 10., 0.})
    c.expect(v);
  for (int a = 10; a >= 1; --a)
    add("Early_InitAge_" + std::to_string(a), {-10, 10, 0, 1});
  for (int y = 1948; y <= 2022; ++y)
    add("Main_RecrDev_" + std::to_string(y), {-10, 10, 0, 2});
  add("Late_RecrDev_2023", {-10, 10, 0, 5});
  add("ForeRecr_2024", {-10, 10, 0, 5});
  for (double v : {.1, -1948., 2., 4.})
    c.expect(v);
  auto fsetup = c.numbers(3);
  require(fsetup[0] > 0 && fsetup[0] < 4 && fsetup[1] == 4 && fsetup[2] == 0,
          "F method controls");
  add("InitF_seas_1_flt_1Com_DSH_Old", ss3::spec(c, 7));
  std::set<std::pair<int, int>> fishing;
  for (auto &row : d.catches)
    if (row[0] >= 1948 && row[3] > 0)
      fishing.emplace(ss3::integer(row[2]), ss3::integer(row[0]));
  for (auto [fleet, year] : fishing) {
    d.f_parameters[{year, fleet - 1}] = int(d.parameters.size());
    add("F_fleet_" + std::to_string(fleet) + "_YR_" + std::to_string(year) +
            "_s_1",
        {0, 4, fsetup[0], 4});
  }
  require(c.table(6) == std::vector<std::vector<double>>{{1, 1, 0, 0, 0, 0},
                                                         {2, 1, 0, 0, 0, 0},
                                                         {3, 1, 0, 0, 0, 0},
                                                         {4, 1, 0, 0, 0, 0},
                                                         {7, 1, 0, 0, 0, 0}},
          "Q controls");
  for (auto &name : q_names)
    add(name, ss3::spec(c));
  for (auto pat : std::vector<std::vector<double>>{{1, 0, 0, 0},
                                                   {5, 0, 0, 1},
                                                   {1, 0, 0, 0},
                                                   {1, 0, 0, 0},
                                                   {1, 0, 0, 0},
                                                   {1, 0, 0, 0},
                                                   {5, 0, 0, 4}})
    c.expect_row(pat);
  for (int i = 0; i < 7; ++i)
    c.expect_row({0, 0, 0, 0});
  for (size_t i = 0; i < selection_names.size(); ++i) {
    auto s = ss3::spec(c);
    if (i == 2 || i == 3 || i == 12 || i == 13) {
      require(s.value == -1 && s.phase < 0, "Mirror selection parameters");
      s.phase = -99;
    }
    add(selection_names[i], s);
  }
  c.expect(0);
  c.expect(0);
  require(c.table(3) ==
              std::vector<std::vector<double>>{
                  {1, 1, .1}, {1, 2, .1}, {1, 3, .1}, {1, 4, .1}, {1, 7, .1}},
          "Variance controls");
  c.expect(5);
  c.expect(1);
  require(c.table(5).empty(), "Likelihood weights unsupported");
  c.expect(0);
  c.expect(999);
  c.end();
  require(d.parameters.size() == 496, "Generated parameter count");
  if (!parameters.empty()) {
    ss3::Parameters saved(parameters, 466);
    std::vector<double> v;
    auto append = [&](std::string k, int n) {
      auto x = saved.take(k, n);
      v.insert(v.end(), x.begin(), x.end());
    };
    for (int i = 1; i <= 14; ++i)
      append("MGparm[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 5; ++i)
      append("SR_parm[" + std::to_string(i) + "]", 1);
    append("recdev_early", 10);
    append("recdev1", 75);
    append("Fcast_recruitments", 2);
    append("init_F[1]", 1);
    for (int i = 1; i <= 370; ++i)
      append("F_rate[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 5; ++i)
      append("Q_parm[" + std::to_string(i) + "]", 1);
    for (int i = 1; i <= 14; ++i)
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
  out << std::setprecision(17) << "UKU1 " << d.parameters.size() << '\n';
  for (auto &p : d.parameters)
    out << p.name << ' ' << p.lower << ' ' << p.upper << ' ' << p.value << ' '
        << p.phase << '\n';
  auto rows = [&](std::string name, const auto &group) {
    out << name << ' ' << group.size() << '\n';
    for (auto &r : group) {
      for (size_t i = 0; i < r.size(); ++i)
        out << (i ? " " : "") << r[i];
      out << '\n';
    }
  };
  rows("catches", d.catches);
  rows("indices", d.indices);
  rows("weights", d.weights);
  out << "weight_bins 32\n";
  for (auto x : d.weight_bins)
    out << x << ' ';
  out << '\n';
  return out.str();
}
} // namespace uku
