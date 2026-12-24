#pragma once
// Example-specific derived outputs; inference is delegated to the assessment's
// validated full-Hessian and correlated delta-method machinery.
#include "swordfish/native_json.hpp"
#include "swordfish/reference_uncertainty.hpp"
#include "swordfish/report.hpp"
#include <iostream>

namespace quadra_swordfish {
struct HistoricalEstimate {
  std::string kind, key, quantity, units;
  int year;
  double value;
  bool positive;
};
inline const std::array<std::string, 6> annual_names{
    "biomass_january",
    "age1plus_biomass_january",
    "spawning_biomass",
    "recruitment_thousands",
    "annual_F_SS3_units4_ages1_10",
    "dead_catch_tonnes"};

inline std::vector<HistoricalEstimate>
historical_estimates(const swordfish::SwordfishModel &model,
                     const std::vector<double> &x) {
  auto native = model.decode(x);
  swordfish::FixedBiology fixed(model.data, model.baseline,
                                model.use_fixed_biology_cache);
  const auto run = swordfish::run_population(model.data, native.first,
                                             native.second, &fixed);
  const auto fit = swordfish::evaluate_likelihood(
      model.data, native.first, native.second, run, 5, &fixed);
  std::vector<HistoricalEstimate> result;
  for (const auto &row : swordfish::annual_assessment_rows(
           model.data, native.first, run, &fixed)) {
    for (size_t j = 0; j < row.values.size(); ++j) {
      const std::string units = j == 3   ? "thousands_of_fish"
                                : j == 4 ? "per_year"
                                         : "tonnes";
      result.push_back({"annual", std::to_string(row.year), annual_names[j],
                        units, row.year, row.values[j], true});
    }
  }
  for (const auto &item : native.second)
    result.push_back({"recruitment_deviation", std::to_string(item.first),
                      "log_deviation", "log_scale", item.first, item.second,
                      false});
  for (size_t i = 0; i < fit.indices.size(); ++i) {
    const auto &r = fit.indices[i];
    result.push_back({"index", std::to_string(i), "expected",
                      "input_index_units", r.year, r.prediction, true});
  }
  for (size_t i = 0; i < fit.lengths.size(); ++i) {
    const auto &r = fit.lengths[i];
    result.push_back({"length", std::to_string(i), "expected_mean", "cm",
                      r.year, r.expected_mean, true});
  }
  for (const auto &r : result)
    if (!std::isfinite(r.value) || (r.positive && !(r.value > 0)))
      throw std::runtime_error("Invalid historical uncertainty estimate: " +
                               r.quantity);
  return result;
}

inline void write_historical_uncertainty(swordfish::SwordfishModel &model,
                                         const std::vector<double> &x,
                                         const std::filesystem::path &folder,
                                         std::ostream &progress) {
  // This call computes and validates fresh curvature, never loads a previous
  // fit.
  const auto reference =
      swordfish::write_reference_point_uncertainty(model, x, folder, progress);
  auto estimates = historical_estimates(model, x);
  const int n = x.size(), base_count = estimates.size();
  const int years =
      model.data.dimensions.last_year - model.data.dimensions.first_year + 1;
  std::array<Eigen::MatrixXd, 2> jacobian{
      Eigen::MatrixXd(base_count + 3 * years, n),
      Eigen::MatrixXd(base_count + 3 * years, n)};
  const auto coordinates = model.parameter_names_impl();
  for (int pass = 0; pass < 2; ++pass) {
    const double step = pass == 0 ? 1e-4 : 5e-5;
    for (int j = 0; j < n; ++j) {
      auto plus = x, minus = x;
      plus[j] += step;
      minus[j] -= step;
      const auto a = historical_estimates(model, plus),
                 b = historical_estimates(model, minus);
      if (a.size() != estimates.size() || b.size() != estimates.size())
        throw std::runtime_error(
            "Historical output schema changed during differentiation");
      for (int i = 0; i < base_count; ++i) {
        if (a[i].kind != estimates[i].kind || a[i].key != estimates[i].key ||
            a[i].quantity != estimates[i].quantity || b[i].kind != a[i].kind ||
            b[i].key != a[i].key || b[i].quantity != a[i].quantity)
          throw std::runtime_error(
              "Historical output order changed during differentiation");
        jacobian[pass](i, j) = (a[i].value - b[i].value) / (2 * step);
      }
      if (j % 7 == 0 || j == n - 1)
        progress << "Historical uncertainty step " << step << ": column "
                 << j + 1 << '/' << n << std::endl;
    }
  }
  const auto reference_row = [&](const std::string &benchmark,
                                 const std::string &quantity) {
    for (size_t i = 0; i < reference.estimates.size(); ++i)
      if (reference.estimates[i].benchmark == benchmark &&
          reference.estimates[i].quantity == quantity)
        return static_cast<int>(i);
    throw std::runtime_error("Required reference quantity missing");
  };
  const std::array<int, 3> denominators{
      reference_row("MSY", "SSB_tonnes"),
      reference_row("MSY", "annual_F_SS3_units4_ages1_10"),
      reference_row("unfished", "SSB_tonnes")};
  const std::array<std::string, 3> ratio_names{"SSB_over_SSB_MSY",
                                               "F_over_F_MSY", "SSB_over_SSB0"};
  for (int y = 0; y < years; ++y) {
    for (int k = 0; k < 3; ++k) {
      const int numerator = 6 * y + (k == 1 ? 4 : 2),
                denominator = denominators[k];
      const double a = estimates[numerator].value,
                   b = reference.estimates[denominator].value;
      if (!(b > 0))
        throw std::runtime_error("Nonpositive reference denominator");
      const int row = base_count + 3 * y + k;
      estimates.push_back({"ratio", estimates[numerator].key, ratio_names[k],
                           "ratio", estimates[numerator].year, a / b, true});
      for (int pass = 0; pass < 2; ++pass) {
        const auto &rj =
            pass == 0 ? reference.coarse_jacobian : reference.fine_jacobian;
        jacobian[pass].row(row) = jacobian[pass].row(numerator) / b -
                                  (a / (b * b)) * rj.row(denominator);
      }
    }
  }
  const auto covariance =
      swordfish::delta_covariance(jacobian[1], reference.curvature.covariance);
  const auto coarse_j =
      swordfish::delta_covariance(jacobian[0], reference.curvature.covariance);
  const auto coarse_h = swordfish::delta_covariance(
      jacobian[1], reference.curvature.coarse_covariance);
  double maximum_change = 0.;
  for (int i = 0; i < int(estimates.size()); ++i) {
    if (covariance(i, i) < 0 || coarse_j(i, i) < 0 || coarse_h(i, i) < 0)
      throw std::runtime_error("Negative historical output variance");
    const double se = std::sqrt(covariance(i, i));
    // Numerically fixed outputs (notably biomass-unit catches) can have tiny
    // differencing noise. Validate SE changes with an explicit absolute floor,
    // without altering the estimates, Jacobians, covariance or displayed bands.
    const double denominator =
        std::max(se, std::max(std::abs(estimates[i].value), 1.) * 1e-7);
    maximum_change = std::max(
        {maximum_change, std::abs(std::sqrt(coarse_j(i, i)) - se) / denominator,
         std::abs(std::sqrt(coarse_h(i, i)) - se) / denominator});
  }
  if (maximum_change > 1e-3)
    throw std::runtime_error("Historical SEs sensitive to numerical steps");
  std::vector<std::string> labels;
  for (const auto &r : estimates)
    labels.push_back(r.kind + "/" + r.key + "/" + r.quantity);
  for (int pass = 0; pass < 2; ++pass)
    swordfish::write_uncertainty_matrix(
        folder / (pass == 0 ? "historical_jacobian_coarse.csv"
                            : "historical_jacobian_fine.csv"),
        jacobian[pass], labels, coordinates);
  std::ofstream out(folder / "historical_uncertainty.csv");
  out << "kind,key,year,quantity,units,estimate,standard_error,lower95,upper95,"
         "interval_method\n"
      << std::setprecision(17);
  for (int i = 0; i < int(estimates.size()); ++i) {
    const auto &r = estimates[i];
    double se = std::sqrt(covariance(i, i)), lower, upper;
    if (r.positive) {
      const auto interval =
          swordfish::positive_delta_interval(r.value, covariance(i, i));
      lower = interval.lower;
      upper = interval.upper;
    } else {
      lower = r.value - 1.95996398454005 * se;
      upper = r.value + 1.95996398454005 * se;
    }
    if (!std::isfinite(lower) || !std::isfinite(upper))
      throw std::runtime_error("Nonfinite historical interval");
    out << r.kind << ',' << r.key << ',' << r.year << ',' << r.quantity << ','
        << r.units << ',' << r.value << ',' << se << ',' << lower << ','
        << upper << ',' << (r.positive ? "log_Wald_95" : "identity_Wald_95")
        << '\n';
  }
  out.flush();
  if (!out)
    throw std::runtime_error("Cannot write historical uncertainty");
  const int terminal = base_count + 3 * (years - 1);
  Eigen::MatrixXd terminal_log_covariance(2, 2);
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j)
      terminal_log_covariance(i, j) =
          covariance(terminal + i, terminal + j) /
          (estimates[terminal + i].value * estimates[terminal + j].value);
  swordfish::write_uncertainty_matrix(
      folder / "terminal_log_ratio_covariance.csv", terminal_log_covariance,
      {"log_SSB_over_SSB_MSY", "log_F_over_F_MSY"},
      {"log_SSB_over_SSB_MSY", "log_F_over_F_MSY"});
  swordfish::Json status{{"passed", true},
                         {"confidence_level", 0.95},
                         {"coordinates", n},
                         {"quantities", estimates.size()},
                         {"maximum_historical_SE_step_change", maximum_change},
                         {"SE_step_denominator_relative_floor", 1e-7},
                         {"steps", {1e-4, 5e-5}},
                         {"pointwise", true},
                         {"process_uncertainty_included", false},
                         {"method", "full correlated local delta method; fresh "
                                    "joint penalized likelihood curvature"},
                         {"ratio_denominator_uncertainty_included", true},
                         {"regularization_used", false},
                         {"saved_covariance_used", false}};
  std::ofstream manifest(folder / "historical_uncertainty_summary.json");
  manifest << status.dump(2) << '\n';
  manifest.flush();
  if (!manifest)
    throw std::runtime_error("Cannot write historical uncertainty summary");
  progress << "Historical confidence intervals validated; full correlations "
              "retained."
           << std::endl;
}
} // namespace quadra_swordfish
