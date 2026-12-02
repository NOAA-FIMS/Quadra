#include "marlin/fit_io.hpp"
#include "marlin/model.hpp"
#include <Eigen/Dense>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
using Matrix = Eigen::MatrixXd;
std::vector<std::string> split(const std::string &line) {
  std::stringstream ss(line);
  std::string item;
  std::vector<std::string> v;
  while (std::getline(ss, item, ','))
    v.push_back(item);
  return v;
}
Matrix read(const std::string &path, const std::vector<std::string> &names,
            std::vector<std::string> &columns) {
  std::ifstream in(path);
  std::string line;
  if (!std::getline(in, line))
    throw std::runtime_error("missing matrix: " + path);
  columns = split(line);
  if (columns.empty() || columns[0] != "parameter")
    throw std::runtime_error("matrix header");
  columns.erase(columns.begin());
  Matrix m(names.size(), columns.size());
  for (size_t i = 0; i < names.size(); ++i) {
    if (!std::getline(in, line))
      throw std::runtime_error("matrix rows");
    auto row = split(line);
    if (row.size() != columns.size() + 1 || row[0] != names[i])
      throw std::runtime_error("matrix order");
    for (size_t j = 0; j < columns.size(); ++j)
      m(i, j) = std::stod(row[j + 1]);
  }
  if (std::getline(in, line) || !m.allFinite())
    throw std::runtime_error("invalid matrix");
  return m;
}
int main() {
  try {
    marlin::Model model(marlin::fitted_data());
    auto names = model.parameter_names_impl();
    std::vector<std::string> covnames, coarse_names, fine_names;
    auto cov = read("build/coordinate_covariance.csv", names, covnames),
         a = read("build/management_jacobian_coarse.csv", names, coarse_names),
         b = read("build/management_jacobian_fine.csv", names, fine_names);
    if (covnames != names || coarse_names != fine_names)
      throw std::runtime_error("covariance/Jacobian names");
    std::ifstream estimates("build/management_estimates.csv");
    std::string line;
    std::getline(estimates, line);
    struct Row {
      std::string name;
      double estimate, se, coarse_se, lo, hi;
    };
    std::vector<Row> rows;
    double maxchange = 0;
    for (size_t j = 0; j < fine_names.size(); ++j) {
      if (!std::getline(estimates, line))
        throw std::runtime_error("missing derived estimate");
      auto row = split(line);
      if (row.size() != 2 || row[0] != fine_names[j])
        throw std::runtime_error("derived estimate order");
      double estimate = std::stod(row[1]),
             v = (b.col(j).transpose() * cov * b.col(j))(0),
             vc = (a.col(j).transpose() * cov * a.col(j))(0);
      if (v < 0 || vc < 0 || !std::isfinite(v) || !std::isfinite(vc))
        throw std::runtime_error("invalid derived variance");
      double sd = std::sqrt(v), sc = std::sqrt(vc),
             change = sd > 1e-10 ? std::abs(sc / sd - 1) : std::abs(sc - sd);
      maxchange = std::max(maxchange, change);
      double low = estimate, high = estimate;
      if (estimate > 0) {
        double logsd = sd / estimate;
        low = estimate * std::exp(-1.96 * logsd);
        high = estimate * std::exp(1.96 * logsd);
      }
      rows.push_back({row[0], estimate, sd, sc, low, high});
    }
    if (maxchange > .01)
      throw std::runtime_error(
          "derived standard errors change by over 1% between steps");
    std::ofstream out("build/management_uncertainty.csv");
    out << std::setprecision(17)
        << "quantity,estimate,se,cv,lower95_log_delta,upper95_log_delta,coarse_"
           "se\n";
    for (auto &r : rows)
      out << r.name << ',' << r.estimate << ',' << r.se << ','
          << (r.estimate > 0 ? r.se / r.estimate : 0) << ',' << r.lo << ','
          << r.hi << ',' << r.coarse_se << '\n';
    std::ofstream summary("build/derived_uncertainty_summary.json");
    summary << std::setprecision(17)
            << "{\"accepted\": true, \"quantities\": " << rows.size()
            << ", \"max_se_step_change\": " << maxchange
            << ", \"scope\": "
               "\"local_parameter_uncertainty_no_future_process_or_observation_"
               "error\"}\n";
    std::cout << "Validated " << rows.size()
              << " derived uncertainties; maximum two-step SE change "
              << maxchange << std::endl;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
