#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "marlin/fit_io.hpp"
#include "marlin/model.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
DECLARE_ADGRAPH();
using Matrix = Eigen::MatrixXd;
void write_matrix(const std::string &path, const Matrix &h,
                  const std::vector<std::string> &names) {
  std::ofstream out(path);
  out << std::setprecision(17) << "parameter";
  for (auto &n : names)
    out << ',' << n;
  out << '\n';
  for (int i = 0; i < h.rows(); ++i) {
    out << names[i];
    for (int j = 0; j < h.cols(); ++j)
      out << ',' << h(i, j);
    out << '\n';
  }
  if (!out)
    throw std::runtime_error("matrix write failed");
}
Matrix read_matrix(const std::string &path,
                   const std::vector<std::string> &names) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  std::string header = "parameter";
  for (auto &n : names)
    header += "," + n;
  if (line != header)
    throw std::runtime_error("matrix order/header: " + path);
  Matrix m(names.size(), names.size());
  for (size_t i = 0; i < names.size(); ++i) {
    if (!std::getline(in, line))
      throw std::runtime_error("incomplete matrix");
    std::stringstream ss(line);
    std::string cell;
    std::getline(ss, cell, ',');
    if (cell != names[i])
      throw std::runtime_error("matrix row order");
    for (size_t j = 0; j < names.size(); ++j) {
      if (!std::getline(ss, cell, ','))
        throw std::runtime_error("matrix width");
      m(i, j) = std::stod(cell);
    }
    if (std::getline(ss, cell, ','))
      throw std::runtime_error("extra matrix cell");
  }
  if (std::getline(in, line) || !m.allFinite())
    throw std::runtime_error("invalid matrix");
  return m;
}
struct ScaledModel : quadra::QuadraModel<ScaledModel> {
  const marlin::Model &model;
  std::vector<double> center;
  Matrix factor;
  ScaledModel(const marlin::Model &m, std::vector<double> c, Matrix f)
      : model(m), center(std::move(c)), factor(std::move(f)) {}
  std::vector<std::string> parameter_names_impl() const {
    return model.parameter_names_impl();
  }
  template <class T> std::vector<T> original(const std::vector<T> &z) const {
    std::vector<T> x;
    for (size_t i = 0; i < z.size(); ++i) {
      T v = T(center[i]);
      for (size_t j = 0; j < z.size(); ++j)
        if (factor(i, j) != 0)
          v += T(factor(i, j)) * z[j];
      x.push_back(v);
    }
    return x;
  }
  template <class T> T operator()(const std::vector<T> &z) const {
    return model(original(z));
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &z, quadra::ModelReportContext &) const {
    return model(original(z));
  }
};
int main(int argc, char **argv) {
  try {
    const std::string mode = argc > 1 ? argv[1] : "curvature";
    marlin::Model model(marlin::fitted_data());
    auto x = model.initial_vector();
    auto names = model.parameter_names_impl();
    auto base = quadra::evaluate_gradient(model, x);
    std::cout << std::setprecision(16) << "Fitted objective "
              << base.objective_value_m << "; gradient " << base.gradient_norm_m
              << std::endl;
    if (mode == "curvature") {
      for (const auto &item : std::vector<std::pair<std::string, double>>{
               {"coarse", 1e-6}, {"fine", 5e-7}}) {
        Matrix h(x.size(), x.size());
        for (size_t j = 0; j < x.size(); ++j) {
          auto up = x, down = x;
          up[j] += item.second;
          down[j] -= item.second;
          auto gp = quadra::evaluate_gradient(model, up),
               gm = quadra::evaluate_gradient(model, down);
          for (size_t i = 0; i < x.size(); ++i)
            h(i, j) = (gp.gradient_m[i] - gm.gradient_m[i]) / (2 * item.second);
          if (j % 10 == 0)
            std::cout << item.first << " Hessian " << j << '/' << x.size()
                      << std::endl;
        }
        write_matrix("build/marlin_hessian_" + item.first + ".csv", h, names);
      }
      std::ofstream coords("build/uncertainty_coordinates.csv");
      coords << std::setprecision(17)
             << "parameter,coordinate,native,lower,upper\n";
      for (size_t i = 0; i < x.size(); ++i) {
        const auto &p = model.data.parameters[model.free[i]];
        coords << names[i] << ',' << x[i] << ',' << p.value << ',' << p.lower
               << ',' << p.upper << '\n';
      }
    } else if (mode == "analyze") {
      Matrix a = read_matrix("build/marlin_hessian_coarse.csv", names),
             b = read_matrix("build/marlin_hessian_fine.csv", names);
      Eigen::VectorXd scale(b.rows());
      for (int i = 0; i < b.rows(); ++i) {
        if (!(b(i, i) > 0))
          throw std::runtime_error("nonpositive Hessian diagonal: " + names[i]);
        scale(i) = 1 / std::sqrt(b(i, i));
      }
      Matrix ac = scale.asDiagonal() * a * scale.asDiagonal(),
             bc = scale.asDiagonal() * b * scale.asDiagonal();
      double asym = std::max((ac - ac.transpose()).norm() / ac.norm(),
                             (bc - bc.transpose()).norm() / bc.norm()),
             step = (ac - bc).norm() / bc.norm();
      Matrix sa = (ac + ac.transpose()) * .5, sb = (bc + bc.transpose()) * .5;
      Eigen::SelfAdjointEigenSolver<Matrix> ea(sa), eb(sb);
      double mine = eb.eigenvalues().minCoeff(),
             maxe = eb.eigenvalues().maxCoeff();
      bool valid = ea.info() == Eigen::Success && eb.info() == Eigen::Success &&
                   ea.eigenvalues().minCoeff() > 0 && mine > 0 && asym < 1e-4 &&
                   step < 1e-4;
      Matrix covariance, coarse;
      double change = 0;
      if (valid) {
        covariance = scale.asDiagonal() * eb.eigenvectors() *
                     eb.eigenvalues().cwiseInverse().asDiagonal() *
                     eb.eigenvectors().transpose() * scale.asDiagonal();
        coarse = scale.asDiagonal() * ea.eigenvectors() *
                 ea.eigenvalues().cwiseInverse().asDiagonal() *
                 ea.eigenvectors().transpose() * scale.asDiagonal();
        for (int i = 0; i < b.rows(); ++i)
          change = std::max(
              change, std::abs(std::sqrt(coarse(i, i) / covariance(i, i)) - 1));
        valid = change < .01 && covariance.allFinite();
      }
      std::ofstream report("build/curvature_summary.json");
      report << std::setprecision(17)
             << "{\n\"accepted\": " << (valid ? "true" : "false")
             << ",\n\"scaled_asymmetry\": " << asym
             << ",\n\"scaled_step_difference\": " << step
             << ",\n\"scaled_minimum_eigenvalue\": " << mine
             << ",\n\"scaled_maximum_eigenvalue\": " << maxe
             << ",\n\"maximum_se_step_change\": " << change << "\n}\n";
      report.close();
      std::cout << "Curvature accepted=" << valid << " asym=" << asym
                << " step=" << step << " min=" << mine
                << " SE change=" << change << std::endl;
      std::ofstream eig("build/weak_directions.csv");
      eig << std::setprecision(17)
          << "direction,eigenvalue,parameter,scaled_loading\n";
      for (int k = 0; k < 5; ++k)
        for (int i = 0; i < b.rows(); ++i)
          if (std::abs(eb.eigenvectors()(i, k)) > .1)
            eig << k << ',' << eb.eigenvalues()[k] << ',' << names[i] << ','
                << eb.eigenvectors()(i, k) << '\n';
      if (!valid)
        return 2;
      write_matrix("build/coordinate_covariance.csv", covariance, names);
      std::ofstream se("build/parameter_uncertainty.csv");
      se << std::setprecision(17)
         << "parameter,estimate,coordinate_se,native_delta_se,lower95_bounded,"
            "upper95_bounded\n";
      for (size_t j = 0; j < x.size(); ++j) {
        const auto &p = model.data.parameters[model.free[j]];
        double sd = std::sqrt(covariance(j, j)), prob = marlin::logistic(x[j]),
               nsd = (p.upper - p.lower) * prob * (1 - prob) * sd;
        se << names[j] << ',' << p.value << ',' << sd << ',' << nsd << ','
           << p.lower + (p.upper - p.lower) * marlin::logistic(x[j] - 1.96 * sd)
           << ','
           << p.lower + (p.upper - p.lower) * marlin::logistic(x[j] + 1.96 * sd)
           << '\n';
      }
    } else if (mode == "starts") {
      Matrix cov = read_matrix("build/coordinate_covariance.csv", names);
      Eigen::LLT<Matrix> ch(cov);
      if (ch.info() != Eigen::Success)
        throw std::runtime_error("covariance Cholesky failed");
      ScaledModel scaled(model, x, ch.matrixL());
      std::ofstream report("build/alternate_starts.csv");
      report << std::setprecision(17)
             << "seed,start_objective,final_objective,scaled_gradient_norm,"
                "original_gradient_norm,iterations,accepted\n";
      for (int seed : {17, 41, 93}) {
        std::mt19937 rng(seed);
        std::normal_distribution<double> normal(0, .05);
        quadra::ParameterVector pars;
        std::vector<double> z;
        for (auto &name : names) {
          double v = normal(rng);
          z.push_back(v);
          pars.add(quadra::Parameter(name, v));
        }
        double initial = model(scaled.original(z));
        std::cout << "Start seed " << seed << " objective " << initial
                  << std::endl;
        auto fit = quadra::optimize_lbfgs(
            scaled, pars, quadra::default_laplace_options(), 300, 1e-5);
        auto point = scaled.original(fit.par);
        auto original = quadra::evaluate_gradient(model, point);
        bool ok = fit.converged && fit.grad_norm < 1e-5 &&
                  std::abs(original.objective_value_m -
                           base.objective_value_m) < 1e-4;
        report << seed << ',' << initial << ',' << original.objective_value_m
               << ',' << fit.grad_norm << ',' << original.gradient_norm_m << ','
               << fit.iterations << ',' << ok << '\n';
        report.flush();
        if (!ok)
          throw std::runtime_error("alternate start failed");
      }
    } else
      throw std::runtime_error("Use curvature, analyze or starts");
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
