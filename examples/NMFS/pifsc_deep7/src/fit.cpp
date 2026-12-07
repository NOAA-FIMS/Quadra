#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "model.hpp"
#include "model/parameter.hpp"
#include <Eigen/Dense>
#include <filesystem>
#include <iomanip>
#include <iostream>
DECLARE_ADGRAPH();
int main(int argc, char **argv) {
  try {
    Deep7 model(argc > 1 ? argv[1] : "build/model_input.txt");
    std::filesystem::create_directories("build/fit");
    std::ofstream summary("build/fit/starts.csv");
    summary
        << std::setprecision(17)
        << "start,objective,gradient_norm,iterations,accepted,lbfgs_converged,"
           "lbfgs_gradient_norm,newton_steps,min_newton_hessian_eigenvalue\n";
    bool passed = true;
    for (int start = 0; start < 5; ++start) {
      auto x = model.initial_vector();
      for (size_t i = 0; i < x.size(); ++i)
        x[i] += .05 * start * std::sin(double(i + 1) * (start + 1));
      quadra::ParameterVector params;
      for (size_t i = 0; i < x.size(); ++i)
        params.add(quadra::Parameter("coordinate_" + std::to_string(i), x[i]));
      auto fit = quadra::optimize_lbfgs(
          model, params, quadra::default_laplace_options(), 5000, 1e-5);
      auto g = quadra::evaluate_gradient(model, fit.par);
      double raw_gradient = g.gradient_norm_m, min_eigenvalue = 0;
      int newton_steps = 0;
      for (int round = 0; round < 8 && g.gradient_norm_m > 1e-5; ++round) {
        const int size = fit.par.size();
        Eigen::MatrixXd H(size, size);
        Eigen::VectorXd gradient(size);
        for (int j = 0; j < size; ++j) {
          auto up = fit.par, down = fit.par;
          up[j] += 1e-5;
          down[j] -= 1e-5;
          auto gp = quadra::evaluate_gradient(model, up),
               gm = quadra::evaluate_gradient(model, down);
          for (int i = 0; i < size; ++i)
            H(i, j) = (gp.gradient_m[i] - gm.gradient_m[i]) / 2e-5;
          gradient[j] = g.gradient_m[j];
        }
        H = (.5 * (H + H.transpose())).eval();
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(H);
        if (eig.info() != Eigen::Success || !H.allFinite() ||
            eig.eigenvalues().minCoeff() <= 0)
          break;
        min_eigenvalue = eig.eigenvalues().minCoeff();
        Eigen::VectorXd delta = H.ldlt().solve(gradient);
        if (!delta.allFinite())
          break;
        if (delta.norm() > .1)
          delta *= .1 / delta.norm();
        bool improved = false;
        for (double alpha = 1.; alpha >= 1. / 128; alpha *= .5) {
          auto candidate = fit.par;
          for (int j = 0; j < size; ++j)
            candidate[j] -= alpha * delta[j];
          auto next = quadra::evaluate_gradient(model, candidate);
          if (std::isfinite(next.objective_value_m) &&
              next.objective_value_m <= g.objective_value_m + 1e-9 &&
              next.gradient_norm_m < .8 * g.gradient_norm_m) {
            fit.par = candidate;
            g = next;
            ++newton_steps;
            improved = true;
            break;
          }
        }
        if (!improved)
          break;
      }
      // A fresh gradient gate is required after either optimizer path.
      bool accepted = (fit.converged || newton_steps > 0) &&
                      std::isfinite(g.objective_value_m) &&
                      std::isfinite(g.gradient_norm_m) &&
                      g.gradient_norm_m <= 1e-5;
      std::ofstream out("build/point_fit_" + std::to_string(start) + ".csv");
      out << std::setprecision(17) << "coordinate,value,gradient,numerical\n";
      for (size_t i = 0; i < fit.par.size(); ++i) {
        auto p = fit.par, m = fit.par;
        p[i] += 1e-6;
        m[i] -= 1e-6;
        double fd = (model(p) - model(m)) / 2e-6;
        if (!std::isfinite(fd) ||
            std::abs(fd - g.gradient_m[i]) > 3e-4 * (1 + std::abs(fd)))
          accepted = false;
        out << i << ',' << fit.par[i] << ',' << g.gradient_m[i] << ',' << fd
            << '\n';
      }
      std::ofstream objective("build/objective_fit_" + std::to_string(start) +
                              ".txt");
      objective << std::setprecision(17) << g.objective_value_m << '\n';
      summary << start << ',' << g.objective_value_m << ',' << g.gradient_norm_m
              << ',' << fit.iterations << ',' << accepted << ','
              << fit.converged << ',' << raw_gradient << ',' << newton_steps
              << ',' << min_eigenvalue << '\n';
      summary.flush();
      std::cout << "Start " << start << " objective " << std::setprecision(17)
                << g.objective_value_m << " gradient " << g.gradient_norm_m
                << " accepted " << accepted << '\n';
      passed = passed && accepted;
    }
    return passed ? 0 : 1;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
