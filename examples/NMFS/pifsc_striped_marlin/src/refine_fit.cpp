#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "marlin/fit_io.hpp"
#include "marlin/management.hpp"
#include "marlin/model.hpp"
#include "refinement/point_io.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
DECLARE_ADGRAPH();
using Matrix = Eigen::MatrixXd;
Matrix matrix(const std::string &path, const std::vector<std::string> &names) {
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  std::string header = "parameter";
  for (auto &n : names)
    header += "," + n;
  if (line != header)
    throw std::runtime_error("matrix header/order: " + path);
  Matrix m(names.size(), names.size());
  for (size_t i = 0; i < names.size(); ++i) {
    if (!std::getline(in, line))
      throw std::runtime_error("matrix rows");
    std::stringstream ss(line);
    std::string t;
    std::getline(ss, t, ',');
    if (t != names[i])
      throw std::runtime_error("matrix row order");
    for (size_t j = 0; j < names.size(); ++j) {
      if (!std::getline(ss, t, ','))
        throw std::runtime_error("matrix width");
      m(i, j) = std::stod(t);
    }
  }
  if (std::getline(in, line) || !m.allFinite())
    throw std::runtime_error("invalid matrix");
  return m;
}
void snapshot(const marlin::Model &m, const std::vector<double> &x,
              const std::string &prefix) {
  auto p = m.decode(x);
  marlin::Likelihood<double> fit(m.data, p);
  p[2507] = fit.log_q;
  std::ofstream out(prefix + "_parameters.csv");
  out << std::setprecision(17) << "parameter,value\n";
  for (size_t i = 0; i < p.size(); ++i)
    out << m.data.parameters[i].name << ',' << p[i] << '\n';
  std::ofstream coords(prefix + "_coordinates.csv");
  coords << std::setprecision(17) << "parameter,coordinate\n";
  auto names = m.parameter_names_impl();
  for (size_t i = 0; i < x.size(); ++i)
    coords << names[i] << ',' << x[i] << '\n';
  std::ofstream c(prefix + "_likelihood.csv");
  c << std::setprecision(17) << "component,value\n";
  for (auto &kv : fit.components)
    c << kv.first << ',' << kv.second << '\n';
  c << "TOTAL," << fit.total << '\n';
  std::ofstream v(prefix + "_management.csv");
  v << std::setprecision(17) << "quantity,estimate\n";
  for (auto &kv : marlin::Management(m.data, p).quantities())
    v << kv.first << ',' << kv.second << '\n';
}
struct Subspace : quadra::QuadraModel<Subspace> {
  const marlin::Model &m;
  std::vector<double> center;
  Matrix factor;
  std::vector<std::string> names;
  Subspace(const marlin::Model &model, std::vector<double> c, Matrix f,
           std::vector<std::string> n)
      : m(model), center(std::move(c)), factor(std::move(f)),
        names(std::move(n)) {}
  std::vector<std::string> parameter_names_impl() const { return names; }
  template <class T> std::vector<T> original(const std::vector<T> &z) const {
    std::vector<T> x;
    for (size_t i = 0; i < center.size(); ++i) {
      T v = T(center[i]);
      for (size_t j = 0; j < z.size(); ++j)
        if (factor(i, j) != 0)
          v += T(factor(i, j)) * z[j];
      x.push_back(v);
    }
    return x;
  }
  template <class T> T operator()(const std::vector<T> &z) const {
    return m(original(z));
  }
  template <class T>
  T evaluate_impl(const std::vector<T> &z, quadra::ModelReportContext &) const {
    return (*this)(z);
  }
};
int main(int argc, char **argv) {
  try {
    if (argc < 5)
      throw std::runtime_error(
          "Use refine_fit polish|profile fit.csv covariance.csv prefix "
          "[parameter native_value]");
    const std::string mode = argv[1], prefix = argv[4];
    std::filesystem::create_directories(
        std::filesystem::path(prefix).parent_path());
    marlin::Model model(marlin::fitted_data(argv[2]));
    auto x = (mode == "polish" || mode == "verify") && argc > 5
                 ? refinement::coordinates(model, argv[5])
             : (mode == "profile" || mode == "release") && argc > 7
                 ? refinement::coordinates(model, argv[7])
                 : model.initial_vector();
    auto names = model.parameter_names_impl();
    Matrix cov = matrix(argv[3], names);
    auto base = quadra::evaluate_gradient(model, x);
    Eigen::VectorXd g = Eigen::Map<Eigen::VectorXd>(base.gradient_m.data(),
                                                    base.gradient_m.size());
    if (mode == "polish" || mode == "verify") {
      double metric = std::sqrt(std::max(0., g.dot(cov * g)));
      std::cout << std::setprecision(17) << "Initial objective "
                << base.objective_value_m << " raw gradient "
                << base.gradient_norm_m << " information gradient " << metric
                << std::endl;
      std::ofstream trace(prefix + "_trace.csv");
      trace << std::setprecision(17)
            << "iteration,objective,raw_gradient_norm,information_gradient_"
               "norm,step\n";
      trace << 0 << ',' << base.objective_value_m << ',' << base.gradient_norm_m
            << ',' << metric << ",0\n";
      int iter = 0;
      bool stalled = false;
      const double initial = base.objective_value_m;
      for (; iter < (mode == "verify" ? 0 : 12) && metric > 1e-10; ++iter) {
        Eigen::VectorXd direction = -cov * g;
        bool accepted = false;
        for (double alpha = 1; alpha >= 1e-6; alpha *= .5) {
          auto trial = x;
          for (size_t i = 0; i < x.size(); ++i)
            trial[i] += alpha * direction(i);
          auto gt = quadra::evaluate_gradient(model, trial);
          Eigen::VectorXd gradient = Eigen::Map<Eigen::VectorXd>(
              gt.gradient_m.data(), gt.gradient_m.size());
          double norm = std::sqrt(std::max(0., gradient.dot(cov * gradient)));
          if (gt.objective_value_m <= base.objective_value_m + 1e-9 &&
              norm < metric * .95) {
            x = std::move(trial);
            base = std::move(gt);
            g = gradient;
            metric = norm;
            accepted = true;
            trace << iter + 1 << ',' << base.objective_value_m << ','
                  << base.gradient_norm_m << ',' << metric << ',' << alpha
                  << '\n';
            break;
          }
        }
        if (!accepted) {
          stalled = true;
          break;
        }
      }
      bool accepted =
          metric <= 1e-5 && base.objective_value_m <= initial + 1e-9;
      snapshot(model, x, prefix);
      std::ofstream summary(prefix + "_summary.json");
      summary << std::setprecision(17)
              << "{\"accepted\":" << (accepted ? "true" : "false")
              << ",\"objective\":" << base.objective_value_m
              << ",\"raw_gradient_norm\":" << base.gradient_norm_m
              << ",\"information_gradient_norm\":" << metric
              << ",\"iterations\":" << iter
              << ",\"precision_stalled\":" << (stalled ? "true" : "false")
              << "}\n";
      std::cout << "Final objective " << base.objective_value_m
                << " information gradient " << metric << std::endl;
      return accepted ? 0 : 2;
    }
    bool release = mode == "release";
    if ((mode != "profile" && !release) || (argc != 7 && argc != 8))
      throw std::runtime_error("profile requires parameter and native value");
    std::string target = argv[5];
    double fixed = std::stod(argv[6]);
    auto found = std::find(names.begin(), names.end(), target);
    if (found == names.end())
      throw std::runtime_error("unknown profile parameter");
    int j = int(found - names.begin());
    auto &spec = model.data.parameters[model.free[j]];
    if (!release && !(fixed > spec.lower && fixed < spec.upper))
      throw std::runtime_error("profile value outside interior bounds");
    double fixedx =
        release ? x[j] : std::log((fixed - spec.lower) / (spec.upper - fixed));
    if (release && !(fixed > 0))
      throw std::runtime_error("positive native release scale required");
    std::vector<int> indices;
    std::vector<std::string> nuisance;
    for (int i = 0; i < int(x.size()); ++i)
      if (i != j) {
        indices.push_back(i);
        nuisance.push_back(names[i]);
      }
    Matrix conditional(indices.size(), indices.size());
    for (size_t a = 0; a < indices.size(); ++a)
      for (size_t b = 0; b < indices.size(); ++b)
        conditional(a, b) = cov(indices[a], indices[b]) -
                            cov(indices[a], j) * cov(j, indices[b]) / cov(j, j);
    Eigen::LLT<Matrix> ch(conditional);
    if (ch.info() != Eigen::Success)
      throw std::runtime_error("conditional covariance factorization");
    auto center = x;
    double dx = fixedx - x[j];
    for (int i : indices)
      center[i] += cov(i, j) / cov(j, j) * dx;
    center[j] = fixedx;
    Matrix factor = Matrix::Zero(x.size(), indices.size() + (release ? 1 : 0)),
           lower = ch.matrixL();
    for (size_t a = 0; a < indices.size(); ++a)
      factor.row(indices[a]).head(indices.size()) = lower.row(a);
    if (release) {
      auto native = model.decode(x);
      double slope = (native[model.free[j]] - spec.lower) *
                     (spec.upper - native[model.free[j]]) /
                     (spec.upper - spec.lower);
      factor(j, indices.size()) = fixed / slope;
      nuisance.push_back(target);
    }
    Subspace sub(model, center, factor, nuisance);
    std::vector<double> z(factor.cols(), 0.);
    quadra::ParameterVector pars;
    for (auto &n : nuisance)
      pars.add(quadra::Parameter(n, 0.));
    quadra::LBFGSObjective<Subspace> fun(sub, pars,
                                         quadra::build_fixed_index(pars), {},
                                         quadra::default_laplace_options());
    fun.epsilon = release ? 1e-5 : 1e-4;
    fun.print_every = 50;
    LBFGSpp::LBFGSParam<double> options;
    options.m = 100;
    options.epsilon = fun.epsilon;
    options.epsilon_rel = 0;
    options.max_iterations = release ? 800 : 500;
    options.max_linesearch = 100;
    LBFGSpp::LBFGSSolver<double> solver(options);
    Eigen::VectorXd work = Eigen::VectorXd::Zero(factor.cols());
    double value = 0;
    try {
      solver.minimize(fun, work, value);
    } catch (const quadra::LBFGSConvergedByGradient &) {
    } catch (const std::exception &e) {
      std::cout << "Optimizer stop: " << e.what() << std::endl;
    }
    if (!fun.best_available)
      throw std::runtime_error("no finite profile point");
    auto selected = fun.has_best_converged ? fun.best_converged_x : fun.best_x;
    std::vector<double> zz(selected.data(), selected.data() + selected.size());
    auto fresh = quadra::evaluate_gradient(sub, zz);
    auto point = sub.original(zz);
    snapshot(model, point, prefix);
    auto p = model.decode(point);
    marlin::Likelihood<double> fit(model.data, p);
    bool accepted = fresh.gradient_norm_m <= fun.epsilon;
    if (release) {
      auto raw = quadra::evaluate_gradient(model, point);
      std::ofstream summary(prefix + "_release_summary.json");
      summary << std::setprecision(17)
              << "{\"accepted\":" << (accepted ? "true" : "false")
              << ",\"objective\":" << fit.total
              << ",\"scaled_gradient_norm\":" << fresh.gradient_norm_m
              << ",\"raw_gradient_norm\":" << raw.gradient_norm_m
              << ",\"evaluations\":" << fun.iter << "}\n";
      return accepted ? 0 : 2;
    }
    std::ofstream report(prefix + "_profile.csv");
    report << std::setprecision(17)
           << "parameter,fixed_value,objective,soft_bounds,data_and_other_"
              "penalties,nuisance_gradient_norm,accepted,evaluations\n"
           << target << ',' << fixed << ',' << fit.total << ','
           << fit.components.at("Parm_softbounds") << ','
           << fit.total - fit.components.at("Parm_softbounds") << ','
           << fresh.gradient_norm_m << ',' << accepted << ',' << fun.iter
           << '\n';
    return accepted ? 0 : 2;
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
