#pragma once
// Optional repository example. Reuse the assessment itself, including its
// bounded coordinates, recruitment constraint and cached biological kernels.
#include "swordfish/model.hpp"
#include "swordfish/native_json.hpp"
#include "swordfish/report.hpp"
#include "uncertainty.hpp"
#include <memory>

namespace quadra_swordfish {
inline const swordfish::SwordfishModel &load(const std::vector<double> &bytes) {
  // compile_model transports numeric data. Here it carries the exact UTF-8 JSON
  // bytes, so input changes never require recompilation or stale file caches.
  // Each calling thread owns its immutable assessment and exact input cache.
  thread_local std::vector<double> previous;
  thread_local std::unique_ptr<swordfish::SwordfishModel> model;
  if (!model || bytes != previous) {
    std::string text;
    text.reserve(bytes.size());
    for (double value : bytes) {
      if (value < 0 || value > 255 || value != std::floor(value))
        throw std::invalid_argument("Swordfish data must contain UTF-8 bytes");
      text.push_back(static_cast<char>(static_cast<unsigned char>(value)));
    }
    auto input = swordfish::native_from_json(swordfish::parse_json(text));
    auto values = swordfish::initial_values<double>(input.first);
    auto replacement = std::make_unique<swordfish::SwordfishModel>(
        std::move(input.first), std::move(values), std::move(input.second));
    previous = bytes;
    model = std::move(replacement);
  }
  return *model;
}
inline thread_local std::string error;
} // namespace quadra_swordfish

struct QuadraJuliaModel {
  const swordfish::SwordfishModel &model;
  explicit QuadraJuliaModel(const std::vector<double> &data)
      : model(quadra_swordfish::load(data)) {}
  template <class T> T evaluate(const std::vector<T> &p) const {
    return model(p);
  }
};

// Example-local exports; these are not additions to the Quadra public ABI.
#if defined(_WIN32)
#define QSF_EXPORT extern "C" __declspec(dllexport)
#else
#define QSF_EXPORT extern "C" __attribute__((visibility("default")))
#endif
QSF_EXPORT const char *qsf_error() noexcept {
  return quadra_swordfish::error.c_str();
}
QSF_EXPORT const char *qsf_names(const double *data, int size) noexcept {
  try {
    const auto &model = quadra_swordfish::load({data, data + size});
    thread_local std::string names;
    names.clear();
    for (const auto &parameter : model.free) {
      if (!names.empty())
        names += '\n';
      names += parameter.name;
    }
    return names.c_str();
  } catch (const std::exception &e) {
    quadra_swordfish::error = e.what();
    return nullptr;
  } catch (...) {
    quadra_swordfish::error = "Unknown C++ exception in swordfish names";
    return nullptr;
  }
}
QSF_EXPORT int qsf_initial(const double *data, int size, double *out,
                           int capacity) noexcept {
  try {
    const auto &model = quadra_swordfish::load({data, data + size});
    const auto x = model.initial_vector();
    if (capacity != 0) {
      if (capacity != static_cast<int>(x.size()))
        throw std::invalid_argument("Swordfish parameter count mismatch");
      std::copy(x.begin(), x.end(), out);
    }
    return static_cast<int>(x.size());
  } catch (const std::exception &e) {
    quadra_swordfish::error = e.what();
    return -1;
  } catch (...) {
    quadra_swordfish::error =
        "Unknown C++ exception in swordfish initialization";
    return -1;
  }
}
QSF_EXPORT int qsf_report(const double *data, int size, const double *p,
                          int count, const char *directory) noexcept {
  try {
    const auto &model = quadra_swordfish::load({data, data + size});
    const std::vector<double> x(p, p + count);
    auto native = model.decode(x);
    const auto likelihood = model.likelihood(x);
    for (const auto &row : likelihood.indices)
      native.first.at("LnQ_fleet_" + std::to_string(row.fleet)) = row.log_q;
    swordfish::write_fitted_outputs(model.data, native.first, native.second,
                                    directory);
    swordfish::Json metadata;
    metadata["target"] = "joint penalized likelihood; no Laplace integration";
    metadata["parameters"] = native.first;
    metadata["recruitment_deviations"] = swordfish::Json::array();
    for (const auto &item : native.second)
      metadata["recruitment_deviations"].push_back(
          {{"year", item.first}, {"value", item.second}});
    metadata["coordinates"] = swordfish::Json::array();
    for (size_t i = 0; i < model.free.size(); ++i)
      metadata["coordinates"].push_back({{"name", model.free[i].name},
                                         {"value", x[i]},
                                         {"lower", model.free[i].lo},
                                         {"upper", model.free[i].hi},
                                         {"year", model.free[i].year}});
    std::ofstream file(std::filesystem::path(directory) / "assessment.json");
    file << metadata.dump(2) << '\n';
    file.flush();
    if (!file)
      throw std::runtime_error("Cannot write assessment metadata");
    return 0;
  } catch (const std::exception &e) {
    quadra_swordfish::error = e.what();
    return -1;
  } catch (...) {
    quadra_swordfish::error = "Unknown C++ exception in swordfish reporting";
    return -1;
  }
}
QSF_EXPORT int qsf_uncertainty(const double *data, int size, const double *p,
                               int count, double tolerance,
                               const char *directory) noexcept {
  try {
    auto model = quadra_swordfish::load({data, data + size});
    const std::vector<double> x(p, p + count);
    if (!(tolerance > 0) || !std::isfinite(tolerance))
      throw std::invalid_argument("Invalid uncertainty convergence tolerance");
    const auto checked = quadra::evaluate_gradient(model, x);
    double norm = 0.;
    for (double g : checked.gradient_m) {
      if (!std::isfinite(g))
        throw std::runtime_error("Nonfinite uncertainty gradient");
      norm = std::max(norm, std::abs(g));
    }
    if (!std::isfinite(checked.objective_value_m) || norm > tolerance)
      throw std::runtime_error("Uncertainty requires a converged joint fit");
    quadra_swordfish::write_historical_uncertainty(model, x, directory,
                                                   std::cout);
    return 0;
  } catch (const std::exception &e) {
    quadra_swordfish::error = e.what();
    return -1;
  } catch (...) {
    quadra_swordfish::error = "Unknown C++ exception in swordfish uncertainty";
    return -1;
  }
}
#undef QSF_EXPORT
