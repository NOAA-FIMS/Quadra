#pragma once
#include "core/autodiff/model_gradient.hpp"
#include "core/optimizer.hpp"
#include "ss3_reader.hpp"
#include <iostream>
namespace ss3 {
struct Options {
  bool help = false, convert = false;
  fs::path data, control, parameters, input, output;
  std::string mode = "fit";
  int iterations = 300;
  double tolerance = 1e-4;
};
inline Options options(int argc, char **argv) {
  Options o;
  std::set<std::string> seen;
  std::map<std::string, std::string> v;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    require(seen.insert(a).second, "Duplicate option: " + a);
    if (a == "--help" || a == "-h") {
      o.help = true;
      continue;
    }
    if (a == "--convert-ss3") {
      o.convert = true;
      continue;
    }
    require(std::set<std::string>{"--data", "--control", "--parameters",
                                  "--input", "--output", "--mode",
                                  "--max-iterations", "--gradient-tolerance"}
                .count(a),
            "Unknown option: " + a);
    require(i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0,
            "Missing value: " + a);
    v[a] = argv[++i];
    require(!v[a].empty(), "Empty option: " + a);
  }
  if (o.help)
    return o;
  auto get = [&](const std::string &key) {
    require(v.count(key), "Required option: " + key);
    return v.at(key);
  };
  o.output = get("--output");
  if (o.convert) {
    o.data = get("--data");
    o.control = get("--control");
    if (v.count("--parameters"))
      o.parameters = v["--parameters"];
    for (auto &[key, value] : v)
      require(key == "--data" || key == "--control" || key == "--parameters" ||
                  key == "--output",
              "Option not valid for conversion: " + key);
  } else {
    o.input = get("--input");
    if (v.count("--mode"))
      o.mode = v["--mode"];
    require(o.mode == "evaluate" || o.mode == "gradient" || o.mode == "fit",
            "Unknown mode");
    if (v.count("--max-iterations"))
      o.iterations = integer(number(v["--max-iterations"]));
    if (v.count("--gradient-tolerance"))
      o.tolerance = number(v["--gradient-tolerance"]);
    require(o.iterations > 0 && o.iterations <= 100000 && o.tolerance > 0,
            "Invalid optimizer limits");
    for (auto &[key, value] : v)
      require(key != "--data" && key != "--control" && key != "--parameters",
              "SS3 source options require --convert-ss3");
  }
  return o;
}
template <class Model, class Convert, class Load, class Serialize,
          class Validate, class Finalize>
int native_main(int argc, char **argv, const std::string &name,
                const std::string &schema, Convert convert, Load load,
                Serialize serialize, Validate validate, Finalize finalize) {
  auto o = options(argc, argv);
  if (o.help) {
    std::cout
        << name
        << " standalone SS3 conversion and native evaluation/fitting\n"
           "  --convert-ss3 --data FILE --control FILE [--parameters FILE] "
           "--output FILE\n"
           "  --input FILE --output PREFIX [--mode evaluate|gradient|fit]\n"
           "    [--max-iterations N] [--gradient-tolerance VALUE]\n"
           "Supported model layout only; reports, Python and SS3 are not "
           "required.\n"
           "Without --parameters, conversion uses literal control starts and "
           "zero deviations.\n"
           "Native format: "
        << schema << ". Existing outputs are protected.\n";
    return 0;
  }
  const fs::path sidecar = o.output.string() + ".provenance.json";
  if (o.convert) {
    require(!fs::exists(o.output) && !fs::exists(sidecar),
            "Conversion output already exists");
    std::map<std::string, std::string> source_hashes;
    for (auto p : {o.data, o.control, o.parameters})
      if (!p.empty())
        source_hashes[p.string()] = hash(read(p));
    auto d = convert(o.data, o.control, o.parameters);
    for (auto &[p, h] : source_hashes)
      require(hash(read(p)) == h, "Source changed during conversion: " + p);
    validate(d);
    auto bytes = serialize(d);
    std::ostringstream provenance;
    provenance << "{\"schema\":" << quote(schema)
               << ",\"model\":" << quote(name) << ",\"initialization\":"
               << quote(o.parameters.empty() ? "control_values_zero_deviations"
                                             : "saved_parameters")
               << ",\"native_sha256\":" << quote(hash(bytes))
               << ",\"sources\":{";
    bool first = true;
    for (auto entry : std::vector<std::pair<std::string, fs::path>>{
             {"data", o.data},
             {"control", o.control},
             {"parameters", o.parameters}}) {
      if (entry.second.empty())
        continue;
      if (!first)
        provenance << ',';
      first = false;
      provenance << quote(entry.first)
                 << ":{\"path\":" << quote(fs::absolute(entry.second).string())
                 << ",\"sha256\":"
                 << quote(source_hashes.at(entry.second.string())) << '}';
    }
    provenance << "}}\n";
    write_new(o.output, bytes);
    try {
      write_new(sidecar, provenance.str());
    } catch (...) {
      fs::remove(o.output);
      throw;
    }
    std::cout << "Converted " << name << " to " << o.output << '\n';
    return 0;
  }
  const std::vector<std::string> suffixes = {
      ".result.json", ".parameters.csv", ".coordinates.csv", ".gradient.csv",
      ".provenance.json"};
  for (auto &s : suffixes)
    require(!fs::exists(o.output.string() + s),
            "Output already exists: " + o.output.string() + s);
  const auto bytes = read(o.input);
  auto data = load(o.input.string());
  validate(data);
  Model model(std::move(data));
  auto x = model.initial_vector();
  double objective = model(x), norm = 0;
  bool accepted = true;
  int evaluations = 0;
  std::vector<double> gradient;
  if (o.mode == "fit") {
    auto params = model.initial_parameters();
    auto fit =
        quadra::optimize_lbfgs(model, params, quadra::default_laplace_options(),
                               o.iterations, o.tolerance);
    x = fit.par;
    evaluations = fit.iterations;
    auto fresh = quadra::evaluate_gradient(model, x);
    objective = fresh.objective_value_m;
    norm = fresh.gradient_norm_m;
    gradient = fresh.gradient_m;
    accepted = fit.converged && std::isfinite(objective) &&
               std::isfinite(norm) && norm <= o.tolerance;
  } else if (o.mode == "gradient") {
    auto fresh = quadra::evaluate_gradient(model, x);
    objective = fresh.objective_value_m;
    norm = fresh.gradient_norm_m;
    gradient = fresh.gradient_m;
    require(std::isfinite(norm) &&
                std::all_of(gradient.begin(), gradient.end(),
                            [](double v) { return std::isfinite(v); }),
            "Nonfinite gradient");
  }
  require(std::isfinite(objective), "Nonfinite objective");
  std::ostringstream result;
  result << std::setprecision(17) << "{\"model\":" << quote(name)
         << ",\"mode\":" << quote(o.mode)
         << ",\"accepted\":" << (accepted ? "true" : "false")
         << ",\"objective\":" << objective << ",\"gradient_norm\":"
         << (o.mode == "evaluate" || !std::isfinite(norm) ? "null" : [&](){std::ostringstream n;n<<std::setprecision(17)<<norm;return n.str();}())
         << ",\"evaluations\":" << evaluations
         << ",\"independent_parameters\":" << x.size() << "}\n";
  write_new(o.output.string() + ".result.json", result.str());
  write_new(sidecar, "{\"model\":" + quote(name) + ",\"input_sha256\":" +
                         quote(hash(bytes)) + ",\"input_path\":" +
                         quote(fs::absolute(o.input).string()) + "}\n");
  if (accepted) {
    auto p = model.decode(x);
    finalize(model, p);
    auto names = model.parameter_names_impl();
    std::ostringstream native, coordinates, g;
    native << std::setprecision(17) << "parameter,value\n";
    coordinates << std::setprecision(17) << "parameter,coordinate\n";
    g << std::setprecision(17) << "parameter,gradient\n";
    for (size_t i = 0; i < p.size(); ++i)
      native << model.data.parameters[i].name << ',' << p[i] << '\n';
    for (size_t i = 0; i < x.size(); ++i) {
      coordinates << names[i] << ',' << x[i] << '\n';
      if (!gradient.empty())
        g << names[i] << ',' << gradient[i] << '\n';
    }
    write_new(o.output.string() + ".parameters.csv", native.str());
    write_new(o.output.string() + ".coordinates.csv", coordinates.str());
    if (!gradient.empty())
      write_new(o.output.string() + ".gradient.csv", g.str());
  }
  std::cout << std::setprecision(17) << name << " " << o.mode
            << " objective=" << objective << " accepted=" << accepted << '\n';
  return accepted ? 0 : 2;
}
} // namespace ss3
