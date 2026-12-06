//
// Copyright (c) 2026 INRIA
//

// Times the code-generation settings of the generated functions on a given robot and machine,
// and prints the settings to use.
//
// The settings that are always best (local convention, symmetric articulated inertias, ...)
// are already the defaults of the CodeGen classes. What depends on the robot and the CPU is
// measured here:
// - hoisted trigonometry (setHoistTrigonometry), for every function;
// - limb lanes (setLimbLanes), for RNEA, ABA and CRBA, when evaluating one sample at a time;
// - for a batch of samples, the batched function (setBuildBatch) against one call per sample.
//
// For each function, one library is generated and compiled with all the variants, and each
// variant is checked against the plain generated function, then timed. A variant is
// recommended only if it is faster than the plain function by more than --threshold.
//
// Run `pinocchio-benchmark-timings-cg-settings --help` for the options. The generated
// libraries are written to --workdir.

#include "pinocchio/codegen/cppadcg.hpp"
#include "pinocchio/codegen/cppadcg-algo.hpp"

#include "pinocchio/algorithm/joint-configuration.hpp"
#include "pinocchio/multibody.hpp"
#include "pinocchio/parsers/urdf.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#ifdef __linux__
  #include <sched.h>
#endif

namespace
{
  using pinocchio::CodeGenBase;
  typedef pinocchio::Model Model;

  enum Variant
  {
    PLAIN = 0,
    HOISTED = 1,
    LANES = 2,
    N_VARIANTS = 3
  };

  const char * variantName(const int variant)
  {
    static const char * names[] = {"plain", "hoisted trigonometry", "limb lanes"};
    return names[variant];
  }

  struct Settings
  {
    std::string model_path = PINOCCHIO_MODEL_DIR + std::string("/simple_humanoid.urdf");
    bool free_flyer = true;
    std::vector<std::string> algorithms = {"rnea", "aba", "crba", "minv"};
    int batch = 1;
    std::string compiler;
    std::string flags = "-O3 -march=native";
    bool round_constants = true;
    int cpu = -1;
    int rounds = 21;
    double round_ms = 2.;
    double threshold = 0.03;
    double tolerance = 1e-10;
    bool sequence = false;
    std::string workdir = "cg-settings";
  };

  void printUsage()
  {
    std::cout
      << "Usage: pinocchio-benchmark-timings-cg-settings [options]\n"
         "\n"
         "Times the code-generation settings of the generated functions on this robot and\n"
         "machine, and prints the settings to use.\n"
         "\n"
         "Options:\n"
         "  --model <urdf>          Robot model (default: simple_humanoid.urdf)\n"
         "  --no-ff                 No free-flyer root joint (fixed base)\n"
         "  --algorithms <list>     Comma-separated, among rnea, aba, crba, minv,\n"
         "                          rnea-derivatives, aba-derivatives\n"
         "                          (default: rnea,aba,crba,minv)\n"
         "  --batch <n>             Number of samples evaluated together (default: 1)\n"
         "  --compiler <path>       C compiler of the generated code (default: /usr/bin/clang\n"
         "                          if it exists, /usr/bin/gcc otherwise)\n"
         "  --flags <flags>         Compile options (default: \"-O3 -march=native\")\n"
         "  --no-round              Do not apply roundModelConstants to the model\n"
         "  --cpu <n>               Pin the timings to this CPU (recommended: a performance\n"
         "                          core with nothing else running on it)\n"
         "  --rounds <n>            Timing rounds per variant, interleaved (default: 21)\n"
         "  --round-ms <ms>         Approximate duration of one round (default: 2)\n"
         "  --threshold <f>         Minimal relative gain to recommend a variant (default: 0.03)\n"
         "  --tolerance <f>         Maximal relative difference of a variant from the plain\n"
         "                          function (default: 1e-10)\n"
         "  --sequence              Also time the functions called one after the other, as in a\n"
         "                          control loop, and choose the variants for that sequence\n"
         "                          (with --batch 1)\n"
         "  --workdir <dir>         Directory of the generated libraries (default: cg-settings)\n"
         "  --help                  This message\n";
  }

  std::vector<std::string> splitList(const std::string & list)
  {
    std::vector<std::string> items;
    std::stringstream stream(list);
    for (std::string item; std::getline(stream, item, ',');)
      if (!item.empty())
        items.push_back(item);
    return items;
  }

  bool parseArguments(int argc, char ** argv, Settings & settings)
  {
    for (int i = 1; i < argc; ++i)
    {
      const std::string arg = argv[i];
      const auto value = [&]() -> std::string {
        if (i + 1 >= argc)
          throw std::invalid_argument("missing value after " + arg);
        return argv[++i];
      };
      if (arg == "--help" || arg == "-h")
      {
        printUsage();
        return false;
      }
      else if (arg == "--model")
        settings.model_path = value();
      else if (arg == "--no-ff")
        settings.free_flyer = false;
      else if (arg == "--algorithms")
        settings.algorithms = splitList(value());
      else if (arg == "--batch")
        settings.batch = std::stoi(value());
      else if (arg == "--compiler")
        settings.compiler = value();
      else if (arg == "--flags")
        settings.flags = value();
      else if (arg == "--no-round")
        settings.round_constants = false;
      else if (arg == "--cpu")
        settings.cpu = std::stoi(value());
      else if (arg == "--rounds")
        settings.rounds = std::stoi(value());
      else if (arg == "--round-ms")
        settings.round_ms = std::stod(value());
      else if (arg == "--threshold")
        settings.threshold = std::stod(value());
      else if (arg == "--tolerance")
        settings.tolerance = std::stod(value());
      else if (arg == "--sequence")
        settings.sequence = true;
      else if (arg == "--workdir")
        settings.workdir = value();
      else
        throw std::invalid_argument("unknown option " + arg + " (see --help)");
    }
    if (settings.batch < 1)
      throw std::invalid_argument("--batch must be at least 1");
    if (settings.rounds < 1)
      throw std::invalid_argument("--rounds must be at least 1");
    if (settings.compiler.empty())
      settings.compiler =
        std::filesystem::exists("/usr/bin/clang") ? "/usr/bin/clang" : "/usr/bin/gcc";
    return true;
  }

  double nowNs()
  {
    return std::chrono::duration<double, std::nano>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
  }

  double median(std::vector<double> values)
  {
    std::sort(values.begin(), values.end());
    return values[values.size() / 2];
  }

  std::string cpuName()
  {
    std::ifstream cpuinfo("/proc/cpuinfo");
    for (std::string line; std::getline(cpuinfo, line);)
      if (line.rfind("model name", 0) == 0)
        return line.substr(line.find(':') + 2);
    return "unknown CPU";
  }

  void pinToCpu(const int cpu)
  {
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(cpu, &set);
    if (sched_setaffinity(0, sizeof(set), &set) != 0)
      std::cerr << "warning: could not pin the process to CPU " << cpu << "\n";
#else
    PINOCCHIO_UNUSED_VARIABLE(cpu);
    std::cerr << "warning: --cpu is only supported on Linux\n";
#endif
  }

  /// \brief Gives access to each variant of the generated function.
  template<typename CodeGen>
  struct Probe : CodeGen
  {
    typedef CodeGenBase<double> Base;

    Probe(const Model & model, const std::string & function_name, const std::string & library)
    : CodeGen(model, function_name, library)
    {
      this->build_jacobian = false;
    }

    bool has(const int variant) const
    {
      switch (variant)
      {
      case PLAIN:
        return true;
      case HOISTED:
        return this->forward_zero_hoisted_fun != nullptr;
      case LANES:
        return this->forward_zero_lanes_fun != nullptr;
      default:
        return false;
      }
    }

    void call(const int variant, const double * x, double * y)
    {
      switch (variant)
      {
      case HOISTED:
        this->forward_zero_hoisted_fun(x, y);
        return;
      case LANES:
        this->forward_zero_lanes_fun(x, y);
        return;
      default:
        if (this->forward_zero_fun)
        {
          const double * inputs[1] = {x};
          double * outputs[1] = {y};
          this->forward_zero_fun(inputs, outputs, ::LangCAtomicFun{});
        }
        else
          this->generatedFun_ptr->ForwardZero(
            CppAD::cg::ArrayView<const double>(x, (size_t)this->getInputDimension()),
            CppAD::cg::ArrayView<double>(y, (size_t)this->getOutputDimension()));
      }
    }
  };

  /// \brief One generated function and the variants available in its library.
  struct Function
  {
    std::string algorithm;
    std::string class_name;
    bool supports_lanes = false;
    std::unique_ptr<CodeGenBase<double>> codegen;
    std::function<bool(int)> has;
    std::function<void(int, const double *, double *)> call;
    std::vector<Eigen::VectorXd> inputs;
    Eigen::MatrixXd batch_inputs, batch_outputs;
    Eigen::VectorXd output;
    double generation_s = 0.;

    // results
    bool valid[N_VARIANTS] = {false, false, false};
    double error[N_VARIANTS] = {0., 0., 0.};
    double time_ns[N_VARIANTS] = {0., 0., 0.};
    bool batch_valid = false;
    double batch_error = 0.;
    double batch_ns = 0.;
    double batch_single_ns = 0.;
    int best_single = PLAIN;
    int chosen = PLAIN;
    bool use_batch = false;
  };

  template<typename CodeGen>
  void makeProbe(Function & function, const Model & model, const bool supports_lanes)
  {
    Probe<CodeGen> * probe =
      new Probe<CodeGen>(model, function.algorithm, "cg_settings_" + function.algorithm);
    function.codegen.reset(probe);
    function.has = [probe](const int variant) { return probe->has(variant); };
    function.call = [probe](const int variant, const double * x, double * y) {
      probe->call(variant, x, y);
    };
    function.supports_lanes = supports_lanes;
  }

  std::unique_ptr<Function> makeFunction(const std::string & algorithm, const Model & model)
  {
    std::unique_ptr<Function> function(new Function);
    function->algorithm = algorithm;
    std::string name = algorithm;
    std::replace(name.begin(), name.end(), '-', '_');
    function->algorithm = name;
    if (algorithm == "rnea")
    {
      function->class_name = "CodeGenRNEA";
      makeProbe<pinocchio::CodeGenRNEA<double>>(*function, model, true);
    }
    else if (algorithm == "aba")
    {
      function->class_name = "CodeGenABA";
      makeProbe<pinocchio::CodeGenABA<double>>(*function, model, true);
    }
    else if (algorithm == "crba")
    {
      function->class_name = "CodeGenCRBA";
      makeProbe<pinocchio::CodeGenCRBA<double>>(*function, model, true);
    }
    else if (algorithm == "minv")
    {
      function->class_name = "CodeGenMinv";
      makeProbe<pinocchio::CodeGenMinv<double>>(*function, model, false);
    }
    else if (algorithm == "rnea-derivatives")
    {
      function->class_name = "CodeGenRNEADerivatives";
      makeProbe<pinocchio::CodeGenRNEADerivatives<double>>(*function, model, false);
    }
    else if (algorithm == "aba-derivatives")
    {
      function->class_name = "CodeGenABADerivatives";
      makeProbe<pinocchio::CodeGenABADerivatives<double>>(*function, model, false);
    }
    else
      throw std::invalid_argument("unknown algorithm " + algorithm + " (see --help)");
    return function;
  }

  /// \brief Random inputs: a configuration within bounded limits, then random vectors.
  std::vector<Eigen::VectorXd>
  randomInputs(const Model & model, const Eigen::Index dimension, const int count)
  {
    Model bounded = model;
    for (pinocchio::JointIndex j = 1; j < (pinocchio::JointIndex)model.njoints; ++j)
    {
      const auto & joint = model.joints[j];
      bounded.lowerPositionLimit.segment(joint.idx_q(), joint.nq()).fill(-2.);
      bounded.upperPositionLimit.segment(joint.idx_q(), joint.nq()).fill(2.);
      if (joint.shortname() == "JointModelFreeFlyer")
      {
        bounded.lowerPositionLimit.segment(joint.idx_q(), 3).fill(-1.);
        bounded.upperPositionLimit.segment(joint.idx_q(), 3).fill(1.);
      }
    }
    std::vector<Eigen::VectorXd> inputs(count);
    for (Eigen::VectorXd & x : inputs)
    {
      x.resize(dimension);
      x.head(model.nq) = pinocchio::randomConfiguration(bounded);
      x.tail(dimension - model.nq).setRandom();
    }
    return inputs;
  }

  /// \brief Number of calls of a round lasting about round_ms.
  int callsPerRound(const std::function<void(int)> & run, const double round_ms)
  {
    for (int c = 0; c < 8; ++c)
      run(c);
    const int probe_calls = 32;
    const double t0 = nowNs();
    for (int c = 0; c < probe_calls; ++c)
      run(c);
    const double per_call = std::max((nowNs() - t0) / probe_calls, 1.);
    return std::max(10, static_cast<int>(round_ms * 1e6 / per_call));
  }

  /// \brief Median time per call of each candidate, with interleaved rounds.
  std::vector<double> timeCandidates(
    const std::vector<std::function<void(int)>> & candidates,
    const int rounds,
    const double round_ms)
  {
    std::vector<int> calls(candidates.size());
    for (std::size_t k = 0; k < candidates.size(); ++k)
      calls[k] = callsPerRound(candidates[k], round_ms);
    // one untimed round of each candidate, to load its code and data in the caches
    for (std::size_t k = 0; k < candidates.size(); ++k)
      for (int c = 0; c < calls[k]; ++c)
        candidates[k](c);
    std::vector<std::vector<double>> times(candidates.size(), std::vector<double>(rounds));
    for (int r = 0; r < rounds; ++r)
      for (std::size_t k0 = 0; k0 < candidates.size(); ++k0)
      {
        const std::size_t k = (k0 + r) % candidates.size();
        const double t0 = nowNs();
        for (int c = 0; c < calls[k]; ++c)
          candidates[k](c);
        times[k][r] = (nowNs() - t0) / calls[k];
      }
    std::vector<double> medians;
    for (const auto & t : times)
      medians.push_back(median(t));
    return medians;
  }

  void generate(Function & function, const Settings & settings)
  {
    CodeGenBase<double> & codegen = *function.codegen;
    codegen.setHoistTrigonometry(true);
    if (function.supports_lanes)
      codegen.setLimbLanes(true);
    if (settings.batch > 1)
      codegen.setBuildBatch(true);
    const double t0 = nowNs();
    codegen.initLib();
    codegen.compileLib(settings.compiler, settings.flags);
    codegen.loadLib(false);
    function.generation_s = (nowNs() - t0) * 1e-9;
  }

  /// \brief Checks every variant against the plain function.
  void check(Function & function, const Settings & settings)
  {
    const Eigen::Index ny = function.codegen->getOutputDimension();
    Eigen::VectorXd reference(ny), y(ny);
    for (int variant = 0; variant < N_VARIANTS; ++variant)
    {
      if (!function.has(variant))
        continue;
      double error = 0.;
      bool finite = true;
      for (const Eigen::VectorXd & x : function.inputs)
      {
        function.call(PLAIN, x.data(), reference.data());
        function.call(variant, x.data(), y.data());
        finite = finite && reference.allFinite() && y.allFinite();
        for (Eigen::Index i = 0; i < ny; ++i)
          error = std::max(error, std::abs(y[i] - reference[i]) / (1. + std::abs(reference[i])));
      }
      function.error[variant] = finite ? error : std::numeric_limits<double>::infinity();
      function.valid[variant] = finite && error <= settings.tolerance;
    }

    if (settings.batch > 1 && function.codegen->getBatchWidth() > 0)
    {
      function.codegen->evalFunctionBatch(function.batch_inputs, function.batch_outputs);
      double error = 0.;
      for (Eigen::Index s = 0; s < function.batch_inputs.cols(); ++s)
      {
        function.call(PLAIN, function.batch_inputs.col(s).data(), reference.data());
        for (Eigen::Index i = 0; i < ny; ++i)
          error = std::max(
            error,
            std::abs(function.batch_outputs(i, s) - reference[i]) / (1. + std::abs(reference[i])));
      }
      const bool finite = std::isfinite(error) && function.batch_outputs.allFinite();
      function.batch_error = finite ? error : std::numeric_limits<double>::infinity();
      function.batch_valid = finite && error <= settings.tolerance;
    }
  }

  void timeFunction(Function & function, const Settings & settings)
  {
    const int n_inputs = static_cast<int>(function.inputs.size());
    std::vector<int> variants;
    std::vector<std::function<void(int)>> candidates;
    for (int variant = 0; variant < N_VARIANTS; ++variant)
      if (function.valid[variant])
      {
        variants.push_back(variant);
        candidates.push_back([&function, variant, n_inputs](const int c) {
          function.call(variant, function.inputs[c % n_inputs].data(), function.output.data());
        });
      }
    const std::vector<double> times =
      timeCandidates(candidates, settings.rounds, settings.round_ms);
    for (std::size_t k = 0; k < variants.size(); ++k)
      function.time_ns[variants[k]] = times[k];

    function.best_single = PLAIN;
    for (const int variant : variants)
      if (
        function.time_ns[variant] < function.time_ns[function.best_single]
        && function.time_ns[variant] < (1. - settings.threshold) * function.time_ns[PLAIN])
        function.best_single = variant;
    function.chosen = function.best_single;

    if (settings.batch > 1 && function.batch_valid)
    {
      // the batched function, including the packing of evalFunctionBatch, against one call of
      // the best single-sample variant per sample, per sample
      const int best = function.best_single;
      const int batch = settings.batch;
      CodeGenBase<double> & codegen = *function.codegen;
      std::vector<std::function<void(int)>> batch_candidates = {
        [&function, &codegen](int) {
          codegen.evalFunctionBatch(function.batch_inputs, function.batch_outputs);
        },
        [&function, best, batch](int) {
          for (int s = 0; s < batch; ++s)
            function.call(
              best, function.batch_inputs.col(s).data(), function.batch_outputs.col(s).data());
        }};
      const std::vector<double> batch_times =
        timeCandidates(batch_candidates, settings.rounds, settings.round_ms);
      function.batch_ns = batch_times[0] / batch;
      function.batch_single_ns = batch_times[1] / batch;
      // the batched function is the default for batches: one call per sample must be faster
      // by more than the threshold to replace it
      function.use_batch =
        !(function.batch_single_ns < (1. - settings.threshold) * function.batch_ns);
    }
  }

  /// \brief Chooses the variant of each function for the functions called one after the
  ///        other (coordinate descent from the best variant of each function alone).
  void
  chooseForSequence(std::vector<std::unique_ptr<Function>> & functions, const Settings & settings)
  {
    const auto sequence = [&functions](const std::vector<int> & choice) {
      return [&functions, choice](const int c) {
        for (std::size_t f = 0; f < functions.size(); ++f)
        {
          Function & function = *functions[f];
          function.call(
            choice[f], function.inputs[c % function.inputs.size()].data(), function.output.data());
        }
      };
    };
    std::vector<int> choice;
    for (const auto & function : functions)
      choice.push_back(function->best_single);
    std::vector<int> plain(functions.size(), PLAIN);

    std::cout << "\nSequence (" << functions.size()
              << " functions called one after the other, ns per sequence):\n";
    std::vector<double> times =
      timeCandidates({sequence(plain), sequence(choice)}, settings.rounds, settings.round_ms);
    std::printf("  all plain                        %10.1f\n", times[0]);
    std::printf("  best variant of each, alone      %10.1f\n", times[1]);
    double current = times[1];
    for (std::size_t f = 0; f < functions.size(); ++f)
      for (int variant = 0; variant < N_VARIANTS; ++variant)
      {
        if (variant == choice[f] || !functions[f]->valid[variant])
          continue;
        std::vector<int> candidate = choice;
        candidate[f] = variant;
        times = timeCandidates(
          {sequence(choice), sequence(candidate)}, settings.rounds, settings.round_ms);
        std::printf(
          "  %-14s %-20s %10.1f (current %.1f)\n", functions[f]->algorithm.c_str(),
          variantName(variant), times[1], times[0]);
        // a change away from the plain function must gain more than the threshold
        const double gain = variant == PLAIN ? 0. : settings.threshold;
        if (times[1] < (1. - gain) * times[0])
        {
          choice[f] = variant;
          current = times[1];
        }
        else
          current = times[0];
      }
    std::printf("  chosen                           %10.1f\n", current);
    for (std::size_t f = 0; f < functions.size(); ++f)
      functions[f]->chosen = choice[f];
  }

  void printRecommendation(
    const std::vector<std::unique_ptr<Function>> & functions,
    const Settings & settings,
    const std::string & model_name)
  {
    std::cout << "\nRecommended settings for " << model_name << " on " << cpuName() << ", "
              << settings.compiler << " " << settings.flags << ", batch of " << settings.batch
              << (settings.batch > 1 ? " samples" : " sample") << ":\n\n";
    if (settings.round_constants)
      std::cout << "  const pinocchio::Model cg_model = pinocchio::roundModelConstants(model);\n";
    const std::string model_variable = settings.round_constants ? "cg_model" : "model";
    for (const auto & function : functions)
    {
      const std::string var = function->algorithm + "_cg";
      std::cout << "  pinocchio::" << function->class_name << "<double> " << var << "("
                << model_variable << ");\n";
      if (function->use_batch)
        std::cout << "  " << var << ".setBuildBatch(true); // then call evalFunctionBatch\n";
      if (!function->use_batch || settings.batch == 1)
      {
        const std::string comment =
          settings.batch > 1 ? " // then call evalFunction on each sample" : "";
        if (function->chosen == HOISTED)
          std::cout << "  " << var << ".setHoistTrigonometry(true);" << comment << "\n";
        else if (function->chosen == LANES)
          std::cout << "  " << var << ".setLimbLanes(true);" << comment << "\n";
        else if (settings.batch > 1)
          std::cout << " " << comment << "\n";
      }
      std::cout << "  " << var << ".initLib();\n";
      std::cout << "  " << var << ".loadLib(true, \"" << settings.compiler << "\", \""
                << settings.flags << "\");\n";
    }
    std::cout << "\nThese settings are only valid for this model, CPU and compiler. "
                 "Run this benchmark again when one of them changes.\n";
  }
} // namespace

int main(int argc, char ** argv)
{
  Settings settings;
  try
  {
    if (!parseArguments(argc, argv, settings))
      return 0;
  }
  catch (const std::exception & e)
  {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }

  Model model;
  if (settings.free_flyer)
    pinocchio::urdf::buildModel(settings.model_path, pinocchio::JointModelFreeFlyer(), model);
  else
    pinocchio::urdf::buildModel(settings.model_path, model);
  const std::string model_name = model.name;
  // the library names include the model name
  std::replace_if(
    model.name.begin(), model.name.end(), [](char c) { return !std::isalnum(c); }, '_');
  const Model cg_model = settings.round_constants ? pinocchio::roundModelConstants(model) : model;

  std::cout << "Model " << model_name << ": nq " << model.nq << ", nv " << model.nv << "\n"
            << "CPU " << cpuName() << "\n"
            << "Compiler " << settings.compiler << " " << settings.flags << "\n"
            << "Batch " << settings.batch << "\n";
  if (settings.cpu < 0)
    std::cout << "Timings are not pinned to a CPU: use --cpu for stable results.\n";

  std::filesystem::create_directories(settings.workdir);
  std::filesystem::current_path(settings.workdir);

  std::vector<std::unique_ptr<Function>> functions;
  try
  {
    for (const std::string & algorithm : settings.algorithms)
      functions.push_back(makeFunction(algorithm, cg_model));
  }
  catch (const std::exception & e)
  {
    std::cerr << "error: " << e.what() << "\n";
    return 1;
  }

  std::srand(0);
  for (auto & function : functions)
  {
    std::cout << "\nGenerating and compiling " << function->algorithm << "..." << std::flush;
    generate(*function, settings);
    std::printf(" %.1f s\n", function->generation_s);
    if (function->supports_lanes)
    {
      const std::string & lanes = function->codegen->getLimbLanesDescription();
      std::string indented = lanes.empty() ? "none for this model" : lanes;
      for (std::size_t pos = indented.find('\n');
           pos != std::string::npos && pos + 1 < indented.size();
           pos = indented.find('\n', pos + 1))
        indented.insert(pos + 1, "    ");
      while (!indented.empty() && indented.back() == '\n')
        indented.pop_back();
      std::cout << "  limb lanes:\n    " << indented << "\n";
    }
    const Eigen::Index nx = function->codegen->getInputDimension();
    function->inputs = randomInputs(model, nx, 64);
    function->output.resize(function->codegen->getOutputDimension());
    if (settings.batch > 1)
    {
      const std::vector<Eigen::VectorXd> samples = randomInputs(model, nx, settings.batch);
      function->batch_inputs.resize(nx, settings.batch);
      for (int s = 0; s < settings.batch; ++s)
        function->batch_inputs.col(s) = samples[s];
      function->batch_outputs.resize(function->codegen->getOutputDimension(), settings.batch);
    }
    check(*function, settings);
  }

  if (settings.cpu >= 0)
    pinToCpu(settings.cpu);
  // keep the CPU busy for a while, so that it reaches its full frequency before the timings
  {
    const double t0 = nowNs();
    volatile double sink = 0.;
    while (nowNs() - t0 < 300e6)
      for (int i = 0; i < 1000; ++i)
        sink = sink + 1e-9 * i;
  }

  std::cout << "\nTimings (ns per sample, median of " << settings.rounds
            << " interleaved rounds; error: maximal relative difference from plain):\n";
  for (auto & function : functions)
  {
    timeFunction(*function, settings);
    std::cout << "\n  " << function->algorithm << "\n";
    for (int variant = 0; variant < N_VARIANTS; ++variant)
    {
      if (variant == LANES && !function->supports_lanes)
        continue;
      if (!function->has(variant))
      {
        std::printf(
          "    %-22s not available%s\n", variantName(variant),
          variant == LANES ? " (no limb group for this model)" : "");
        continue;
      }
      if (!function->valid[variant])
      {
        std::printf(
          "    %-22s rejected, error %.1e above the tolerance\n", variantName(variant),
          function->error[variant]);
        continue;
      }
      std::printf(
        "    %-22s %10.1f  %+6.1f%%  error %.1e%s\n", variantName(variant),
        function->time_ns[variant],
        100. * (function->time_ns[variant] / function->time_ns[PLAIN] - 1.),
        function->error[variant],
        variant != function->best_single ? ""
        : settings.batch > 1             ? "  <- best for one sample"
                                         : "  <- best");
    }
    if (settings.batch > 1)
    {
      if (function->codegen->getBatchWidth() == 0)
        std::printf("    %-22s not available\n", "batched");
      else if (!function->batch_valid)
        std::printf(
          "    %-22s rejected, error %.1e above the tolerance\n", "batched", function->batch_error);
      else
      {
        std::printf(
          "    %-22s %10.1f  (one call per sample, %s)\n", "batch of single calls",
          function->batch_single_ns, variantName(function->best_single));
        std::printf(
          "    %-22s %10.1f  (%ld samples per SIMD call)  error %.1e%s\n", "batched",
          function->batch_ns, (long)function->codegen->getBatchWidth(), function->batch_error,
          function->use_batch ? "  <- best" : "");
      }
    }
  }

  if (settings.sequence && settings.batch == 1 && functions.size() > 1)
    chooseForSequence(functions, settings);

  printRecommendation(functions, settings, model_name);
  return 0;
}
