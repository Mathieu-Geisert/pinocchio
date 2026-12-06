//
// Copyright (c) 2026 INRIA
//

#include "pinocchio/codegen/cppadcg.hpp"
#include "pinocchio/codegen/cppadcg-algo.hpp"

#include "pinocchio/multibody.hpp"
#include "pinocchio/multibody/sample-models.hpp"
#include "pinocchio/algorithm/joint-configuration.hpp"
#include "pinocchio/algorithm/rnea.hpp"

#include <boost/test/unit_test.hpp>
#include <boost/utility/binary.hpp>

#include <fstream>

using namespace pinocchio;

namespace
{
  // Forward-only code generators exposing their output and the evaluation path in use: the
  // Jacobian is not tested here and would dominate the compile time.
  template<typename CodeGen>
  struct ForwardOnly : CodeGen
  {
    ForwardOnly(
      const Model & model,
      const std::string & function_name,
      const std::string & library_name,
      const bool hoist)
    : CodeGen(model, function_name, library_name)
    {
      this->build_jacobian = false;
      this->setHoistTrigonometry(hoist);
    }
    bool usesHoistedFunction() const
    {
      return this->forward_zero_hoisted_fun != nullptr;
    }
    // evaluates the input x through the generic model interface of CppADCodeGen
    typename CodeGen::VectorXs evalGeneric(const typename CodeGen::VectorXs & x)
    {
      typename CodeGen::VectorXs out(this->getOutputDimension());
      this->generatedFun_ptr->ForwardZero(
        CppAD::cg::ArrayView<const double>(x.data(), (size_t)x.size()),
        CppAD::cg::ArrayView<double>(out.data(), (size_t)out.size()));
      return out;
    }
    typename CodeGen::VectorXs eval(const typename CodeGen::VectorXs & x)
    {
      typename CodeGen::VectorXs out(this->getOutputDimension());
      this->evalForwardZero(x.data(), out.data());
      return out;
    }
  };

  Eigen::VectorXd randomInput(const Model & model, const Eigen::Index dim)
  {
    Eigen::VectorXd x = Eigen::VectorXd::Random(dim);
    x.head(model.nq) = randomConfiguration(
      model, -3 * Eigen::VectorXd::Ones(model.nq), 3 * Eigen::VectorXd::Ones(model.nq));
    return x;
  }

  /// Checks the evaluation with hoisted trigonometry against the generic evaluation of the same
  /// library and against a library generated without hoisting.
  template<typename CodeGen>
  void checkHoisted(const Model & model, const std::string & name, const bool has_revolute)
  {
    ForwardOnly<CodeGen> hoisted(model, name, "cg_hoisted_" + name, true);
    ForwardOnly<CodeGen> plain(model, name, "cg_plain_" + name, false);
    for (CodeGenBase<double> * cg : std::initializer_list<CodeGenBase<double> *>{&hoisted, &plain})
    {
      cg->initLib();
      cg->loadLib();
    }
    BOOST_CHECK(hoisted.usesHoistedFunction() == has_revolute);
    BOOST_CHECK(!plain.usesHoistedFunction());

    for (int k = 0; k < 10; ++k)
    {
      const Eigen::VectorXd x = randomInput(model, hoisted.getInputDimension());
      const Eigen::VectorXd y = hoisted.eval(x), y_generic = hoisted.evalGeneric(x),
                            y_plain = plain.eval(x);
      const double scale = 1. + y_generic.cwiseAbs().maxCoeff();
      BOOST_CHECK_SMALL((y - y_generic).cwiseAbs().maxCoeff() / scale, 1e-12);
      BOOST_CHECK_SMALL((y - y_plain).cwiseAbs().maxCoeff() / scale, 1e-12);
    }
  }
} // namespace

BOOST_AUTO_TEST_SUITE(BOOST_TEST_MODULE)

BOOST_AUTO_TEST_CASE(test_hoisted_trigonometry)
{
  Model manipulator, humanoid;
  buildModels::manipulator(manipulator);
  buildModels::humanoidRandom(humanoid, true);

  for (const Model * model : {&manipulator, &humanoid})
  {
    const std::string suffix = model == &manipulator ? "_manipulator" : "_humanoid";
    checkHoisted<CodeGenRNEA<double>>(*model, "rnea" + suffix, true);
    checkHoisted<CodeGenABA<double>>(*model, "aba" + suffix, true);
    checkHoisted<CodeGenCRBA<double>>(*model, "crba" + suffix, true);
  }
}

BOOST_AUTO_TEST_CASE(test_clang_compiler)
{
  const std::string clang_path = "/usr/bin/clang";
  if (!std::ifstream(clang_path).good())
  {
    BOOST_TEST_MESSAGE("clang not found, test skipped");
    return;
  }
  Model model;
  buildModels::manipulator(model);

  ForwardOnly<CodeGenRNEA<double>> gcc(model, "rnea", "cg_rnea_gcc", true);
  ForwardOnly<CodeGenRNEA<double>> clang(model, "rnea", "cg_rnea_clang", true);
  gcc.initLib();
  gcc.loadLib(true, "/usr/bin/gcc", "-O3");
  clang.initLib();
  clang.loadLib(true, clang_path, "-O3");
  BOOST_CHECK(clang.usesHoistedFunction());

  for (int k = 0; k < 10; ++k)
  {
    const Eigen::VectorXd x = randomInput(model, gcc.getInputDimension());
    const Eigen::VectorXd y_gcc = gcc.eval(x), y_clang = clang.eval(x);
    BOOST_CHECK_SMALL(
      (y_gcc - y_clang).cwiseAbs().maxCoeff() / (1. + y_gcc.cwiseAbs().maxCoeff()), 1e-12);
  }
}

BOOST_AUTO_TEST_CASE(test_round_model_constants)
{
  Model model;
  buildModels::manipulator(model);
  // add rounding noise to the entries equal to 0 or +-1, as found in models parsed from URDF
  const auto noise = [](const double value) {
    return (value == 0. || std::abs(value) == 1.) ? value + 2.2e-16 : value;
  };
  Model noisy(model);
  for (auto & placement : noisy.jointPlacements)
  {
    placement.rotation() = placement.rotation().unaryExpr(noise).eval();
    placement.translation() = placement.translation().unaryExpr(noise).eval();
  }
  for (auto & inertia : noisy.inertias)
    inertia = Inertia(
      inertia.mass(), inertia.lever().unaryExpr(noise).eval(),
      Eigen::Matrix3d(inertia.inertia().matrix().unaryExpr(noise)));
  // the noise must have changed some entries for the test to be meaningful
  bool changed = false;
  for (size_t i = 0; i < model.jointPlacements.size(); ++i)
    changed = changed || !(noisy.jointPlacements[i] == model.jointPlacements[i]);
  BOOST_REQUIRE(changed);

  const Model rounded = roundModelConstants(noisy);
  for (size_t i = 0; i < model.jointPlacements.size(); ++i)
  {
    BOOST_CHECK(rounded.jointPlacements[i].rotation() == model.jointPlacements[i].rotation());
    BOOST_CHECK(rounded.jointPlacements[i].translation() == model.jointPlacements[i].translation());
  }
  for (size_t i = 0; i < model.inertias.size(); ++i)
  {
    BOOST_CHECK(rounded.inertias[i].lever() == model.inertias[i].lever());
    BOOST_CHECK(rounded.inertias[i].inertia() == model.inertias[i].inertia());
  }

  // a zero tolerance leaves the model unchanged
  const Model unchanged = roundModelConstants(noisy, 0.);
  for (size_t i = 0; i < model.jointPlacements.size(); ++i)
    BOOST_CHECK(unchanged.jointPlacements[i] == noisy.jointPlacements[i]);

  // the dynamics barely change
  Data data_noisy(noisy), data_rounded(rounded);
  for (int k = 0; k < 10; ++k)
  {
    const Eigen::VectorXd q = randomConfiguration(model), v = Eigen::VectorXd::Random(model.nv),
                          a = Eigen::VectorXd::Random(model.nv);
    const Eigen::VectorXd tau = rnea(noisy, data_noisy, q, v, a);
    BOOST_CHECK(rnea(rounded, data_rounded, q, v, a).isApprox(tau, 1e-12));
  }
}

BOOST_AUTO_TEST_SUITE_END()
