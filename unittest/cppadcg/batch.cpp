//
// Copyright (c) 2026 INRIA
//

#include "pinocchio/codegen/cppadcg.hpp"
#include "pinocchio/codegen/cppadcg-algo.hpp"

#include "pinocchio/multibody.hpp"
#include "pinocchio/multibody/sample-models.hpp"

#include <boost/test/unit_test.hpp>
#include <boost/utility/binary.hpp>

using namespace pinocchio;

namespace
{
  // Forward-only code generators exposing their scalar output: the Jacobian is not tested here
  // and would dominate the compile time.
  struct RNEA : CodeGenRNEA<double>
  {
    RNEA(const Model & model, const std::string & library_name)
    : CodeGenRNEA<double>(model, "rnea", library_name)
    {
      build_jacobian = false;
    }
    const VectorXs & output() const
    {
      return res;
    }
  };
  struct ABA : CodeGenABA<double>
  {
    ABA(const Model & model, const std::string & library_name)
    : CodeGenABA<double>(model, "aba", library_name)
    {
      build_jacobian = false;
    }
    const VectorXs & output() const
    {
      return res;
    }
  };
  struct CRBA : CodeGenCRBA<double>
  {
    CRBA(const Model & model, const std::string & library_name)
    : CodeGenCRBA<double>(model, "crba", library_name)
    {
      build_jacobian = false;
    }
    // upper triangle of M, row by row
    const VectorXs & output() const
    {
      return y;
    }
  };

  /// Checks evalFunctionBatch and evalForwardZeroBatch against evalFunction.
  template<typename CodeGen, typename EvalScalar>
  void checkBatch(
    CodeGen & cg, const Eigen::MatrixXd & X, EvalScalar eval_scalar, const bool expect_batch)
  {
    const Eigen::Index nx = cg.getInputDimension(), ny = cg.getOutputDimension(), n = X.cols();
    BOOST_CHECK_EQUAL(cg.getBatchWidth() > 0, expect_batch);

    Eigen::MatrixXd Y_ref(ny, n);
    for (Eigen::Index s = 0; s < n; ++s)
      Y_ref.col(s) = eval_scalar(X.col(s));

    Eigen::MatrixXd Y = Eigen::MatrixXd::Constant(ny, n, -1.);
    cg.evalFunctionBatch(X, Y);
    BOOST_CHECK(Y.isApprox(Y_ref));

    const Eigen::Index W = cg.getBatchWidth();
    if (W == 0)
      return;
    // raw interleaved call on the complete blocks
    const Eigen::Index n_blocks = n / W;
    Eigen::VectorXd in(n_blocks * W * nx), out(n_blocks * W * ny);
    for (Eigen::Index s = 0; s < n_blocks * W; ++s)
      for (Eigen::Index i = 0; i < nx; ++i)
        in[(s / W) * W * nx + i * W + s % W] = X(i, s);
    cg.evalForwardZeroBatch(in.data(), out.data(), static_cast<std::size_t>(n_blocks));
    for (Eigen::Index s = 0; s < n_blocks * W; ++s)
      for (Eigen::Index i = 0; i < ny; ++i)
        BOOST_CHECK_CLOSE(out[(s / W) * W * ny + i * W + s % W] + 1., Y_ref(i, s) + 1., 1e-8);
  }
} // namespace

BOOST_AUTO_TEST_SUITE(BOOST_TEST_MODULE)

BOOST_AUTO_TEST_CASE(test_batch_rnea_aba_crba)
{
  Model model;
  buildModels::humanoidRandom(model);
  model.lowerPositionLimit.head<3>().fill(-1.);
  model.upperPositionLimit.head<3>().fill(1.);

  // a number of samples which is not a multiple of the batch width
  const Eigen::Index n = 11;
  Eigen::MatrixXd Q(model.nq, n);
  for (Eigen::Index s = 0; s < n; ++s)
    Q.col(s) = randomConfiguration(model);
  const Eigen::MatrixXd V = Eigen::MatrixXd::Random(model.nv, n);
  const Eigen::MatrixXd A = Eigen::MatrixXd::Random(model.nv, n);
  Eigen::MatrixXd X(model.nq + 2 * model.nv, n);
  X << Q, V, A;

  for (const bool batch : {true, false})
  {
    const std::string suffix = batch ? "_batch" : "_nobatch";

    RNEA rnea_cg(model, "cg_rnea_test" + suffix);
    rnea_cg.setBuildBatch(batch);
    rnea_cg.initLib();
    rnea_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    checkBatch(
      rnea_cg, X,
      [&](const Eigen::VectorXd & x) -> Eigen::VectorXd {
        rnea_cg.evalFunction(x.head(model.nq), x.segment(model.nq, model.nv), x.tail(model.nv));
        return rnea_cg.output();
      },
      batch);

    ABA aba_cg(model, "cg_aba_test" + suffix);
    aba_cg.setBuildBatch(batch);
    aba_cg.initLib();
    aba_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    checkBatch(
      aba_cg, X,
      [&](const Eigen::VectorXd & x) -> Eigen::VectorXd {
        aba_cg.evalFunction(x.head(model.nq), x.segment(model.nq, model.nv), x.tail(model.nv));
        return aba_cg.output();
      },
      batch);

    CRBA crba_cg(model, "cg_crba_test" + suffix);
    crba_cg.setBuildBatch(batch);
    crba_cg.initLib();
    crba_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    checkBatch(
      crba_cg, Q,
      [&](const Eigen::VectorXd & q) -> Eigen::VectorXd {
        crba_cg.evalFunction(q);
        return crba_cg.output();
      },
      batch);
  }
}

BOOST_AUTO_TEST_CASE(test_batch_float)
{
  typedef ModelTpl<float> ModelF;
  typedef Eigen::MatrixXf MatrixXf;

  struct RNEAF : CodeGenRNEA<float>
  {
    RNEAF(const ModelF & model)
    : CodeGenRNEA<float>(model, "rnea", "cg_rnea_test_float")
    {
      build_jacobian = false;
      setBuildBatch(true);
    }
    const VectorXs & output() const
    {
      return res;
    }
  };

  Model model_d;
  buildModels::humanoidRandom(model_d);
  model_d.lowerPositionLimit.head<3>().fill(-1.);
  model_d.upperPositionLimit.head<3>().fill(1.);
  const ModelF model = model_d.cast<float>();

  const Eigen::Index n = 19;
  MatrixXf X(model.nq + 2 * model.nv, n);
  for (Eigen::Index s = 0; s < n; ++s)
  {
    X.col(s).head(model.nq) = randomConfiguration(model_d).cast<float>();
    X.col(s).tail(2 * model.nv).setRandom();
  }

  RNEAF cg(model);
  cg.initLib();
  cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
  BOOST_CHECK(cg.getBatchWidth() > 0);

  MatrixXf Y(model.nv, n), Y_ref(model.nv, n);
  for (Eigen::Index s = 0; s < n; ++s)
  {
    cg.evalFunction(
      X.col(s).head(model.nq), X.col(s).segment(model.nq, model.nv), X.col(s).tail(model.nv));
    Y_ref.col(s) = cg.output();
  }
  cg.evalFunctionBatch(X, Y);
  BOOST_CHECK(Y.isApprox(Y_ref, 1e-4f));
}

BOOST_AUTO_TEST_SUITE_END()
