//
// Copyright (c) 2026 INRIA
//

#pragma once

// IWYU pragma: private, include "pinocchio/codegen/cppadcg-algo.hpp"

#ifdef PINOCCHIO_LSP
  #undef PINOCCHIO_LSP
  #include "pinocchio/codegen/cppadcg-algo.hpp"
#endif // PINOCCHIO_LSP

namespace pinocchio
{

  ///
  /// \brief Returns a copy of model in which the entries of the joint placements and of the body
  ///        inertias that are within tolerance of 0, 1 or -1 are set to exactly these values.
  ///
  /// Models parsed from URDF often contain rounding noise in place of exact zeros and ones, e.g.
  /// 2.2e-16 in a rotation by pi/2 given as rpy angles. Code generation (CppADCodeGen) removes
  /// the operations involving the constants 0 and 1, but has to keep those involving such
  /// near-zero constants. Rounding the model before generating the code removes them from the
  /// generated functions, and changes their results by the order of tolerance.
  ///
  /// \param[in] model The model to round.
  /// \param[in] tolerance Entries within this distance of 0, 1 or -1 are rounded.
  ///
  /// \returns The rounded model.
  ///
  template<typename Scalar, int Options, template<typename, int> class JointCollectionTpl>
  ModelTpl<Scalar, Options, JointCollectionTpl> roundModelConstants(
    const ModelTpl<Scalar, Options, JointCollectionTpl> & model,
    const Scalar tolerance = Eigen::NumTraits<Scalar>::dummy_precision())
  {
    typedef ModelTpl<Scalar, Options, JointCollectionTpl> Model;
    typedef typename Model::Inertia Inertia;
    typedef typename Inertia::Matrix3 Matrix3;
    typedef typename Inertia::Vector3 Vector3;

    const auto round = [tolerance](const Scalar & value) -> Scalar {
      for (const Scalar target : {Scalar(0), Scalar(1), Scalar(-1)})
        if (std::abs(value - target) <= tolerance)
          return target;
      return value;
    };

    Model rounded(model);
    for (auto & placement : rounded.jointPlacements)
    {
      placement.rotation() = placement.rotation().unaryExpr(round).eval();
      placement.translation() = placement.translation().unaryExpr(round).eval();
    }
    for (auto & inertia : rounded.inertias)
    {
      const Vector3 lever = inertia.lever().unaryExpr(round);
      const Matrix3 rotational_inertia = inertia.inertia().matrix().unaryExpr(round);
      inertia = Inertia(inertia.mass(), lever, rotational_inertia);
    }
    return rounded;
  }

} // namespace pinocchio
