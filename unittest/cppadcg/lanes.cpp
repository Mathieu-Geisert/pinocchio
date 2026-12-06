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
  // Forward-only code generators exposing their scalar output.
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
  };

  JointIndex addBody(
    Model & model, const JointIndex parent, const JointModel & joint, const std::string & name)
  {
    const JointIndex j = model.addJoint(parent, joint, SE3::Random(), name);
    model.appendBodyToJoint(j, Inertia::Random(), SE3::Identity());
    return j;
  }

  /// A hand of three fingers on the body parent: two revolute fingers and a prismatic one.
  void addHand(Model & model, const JointIndex parent, const std::string & prefix)
  {
    for (int f = 0; f < 2; ++f)
    {
      const std::string n = prefix + "_finger" + std::to_string(f);
      JointIndex j = addBody(model, parent, JointModelRY(), n + "_0");
      j = addBody(model, j, JointModelRZ(), n + "_1");
      addBody(model, j, JointModelRZ(), n + "_2");
    }
    addBody(model, parent, JointModelPY(), prefix + "_slider");
  }

  ///
  /// \brief A robot with all the supported lane joints: a free flyer, two waist joints, an
  ///        articulated head, two arms with hands, and two legs with a spherical hip (which
  ///        stays in the torso).
  ///
  Model mixedRobot()
  {
    Model model;
    model.name = "mixed";
    const JointIndex base = addBody(model, 0, JointModelFreeFlyer(), "base");
    JointIndex waist = addBody(model, base, JointModelRZ(), "waist_yaw");
    waist = addBody(
      model, waist, JointModelRevoluteUnaligned(Eigen::Vector3d(0.3, -0.5, 0.8).normalized()),
      "waist_pitch");
    JointIndex head = addBody(model, waist, JointModelRUBZ(), "head_yaw");
    head = addBody(model, head, JointModelRY(), "head_pitch");
    for (const std::string side : {"left", "right"})
    {
      JointIndex j = addBody(model, waist, JointModelRX(), side + "_shoulder_roll");
      j = addBody(
        model, j, JointModelRevoluteUnaligned(Eigen::Vector3d(0.1, 0.9, -0.2).normalized()),
        side + "_shoulder_pitch");
      j = addBody(model, j, JointModelPZ(), side + "_arm_slide");
      j = addBody(model, j, JointModelRUBY(), side + "_elbow");
      j = addBody(
        model, j,
        JointModelRevoluteUnboundedUnaligned(Eigen::Vector3d(-0.6, 0.0, 0.8).normalized()),
        side + "_wrist");
      j = addBody(
        model, j, JointModelPrismaticUnaligned(Eigen::Vector3d(0.0, 0.6, 0.8).normalized()),
        side + "_wrist_slide");
      addHand(model, j, side);
    }
    // the joints of a subtree are contiguous: the legs come after the waist
    for (const std::string side : {"left", "right"})
    {
      JointIndex l = addBody(model, base, JointModelSpherical(), side + "_hip");
      l = addBody(model, l, JointModelRY(), side + "_knee");
      l = addBody(model, l, JointModelRX(), side + "_ankle_pitch");
      addBody(model, l, JointModelRZ(), side + "_ankle_roll");
    }
    model.armature = Eigen::VectorXd::Random(model.nv).cwiseAbs();
    return model;
  }

  /// A fixed-base hand: four fingers on the universe and a thumb with an unaligned joint.
  Model fixedHand()
  {
    Model model;
    model.name = "hand";
    for (int f = 0; f < 4; ++f)
    {
      const std::string n = "finger" + std::to_string(f);
      JointIndex j = addBody(model, 0, JointModelRX(), n + "_0");
      for (int k = 1; k < 4; ++k)
        j = addBody(model, j, JointModelRY(), n + "_" + std::to_string(k));
    }
    JointIndex t = addBody(model, 0, JointModelRZ(), "thumb_0");
    t = addBody(
      model, t, JointModelRevoluteUnaligned(Eigen::Vector3d(1., 1., 0.).normalized()), "thumb_1");
    addBody(model, t, JointModelRY(), "thumb_2");
    return model;
  }

  ///
  /// \brief A quadruped whose legs differ: in one template node, bounded and unbounded
  ///        revolute joints; in another, revolute and prismatic joints. A tail starting with a
  ///        prismatic joint gets its own root in the template.
  ///
  Model quadruped()
  {
    Model model;
    model.name = "quadruped";
    const JointIndex base = addBody(model, 0, JointModelFreeFlyer(), "base");
    for (int leg = 0; leg < 4; ++leg)
    {
      const std::string n = "leg" + std::to_string(leg);
      JointIndex j = leg % 2 ? addBody(model, base, JointModelRUBX(), n + "_hip")
                             : addBody(model, base, JointModelRX(), n + "_hip");
      j = addBody(model, j, JointModelRY(), n + "_thigh");
      j = leg < 2 ? addBody(model, j, JointModelRY(), n + "_knee")
                  : addBody(model, j, JointModelPZ(), n + "_knee");
      addBody(model, j, JointModelRY(), n + "_foot");
    }
    JointIndex t = addBody(model, base, JointModelPX(), "tail_slide");
    t = addBody(model, t, JointModelRZ(), "tail_0");
    addBody(model, t, JointModelRZ(), "tail_1");
    return model;
  }

  /// \brief Checks the limb-lane RNEA, ABA and CRBA of model against the online algorithms.
  void checkLanes(const Model & model, const int max_width, const std::string & suffix)
  {
    Data data(model);
    Model limited = model;
    for (JointIndex j = 1; j < (JointIndex)model.njoints; ++j)
    {
      const auto & jm = model.joints[j];
      limited.lowerPositionLimit.segment(jm.idx_q(), jm.nq()).fill(-2.);
      limited.upperPositionLimit.segment(jm.idx_q(), jm.nq()).fill(2.);
    }

    RNEA rnea_cg(model, "cg_rnea_lanes" + suffix);
    rnea_cg.setLimbLanes(true, max_width);
    rnea_cg.initLib();
    rnea_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    BOOST_CHECK(rnea_cg.getLimbLanesGroupCount() > 0);
    BOOST_CHECK(rnea_cg.usesLimbLanes());
    BOOST_TEST_MESSAGE(
      model.name << ", " << max_width << " lanes:\n"
                 << rnea_cg.getLimbLanesDescription());

    ABA aba_cg(model, "cg_aba_lanes" + suffix);
    aba_cg.setLimbLanes(true, max_width);
    aba_cg.initLib();
    aba_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    BOOST_CHECK(aba_cg.usesLimbLanes());

    CRBA crba_cg(model, "cg_crba_lanes" + suffix);
    crba_cg.setLimbLanes(true, max_width);
    crba_cg.initLib();
    crba_cg.compileAndLoadLib(PINOCCHIO_CXX_COMPILER);
    BOOST_CHECK(crba_cg.usesLimbLanes());

    for (int s = 0; s < 5; ++s)
    {
      const Eigen::VectorXd q = randomConfiguration(limited);
      const Eigen::VectorXd v = Eigen::VectorXd::Random(model.nv);
      const Eigen::VectorXd a = Eigen::VectorXd::Random(model.nv);

      rnea_cg.evalFunction(q, v, a);
      rnea(model, data, q, v, a);
      BOOST_CHECK(rnea_cg.output().isApprox(data.tau));

      aba_cg.evalFunction(q, v, a);
      aba(model, data, q, v, a, Convention::LOCAL);
      BOOST_CHECK(aba_cg.output().isApprox(data.ddq));

      crba_cg.evalFunction(q);
      crba(model, data, q, Convention::LOCAL);
      data.M.triangularView<Eigen::StrictlyLower>().setZero();
      // CodeGenCRBA::M has nq columns, the first nv hold the upper triangle of M
      const Eigen::MatrixXd M = crba_cg.M.leftCols(model.nv);
      BOOST_CHECK(M.triangularView<Eigen::Upper>().toDenseMatrix().isApprox(data.M));
    }
  }
} // namespace

BOOST_AUTO_TEST_SUITE(BOOST_TEST_MODULE)

BOOST_AUTO_TEST_CASE(test_lanes_layout)
{
  // the four limbs of the humanoid are packed together
  Model model;
  buildModels::humanoidRandom(model);
  const internal::LimbLaneLayout layout = internal::computeLimbLaneLayout(model, 4);
  BOOST_CHECK_EQUAL(layout.groups.size(), 1);
  BOOST_CHECK_EQUAL(layout.groups[0].n_units, 4);
  BOOST_CHECK_EQUAL(layout.groups[0].width, 4);
  BOOST_CHECK_EQUAL(layout.groups[0].parent.size(), 6);

  // no lanes with a single lane, or with mimic joints
  BOOST_CHECK(internal::computeLimbLaneLayout(model, 1).groups.empty());
  Model mimic;
  buildModels::humanoidRandom(mimic, true, true);
  BOOST_CHECK(internal::computeLimbLaneLayout(mimic, 4).groups.empty());

  // the fixed hand: its four fingers in one group, the thumb in scalar code
  const internal::LimbLaneLayout hand = internal::computeLimbLaneLayout(fixedHand(), 4);
  BOOST_REQUIRE_EQUAL(hand.groups.size(), 1);
  BOOST_CHECK_EQUAL(hand.groups[0].n_units, 4);
}

BOOST_AUTO_TEST_CASE(test_lanes_humanoid)
{
  Model model;
  buildModels::humanoidRandom(model);
  model.armature = Eigen::VectorXd::Random(model.nv).cwiseAbs();
  checkLanes(model, 4, "_humanoid4");
  checkLanes(model, 2, "_humanoid2");
}

BOOST_AUTO_TEST_CASE(test_lanes_mixed_joints)
{
  const Model model = mixedRobot();
  checkLanes(model, 4, "_mixed4");
  checkLanes(model, 8, "_mixed8");
}

BOOST_AUTO_TEST_CASE(test_lanes_quadruped)
{
  const Model model = quadruped();
  checkLanes(model, 8, "_quadruped8");
}

BOOST_AUTO_TEST_CASE(test_lanes_fixed_hand)
{
  checkLanes(fixedHand(), 4, "_hand4");
}

BOOST_AUTO_TEST_SUITE_END()
