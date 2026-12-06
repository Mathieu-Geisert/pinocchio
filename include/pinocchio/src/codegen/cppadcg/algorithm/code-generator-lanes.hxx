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
  namespace internal
  {
    ///
    /// \brief "Limb lanes": evaluation of the generated RNEA, ABA or CRBA of one sample with
    ///        SIMD instructions across the limbs of the robot.
    ///
    /// The generated scalar code of these algorithms makes little use of SIMD registers: the
    /// operations of one joint depend on each other, and on the joint before it. The limbs of a
    /// robot (legs, arms, fingers) are however independent from each other, and often share
    /// the same structure: they can then be processed together, one limb per lane of a SIMD
    /// register.
    ///
    /// The model is split into lane groups and a scalar "torso":
    ///   - A unit is a subtree of the kinematic tree whose joints all have one degree of
    ///     freedom: revolute or prismatic, aligned with an axis of the joint frame or not,
    ///     bounded or not.
    ///   - Units are packed into groups of up to the SIMD width. The units of a group share a
    ///     template tree, the union of their structures: a lane whose unit has no joint at a
    ///     node of the template gets a padding joint, with no inertia, which contributes
    ///     nothing. The units and groups are chosen to minimize a cost model: a unit may be
    ///     a whole limb with its hand, or the limb may stay in the torso and only its fingers
    ///     be packed.
    ///   - Each joint of a unit is re-framed so that it moves along or about its local z axis,
    ///     whatever its axis in the model. The model constants that then still differ between
    ///     the lanes are read from static vector tables.
    ///   - All the other joints (the torso, of any joint type) are evaluated by the step
    ///     functions of the Pinocchio algorithms themselves, with hoisted trigonometry, and
    ///     exchange the spatial quantities of the attachment bodies with the lane groups.
    ///
    /// On a humanoid with AVX2, this makes one evaluation of RNEA about 1.6 to 1.9 times, ABA
    /// 2 to 2.5 times and CRBA 1.1 to 1.5 times faster than the best scalar code. Evaluating many
    /// samples at once is still faster with the batched function (see CodeGenBase::setBuildBatch),
    /// which puts samples, not limbs, in the lanes.
    ///

    enum class LimbLanesAlgorithm
    {
      RNEA,
      ABA,
      CRBA
    };

    /// \brief A group of units evaluated together, one per lane.
    struct LimbLaneGroup
    {
      /// \brief Number of lanes (a power of 2).
      int width = 0;
      /// \brief Number of lanes holding a unit (the others only hold padding joints).
      int n_units = 0;
      /// \brief Template tree: parent node of each node (-1 for a root, attached to the body
      ///        that supports the unit), in topological order.
      std::vector<int> parent;
      /// \brief Whether the joints of each node are prismatic (revolute otherwise).
      std::vector<char> prismatic;
      /// \brief joints[l][k]: joint of the model at node k in lane l, 0 for a padding joint.
      std::vector<std::vector<JointIndex>> joints;
    };

    struct LimbLaneLayout
    {
      std::vector<LimbLaneGroup> groups;
      /// \brief Whether each joint of the model is evaluated in a lane group.
      std::vector<char> in_lanes;
    };

    ///
    /// \brief Default maximal number of lanes: the number of Scalar in the widest SIMD
    ///        register supported by the CPU running this function (on x86-64), 16 bytes
    ///        otherwise.
    ///
    template<typename Scalar>
    int defaultLimbLaneMaxWidth()
    {
      int bytes = 16;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
      __builtin_cpu_init();
      if (__builtin_cpu_supports("avx512f"))
        bytes = 64;
      else if (__builtin_cpu_supports("avx"))
        bytes = 32;
#endif
      return bytes / static_cast<int>(sizeof(Scalar));
    }

    /// \brief Whether a joint can be evaluated in a lane, and its kind.
    inline bool isLimbLaneJoint(const std::string & shortname, bool & prismatic, bool & unbounded)
    {
      static const char * revolute[] = {
        "JointModelRX", "JointModelRY", "JointModelRZ", "JointModelRevoluteUnaligned"};
      static const char * revolute_unbounded[] = {
        "JointModelRUBX", "JointModelRUBY", "JointModelRUBZ",
        "JointModelRevoluteUnboundedUnaligned"};
      static const char * prismatic_names[] = {
        "JointModelPX", "JointModelPY", "JointModelPZ", "JointModelPrismaticUnaligned"};
      prismatic = unbounded = false;
      for (const char * n : revolute)
        if (shortname == n)
          return true;
      for (const char * n : revolute_unbounded)
        if (shortname == n)
          return (unbounded = true);
      for (const char * n : prismatic_names)
        if (shortname == n)
          return (prismatic = true);
      return false;
    }

    /// \brief A unit: a subtree of lane joints, with local node indices.
    struct LimbLaneUnit
    {
      JointIndex root = 0;
      std::vector<JointIndex> joints;
      std::vector<int> parent;
      std::vector<char> prismatic;
      std::vector<std::vector<int>> children;
      std::vector<int> size; // subtree sizes
    };

    /// \brief The union of the structures of several units.
    struct LimbLaneTemplate
    {
      std::vector<int> parent;
      std::vector<char> prismatic;
      std::vector<std::vector<int>> children;
      std::vector<int> roots, size;
      std::vector<char> used;

      int add(const int p, const char pris)
      {
        const int k = static_cast<int>(parent.size());
        parent.push_back(p);
        prismatic.push_back(pris);
        children.emplace_back();
        size.push_back(1);
        used.push_back(0);
        (p < 0 ? roots : children[static_cast<std::size_t>(p)]).push_back(k);
        return k;
      }

      void updateSizes()
      {
        for (std::size_t k = 0; k < size.size(); ++k)
          size[k] = 1;
        for (int k = static_cast<int>(size.size()) - 1; k >= 0; --k)
          if (parent[static_cast<std::size_t>(k)] >= 0)
            size[static_cast<std::size_t>(parent[static_cast<std::size_t>(k)])] +=
              size[static_cast<std::size_t>(k)];
      }

      /// \brief Maps node u of the unit under the template node t_parent (-1: a root), and its
      ///        subtree below it, adding nodes to the template where needed.
      void merge(const int t_parent, const LimbLaneUnit & U, const int u, std::vector<int> & map)
      {
        int best = -1, best_score = -1;
        {
          const std::vector<int> & candidates =
            t_parent < 0 ? roots : children[static_cast<std::size_t>(t_parent)];
          for (const int t : candidates)
          {
            const std::size_t t_ = static_cast<std::size_t>(t);
            if (used[t_] || prismatic[t_] != U.prismatic[static_cast<std::size_t>(u)])
              continue;
            const int score = std::min(size[t_], U.size[static_cast<std::size_t>(u)]);
            if (score > best_score)
            {
              best = t;
              best_score = score;
            }
          }
        }
        if (best < 0)
          best = add(t_parent, U.prismatic[static_cast<std::size_t>(u)]);
        used[static_cast<std::size_t>(best)] = 1;
        map[static_cast<std::size_t>(u)] = best;
        std::vector<int> c = U.children[static_cast<std::size_t>(u)];
        std::stable_sort(c.begin(), c.end(), [&U](const int a, const int b) {
          return U.size[static_cast<std::size_t>(a)] > U.size[static_cast<std::size_t>(b)];
        });
        for (const int child : c)
          merge(best, U, child, map);
      }

      /// \brief Adds a unit, returns the template node of each of its nodes.
      std::vector<int> addUnit(const LimbLaneUnit & U)
      {
        updateSizes();
        std::fill(used.begin(), used.end(), 0);
        std::vector<int> map(U.joints.size(), -1);
        merge(-1, U, 0, map);
        return map;
      }
    };

    ///
    /// \brief Cost model of the lane groups, relative to the scalar evaluation, from
    ///        measurements of the generated code with AVX2.
    ///
    /// The cost of a joint in scalar code is 1 + pair_weight per entry of the mass matrix
    /// in its column (one per supporting degree of freedom, and itself). For RNEA and ABA,
    /// pair_weight is 0: the work is proportional to the number of joints. For CRBA, it also
    /// grows with the number of entries, and a deep template with much padding costs more.
    /// A node of a template costs node_cost scalar joints (about 1.7 for 4 lanes of double
    /// for RNEA and ABA, 1.3 for CRBA: fitted on 15 robots, CRBA varies the most).
    /// The entries between the joints of a unit and the torso degrees of freedom that
    /// support it are dot products in lanes, counted as pairs of the template. A group
    /// costs overhead more: packing and scattering of the lanes, and the torso interface.
    ///
    struct LimbLaneCostModel
    {
      double pair_weight;
      double node_cost[3]; // for 16, 32 and 64 bytes
      double overhead;

      static LimbLaneCostModel get(const LimbLanesAlgorithm algo)
      {
        if (algo == LimbLanesAlgorithm::CRBA)
          return {0.2, {1.0, 1.3, 2.0}, 8.};
        return {0., {1.3, 1.7, 2.6}, 3.};
      }

      double nodeCost(const int bytes) const
      {
        return bytes <= 16 ? node_cost[0] : bytes <= 32 ? node_cost[1] : node_cost[2];
      }
    };

    inline int limbLaneWidth(const int n_units, const int max_width)
    {
      int w = 2;
      while (w < n_units)
        w *= 2;
      return std::min(w, max_width);
    }

    ///
    /// \brief Chooses the units and lane groups of the model (see LimbLanesAlgorithm).
    ///
    /// \param[in] max_width Maximal number of lanes of a group (rounded down to a power of 2).
    ///            Lanes are disabled below 2.
    ///
    /// \param[in] algo Algorithm whose cost model is used (see LimbLaneCostModel).
    ///
    template<typename Scalar, int Options, template<typename, int> class JointCollectionTpl>
    LimbLaneLayout computeLimbLaneLayout(
      const ModelTpl<Scalar, Options, JointCollectionTpl> & model,
      int max_width,
      const LimbLanesAlgorithm algo = LimbLanesAlgorithm::RNEA)
    {
      const LimbLaneCostModel cost_model = LimbLaneCostModel::get(algo);
      const int njoints = static_cast<int>(model.njoints);
      const int bytes_per_lane = static_cast<int>(sizeof(Scalar));
      LimbLaneLayout layout;
      layout.in_lanes.assign(static_cast<std::size_t>(njoints), 0);
      {
        int w = 1;
        while (2 * w <= max_width)
          w *= 2;
        max_width = w;
      }
      if (max_width < 2 || !model.mimicking_joints.empty())
        return layout;

      // joints whose whole subtree can be evaluated in lanes
      std::vector<char> prismatic(static_cast<std::size_t>(njoints), 0),
        capable(static_cast<std::size_t>(njoints), 0);
      for (int j = 1; j < njoints; ++j)
      {
        bool pris, unbounded;
        capable[static_cast<std::size_t>(j)] =
          isLimbLaneJoint(model.joints[static_cast<std::size_t>(j)].shortname(), pris, unbounded);
        prismatic[static_cast<std::size_t>(j)] = pris;
      }
      for (int j = njoints - 1; j > 0; --j)
        if (!capable[static_cast<std::size_t>(j)])
          for (int a = static_cast<int>(model.parents[static_cast<std::size_t>(j)]); a > 0;
               a = static_cast<int>(model.parents[static_cast<std::size_t>(a)]))
            capable[static_cast<std::size_t>(a)] = 0;

      std::vector<JointIndex> roots;
      for (int j = 1; j < njoints; ++j)
      {
        const JointIndex p = model.parents[static_cast<std::size_t>(j)];
        if (capable[static_cast<std::size_t>(j)] && (p == 0 || !capable[p]))
          roots.push_back(static_cast<JointIndex>(j));
      }
      if (roots.empty())
        return layout;
      // number of degrees of freedom supporting each joint
      std::vector<int> rows_above(static_cast<std::size_t>(njoints), 0);
      for (int j = 1; j < njoints; ++j)
      {
        const JointIndex p = model.parents[static_cast<std::size_t>(j)];
        rows_above[static_cast<std::size_t>(j)] = p == 0 ? 0 : rows_above[p] + model.joints[p].nv();
      }
      // scalar cost of a joint: 1, or for CRBA its entries in the upper triangle of its column
      auto weight = [&](const JointIndex j) -> double {
        return 1. + cost_model.pair_weight * (rows_above[j] + 1);
      };

      // Options of a subtree: the whole subtree as one unit, or its root in the torso and
      // an option of each of its children.
      const std::size_t max_options = 16;
      std::function<std::vector<std::vector<JointIndex>>(JointIndex)> options =
        [&](const JointIndex r) {
          std::vector<std::vector<JointIndex>> res = {{r}};
          std::vector<std::vector<JointIndex>> combos = {{}};
          for (const JointIndex c : model.children[r])
          {
            const std::vector<std::vector<JointIndex>> oc = options(c);
            std::vector<std::vector<JointIndex>> next;
            for (const auto & a : combos)
              for (const auto & b : oc)
              {
                if (next.size() >= max_options)
                  break;
                std::vector<JointIndex> ab = a;
                ab.insert(ab.end(), b.begin(), b.end());
                next.push_back(ab);
              }
            combos.swap(next);
          }
          for (const auto & c : combos)
            if (res.size() < max_options)
              res.push_back(c);
          return res;
        };
      std::vector<std::vector<std::vector<JointIndex>>> root_options;
      for (const JointIndex r : roots)
        root_options.push_back(options(r));

      std::map<JointIndex, LimbLaneUnit> unit_cache;
      auto unitOf = [&](const JointIndex r) -> const LimbLaneUnit & {
        auto it = unit_cache.find(r);
        if (it != unit_cache.end())
          return it->second;
        LimbLaneUnit U;
        U.root = r;
        U.joints.assign(model.subtrees[r].begin(), model.subtrees[r].end());
        std::sort(U.joints.begin(), U.joints.end());
        const std::size_t n = U.joints.size();
        U.parent.assign(n, -1);
        U.prismatic.assign(n, 0);
        U.children.assign(n, {});
        U.size.assign(n, 1);
        for (std::size_t k = 0; k < n; ++k)
        {
          U.prismatic[k] = prismatic[U.joints[k]];
          if (k == 0)
            continue;
          const JointIndex p = model.parents[U.joints[k]];
          const std::size_t pk = static_cast<std::size_t>(
            std::find(U.joints.begin(), U.joints.end(), p) - U.joints.begin());
          U.parent[k] = static_cast<int>(pk);
          U.children[pk].push_back(static_cast<int>(k));
        }
        for (std::size_t k = n; k-- > 1;)
          U.size[static_cast<std::size_t>(U.parent[k])] += U.size[k];
        return unit_cache.emplace(r, U).first->second;
      };

      // Packing of the units, largest first, into groups.
      struct Packing
      {
        double cost = 0;
        std::vector<std::vector<JointIndex>> groups;
      };
      auto groupCost = [&](const std::vector<JointIndex> & group) {
        const int n = static_cast<int>(group.size());
        double scalar = 0;
        int extra_depth = 0;
        for (const JointIndex r : group)
        {
          for (const JointIndex j : unitOf(r).joints)
            scalar += weight(j);
          extra_depth = std::max(extra_depth, rows_above[r]);
        }
        if (n <= 1)
          return scalar; // evaluated in the torso
        LimbLaneTemplate T;
        for (const JointIndex r : group)
          T.addUnit(unitOf(r));
        double nodes = 0; // in scalar joints
        std::vector<int> depth(T.parent.size());
        for (std::size_t k = 0; k < T.parent.size(); ++k)
        {
          depth[k] = T.parent[k] < 0 ? 1 : depth[static_cast<std::size_t>(T.parent[k])] + 1;
          nodes += 1. + cost_model.pair_weight * depth[k];
        }
        const int w = limbLaneWidth(n, max_width);
        // the entries with the supporting torso degrees of freedom are pairs too
        nodes += cost_model.pair_weight * static_cast<double>(T.parent.size()) * extra_depth;
        return nodes * cost_model.nodeCost(w * bytes_per_lane) + cost_model.overhead;
      };
      auto pack = [&](const std::vector<std::size_t> & choice) {
        Packing res;
        std::vector<JointIndex> units;
        for (std::size_t i = 0; i < roots.size(); ++i)
        {
          const std::vector<JointIndex> & o = root_options[i][choice[i]];
          // joints left in the torso
          for (const JointIndex j : model.subtrees[roots[i]])
            res.cost += weight(j);
          for (const JointIndex r : o)
          {
            units.push_back(r);
            for (const JointIndex j : unitOf(r).joints)
              res.cost -= weight(j);
          }
        }
        std::stable_sort(units.begin(), units.end(), [&](const JointIndex a, const JointIndex b) {
          return unitOf(a).joints.size() > unitOf(b).joints.size();
        });
        // greedy: each unit joins the group whose cost increases the least, or starts a new
        // group
        std::vector<std::vector<JointIndex>> greedy;
        std::vector<double> costs;
        for (const JointIndex r : units)
        {
          std::size_t best = greedy.size();
          double best_delta = groupCost({r});
          for (std::size_t g = 0; g < greedy.size(); ++g)
          {
            if (static_cast<int>(greedy[g].size()) >= max_width)
              continue;
            std::vector<JointIndex> grown = greedy[g];
            grown.push_back(r);
            const double delta = groupCost(grown) - costs[g];
            if (delta < best_delta)
            {
              best = g;
              best_delta = delta;
            }
          }
          if (best == greedy.size())
          {
            greedy.push_back({r});
            costs.push_back(best_delta);
          }
          else
          {
            greedy[best].push_back(r);
            costs[best] += best_delta;
          }
        }
        double best_cost = 0;
        for (const double c : costs)
          best_cost += c;
        res.groups = greedy;
        // full groups of w consecutive units, which the greedy packing misses when a group
        // only pays off with more than two units
        for (int w = 2; w <= max_width; w *= 2)
        {
          std::vector<std::vector<JointIndex>> groups;
          double cost = 0;
          for (std::size_t i = 0; i < units.size(); i += static_cast<std::size_t>(w))
          {
            groups.emplace_back(
              units.begin() + static_cast<std::ptrdiff_t>(i),
              units.begin()
                + static_cast<std::ptrdiff_t>(
                  std::min(units.size(), i + static_cast<std::size_t>(w))));
            cost += groupCost(groups.back());
          }
          if (cost < best_cost - 1e-9)
          {
            best_cost = cost;
            res.groups = groups;
          }
        }
        res.cost += best_cost;
        return res;
      };

      // coordinate descent on the option of each root, starting from the whole subtrees
      std::vector<std::size_t> choice(roots.size(), 0);
      Packing best = pack(choice);
      for (int sweep = 0; sweep < 3; ++sweep)
      {
        bool improved = false;
        for (std::size_t i = 0; i < roots.size(); ++i)
          for (std::size_t o = 0; o < root_options[i].size(); ++o)
          {
            if (o == choice[i])
              continue;
            std::vector<std::size_t> c = choice;
            c[i] = o;
            Packing p = pack(c);
            if (p.cost < best.cost - 1e-9)
            {
              best = p;
              choice = c;
              improved = true;
            }
          }
        if (!improved)
          break;
      }

      for (const std::vector<JointIndex> & units : best.groups)
      {
        if (units.size() < 2)
          continue;
        LimbLaneGroup g;
        g.n_units = static_cast<int>(units.size());
        g.width = limbLaneWidth(g.n_units, max_width);
        LimbLaneTemplate T;
        std::vector<std::vector<int>> maps;
        for (const JointIndex r : units)
          maps.push_back(T.addUnit(unitOf(r)));
        g.parent = T.parent;
        g.prismatic = T.prismatic;
        g.joints.assign(
          static_cast<std::size_t>(g.width), std::vector<JointIndex>(T.parent.size(), 0));
        for (std::size_t l = 0; l < units.size(); ++l)
        {
          const LimbLaneUnit & U = unitOf(units[l]);
          for (std::size_t k = 0; k < U.joints.size(); ++k)
          {
            g.joints[l][static_cast<std::size_t>(maps[l][k])] = U.joints[k];
            layout.in_lanes[U.joints[k]] = 1;
          }
        }
        layout.groups.push_back(g);
      }
      return layout;
    }

    ///
    /// \brief Generates the C source of the limb-lane evaluation of an algorithm (see
    ///        LimbLanesAlgorithm), with the same inputs and outputs as the function generated
    ///        by the corresponding CodeGen class:
    ///   - RNEA: inputs [q, v, a], outputs tau;
    ///   - ABA (local convention): inputs [q, v, tau], outputs ddq;
    ///   - CRBA: inputs q, outputs the upper triangle of M, row by row.
    ///
    /// The generated library then exports
    ///   void <function_name>_forward_zero_lanes(const Scalar * x, Scalar * y).
    ///
    template<typename Scalar>
    class LimbLanesGenerator
    {
    public:
      typedef CppAD::cg::CG<Scalar> CGScalar;
      typedef CppAD::AD<CGScalar> AD;
      typedef CppAD::ADFun<CGScalar> ADFun;
      typedef ModelTpl<Scalar> Model;
      typedef DataTpl<Scalar> Data;
      typedef ModelTpl<AD> ADModel;
      typedef DataTpl<AD> ADData;
      typedef Eigen::Matrix<AD, Eigen::Dynamic, 1> ADVector;
      typedef typename ADModel::ConfigVectorType ADConfigVector;
      typedef typename ADModel::TangentVectorType ADTangentVector;
      typedef SE3Tpl<AD> ADSE3;
      typedef MotionTpl<AD> ADMotion;
      typedef ForceTpl<AD> ADForce;
      typedef InertiaTpl<AD> ADInertia;
      typedef Symmetric3Tpl<AD> ADSymmetric3;
      typedef Eigen::Matrix<AD, 6, 6> ADMatrix6;
      typedef Eigen::Matrix<AD, 6, 1> ADVector6;
      typedef Eigen::Matrix<AD, 3, 3> ADMatrix3;
      typedef Eigen::Matrix<AD, 3, 1> ADVector3;
      typedef SE3Tpl<Scalar> SE3;
      typedef InertiaTpl<Scalar> Inertia;
      typedef Eigen::Matrix<Scalar, 3, 3> Matrix3;
      typedef Eigen::Matrix<Scalar, 3, 1> Vector3;
      typedef CodeGenBatchScalarTraits<Scalar> Traits;

      LimbLanesGenerator(const Model & model, const int max_width, const LimbLanesAlgorithm algo)
      : model(model)
      , algo(algo)
      , layout(computeLimbLaneLayout(model, max_width, algo))
      {
        // re-framing of the lane joints: frame[j] maps the z axis to the joint axis
        frame.assign(model.joints.size(), Matrix3::Identity());
        Data data(model);
        forwardKinematics(model, data, neutral(model));
        for (JointIndex j = 1; j < static_cast<JointIndex>(model.njoints); ++j)
        {
          if (!layout.in_lanes[j])
            continue;
          bool pris, unbounded;
          isLimbLaneJoint(model.joints[j].shortname(), pris, unbounded);
          const Eigen::Matrix<Scalar, 6, 1> S = data.joints[j].S().matrix().col(0);
          Vector3 u = pris ? S.template head<3>() : S.template tail<3>();
          u.normalize();
          frame[j] = axisFrame(u);
        }

        for (JointIndex j = 1; j < static_cast<JointIndex>(model.njoints); ++j)
          if (!layout.in_lanes[j])
            torso.push_back(j);
        attach_index.assign(model.joints.size(), -1);
        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          for (int l = 0; l < G.n_units; ++l)
          {
            Unit u;
            u.group = static_cast<int>(g);
            u.lane = l;
            for (std::size_t k = 0; k < G.parent.size(); ++k)
              if (G.joints[static_cast<std::size_t>(l)][k] != 0)
              {
                u.nodes.push_back(static_cast<int>(k));
                if (G.parent[k] < 0)
                  u.root = G.joints[static_cast<std::size_t>(l)][k];
              }
            u.attach = model.parents[u.root];
            if (u.attach != 0 && attach_index[u.attach] < 0)
            {
              attach_index[u.attach] = static_cast<int>(attach.size());
              attach.push_back(u.attach);
            }
            u.index = static_cast<int>(units.size());
            if (u.attach != 0)
            {
              u.torso_index = static_cast<int>(torso_units.size());
              torso_units.push_back(u.index);
            }
            units.push_back(u);
          }
        }
        for (const JointIndex j : torso)
          torso_nv += model.joints[j].nv();
      }

      std::size_t numGroups() const
      {
        return layout.groups.size();
      }

      /// \brief Human-readable description of the lane groups.
      std::string description() const
      {
        std::ostringstream s;
        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          s << "group " << g << ": " << G.width << " lanes, " << G.parent.size() << " nodes, units";
          for (const Unit & u : units)
            if (u.group == static_cast<int>(g))
              s << " " << model.names[u.root] << " (" << u.nodes.size() << " joints, on "
                << model.names[u.attach] << ")";
          s << "\n";
        }
        s << "torso: " << torso.size() << " joints";
        return s.str();
      }

      /// \returns the C source, or an empty string if the model has no lane group.
      std::string generate(const std::string & function_name)
      {
        if (layout.groups.empty())
          return std::string();
        prefix = function_name + "_lanes_";
        kernels.str("");
        torso_functions.str("");
        hoisted.clear();
        std::ostringstream glue;
        switch (algo)
        {
        case LimbLanesAlgorithm::RNEA:
          glueRNEA(glue);
          break;
        case LimbLanesAlgorithm::ABA:
          glueABA(glue);
          break;
        case LimbLanesAlgorithm::CRBA:
          glueCRBA(glue);
          break;
        }
        const std::string T = Traits::typeName();
        std::ostringstream s;
        writeVectorMathPreamble<Scalar>(s);
        writeLanePreamble(s);
        if (!hoisted.empty())
          s << "\n"
               "#define CG_NA "
            << hoisted.size()
            << "\n"
               "#define CG_NP ((CG_NA + CGV_W - 1) / CGV_W * CGV_W)\n"
               "static inline void "
            << prefix << "sincos(" << T << " const * q, " << T << " * s, " << T
            << " * c)\n"
               "{\n"
               "   int j;\n"
               "#ifdef CGV_HAVE_MVEC\n"
               "   for (j = 0; j < CG_NP; j += CGV_W)\n"
               "   {\n"
               "      cgv_t a = *(cgv_u const *)(q + j);\n"
               "      *(cgv_u *)(s + j) = CGV_MVEC(sin)(a);\n"
               "      *(cgv_u *)(c + j) = CGV_MVEC(cos)(a);\n"
               "   }\n"
               "#else\n"
               "   for (j = 0; j < CG_NA; ++j)\n"
               "   {\n"
               "      s[j] = sin"
            << Traits::mathSuffix() << "(q[j]);\n      c[j] = cos" << Traits::mathSuffix()
            << "(q[j]);\n"
               "   }\n"
               "#endif\n"
               "}\n";
        s << kernels.str() << torso_functions.str() << "\nvoid " << function_name
          << "_forward_zero_lanes(" << T << " const * restrict x, " << T
          << " * restrict y)\n"
             "{\n";
        if (!hoisted.empty())
        {
          s << "   " << T << " cg_q[CG_NP], cg_s[CG_NP], cg_c[CG_NP];\n   int j;\n";
          for (std::size_t j = 0; j < hoisted.size(); ++j)
            s << "   cg_q[" << j << "] = x[" << hoisted[j] << "];\n";
          s << "   for (j = CG_NA; j < CG_NP; ++j)\n      cg_q[j] = 0;\n   " << prefix
            << "sincos(cg_q, cg_s, cg_c);\n";
        }
        else
          s << "   " << T << " * cg_s = 0, * cg_c = 0;\n";
        s << glue.str() << "}\n";
        return s.str();
      }

    protected:
      struct Unit
      {
        int group = -1, lane = -1, index = -1, torso_index = -1;
        JointIndex root = 0, attach = 0;
        /// \brief template nodes holding a joint in this lane
        std::vector<int> nodes;
      };

      /// \brief Slots of the model constants of a node of a lane group.
      enum Slot
      {
        SLOT_R = 0,
        SLOT_P = 9,
        SLOT_MASS = 12,
        SLOT_LEVER = 13,
        SLOT_ISYM = 16,
        SLOT_IMAT = 22,
        SLOT_ARMATURE = 43,
        SLOT_DYN = 44,
        SLOT_COUNT = 54
      };

      // SLOT_DYN: the dynamic parameters of the inertia, linear in the inertia: m, h = m c
      // (3), and the rotational inertia about the origin of the body frame (6, in the order
      // of Symmetric3).

      /// \brief Model constants of the nodes of a group, per lane. Those that differ between
      ///        lanes are parameters: inputs of the traced function after the n_in inputs.
      struct LaneTable
      {
        int W = 0, N = 0, n_params = 0;
        std::vector<Scalar> val; // [(k * SLOT_COUNT + s) * W + l]
        std::vector<int> pidx;   // [k * SLOT_COUNT + s], -1 for a constant
      };

      static Matrix3 axisFrame(const Vector3 & u)
      {
        Matrix3 F;
        int a = 0;
        for (int i = 1; i < 3; ++i)
          if (std::abs(u[i]) > std::abs(u[a]))
            a = i;
        Vector3 e0 = Vector3::Zero();
        if (std::abs(std::abs(u[a]) - Scalar(1)) <= Eigen::NumTraits<Scalar>::epsilon())
        {
          // principal axis: a signed permutation, which keeps the placements sparse
          Vector3 z = Vector3::Zero();
          z[a] = u[a] > 0 ? Scalar(1) : Scalar(-1);
          e0[(a + 1) % 3] = Scalar(1);
          F.col(2) = z;
        }
        else
        {
          int m = 0;
          for (int i = 1; i < 3; ++i)
            if (std::abs(u[i]) < std::abs(u[m]))
              m = i;
          Vector3 em = Vector3::Zero();
          em[m] = Scalar(1);
          e0 = u.cross(em).normalized();
          F.col(2) = u;
        }
        F.col(0) = e0;
        F.col(1) = F.col(2).cross(e0);
        return F;
      }

      LaneTable
      laneTable(const LimbLaneGroup & G, const std::vector<char> & used_slots, const bool aba)
      {
        LaneTable t;
        t.W = G.width;
        t.N = static_cast<int>(G.parent.size());
        t.val.assign(static_cast<std::size_t>(t.N * SLOT_COUNT * t.W), Scalar(0));
        t.pidx.assign(static_cast<std::size_t>(t.N * SLOT_COUNT), -1);
        for (int k = 0; k < t.N; ++k)
        {
          Scalar first_armature = Scalar(0);
          bool has_first = false;
          for (int l = 0; l < t.W; ++l)
          {
            const JointIndex j = G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
            Scalar e[SLOT_COUNT];
            std::fill(e, e + SLOT_COUNT, Scalar(0));
            if (j == 0)
            {
              e[SLOT_R + 0] = e[SLOT_R + 4] = e[SLOT_R + 8] = Scalar(1);
              e[SLOT_ARMATURE] = Scalar(-1); // set below
            }
            else
            {
              const int p = G.parent[static_cast<std::size_t>(k)];
              const Matrix3 Tp = p < 0 ? Matrix3::Identity() : frame[model.parents[j]];
              const SE3 Tj(frame[j], Vector3::Zero());
              const SE3 M = SE3(Tp, Vector3::Zero()).inverse() * model.jointPlacements[j] * Tj;
              const Inertia I = Tj.actInv(model.inertias[j]);
              for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                  e[SLOT_R + 3 * r + c] = M.rotation()(r, c);
              for (int r = 0; r < 3; ++r)
                e[SLOT_P + r] = M.translation()[r];
              e[SLOT_MASS] = I.mass();
              for (int r = 0; r < 3; ++r)
                e[SLOT_LEVER + r] = I.lever()[r];
              for (int r = 0; r < 6; ++r)
                e[SLOT_ISYM + r] = I.inertia().data()[r];
              const Eigen::Matrix<Scalar, 6, 6> Im = I.matrix();
              int i = SLOT_IMAT;
              for (int r = 0; r < 6; ++r)
                for (int c = r; c < 6; ++c)
                  e[i++] = Im(r, c);
              e[SLOT_ARMATURE] = model.armature[model.joints[j].idx_v()];
              const Eigen::Matrix<Scalar, 10, 1> dyn = I.toDynamicParameters();
              for (int r = 0; r < 10; ++r)
                e[SLOT_DYN + r] = dyn[r];
              if (!has_first)
              {
                first_armature = e[SLOT_ARMATURE];
                has_first = true;
              }
            }
            for (int s = 0; s < SLOT_COUNT; ++s)
              t.val[static_cast<std::size_t>((k * SLOT_COUNT + s) * t.W + l)] = e[s];
          }
          // Padding joints have no inertia: in the ABA, an armature of 1 keeps their joint
          // space inertia invertible. They otherwise take the armature of the other lanes.
          for (int l = 0; l < t.W; ++l)
          {
            Scalar & a =
              t.val[static_cast<std::size_t>((k * SLOT_COUNT + SLOT_ARMATURE) * t.W + l)];
            if (G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)] == 0)
              a = aba ? Scalar(1) : first_armature;
          }
          for (int s = 0; s < SLOT_COUNT; ++s)
          {
            if (!used_slots[static_cast<std::size_t>(s)])
              continue;
            const Scalar * v = &t.val[static_cast<std::size_t>((k * SLOT_COUNT + s) * t.W)];
            bool same = true;
            for (int l = 1; l < t.W; ++l)
              same = same && v[l] == v[0];
            if (!same)
              t.pidx[static_cast<std::size_t>(k * SLOT_COUNT + s)] = t.n_params++;
          }
        }
        return t;
      }

      /// \brief Traces a kernel of a lane group: holds the inputs and the model constants.
      struct KernelTrace
      {
        const LimbLaneGroup & G;
        const LaneTable & t;
        int n_in;
        ADVector X;

        KernelTrace(const LimbLaneGroup & G, const LaneTable & t, const int n_in)
        : G(G)
        , t(t)
        , n_in(n_in)
        {
          X = ADVector::Zero(n_in + t.n_params);
          for (int k = 0; k < t.N; ++k)
            for (int s = 0; s < SLOT_COUNT; ++s)
            {
              const int p = t.pidx[static_cast<std::size_t>(k * SLOT_COUNT + s)];
              if (p >= 0)
                X[n_in + p] = t.val[static_cast<std::size_t>((k * SLOT_COUNT + s) * t.W)];
            }
          CppAD::Independent(X);
        }

        AD c(const int k, const int s) const
        {
          const int p = t.pidx[static_cast<std::size_t>(k * SLOT_COUNT + s)];
          return p < 0 ? AD(t.val[static_cast<std::size_t>((k * SLOT_COUNT + s) * t.W)])
                       : X[n_in + p];
        }

        bool prismatic(const int k) const
        {
          return G.prismatic[static_cast<std::size_t>(k)] != 0;
        }

        /// \brief Index of the joint axis in a spatial vector.
        int axis(const int k) const
        {
          return prismatic(k) ? 2 : 5;
        }

        /// \brief Joint placement, from j0 = sin(q), j1 = cos(q) (revolute) or j0 = q
        ///        (prismatic).
        ADSE3 placement(const int k, const AD & j0, const AD & j1) const
        {
          ADMatrix3 R0;
          ADVector3 p;
          for (int r = 0; r < 3; ++r)
            for (int cc = 0; cc < 3; ++cc)
              R0(r, cc) = c(k, SLOT_R + 3 * r + cc);
          for (int r = 0; r < 3; ++r)
            p[r] = c(k, SLOT_P + r);
          if (prismatic(k))
            return ADSE3(R0, p + R0.col(2) * j0);
          ADMatrix3 Rz;
          Rz << j1, -j0, AD(0), j0, j1, AD(0), AD(0), AD(0), AD(1);
          return ADSE3(ADMatrix3(R0 * Rz), p);
        }

        ADMotion jointMotion(const int k, const AD & qd) const
        {
          ADMotion m(ADMotion::Zero());
          m.toVector()[axis(k)] = qd;
          return m;
        }

        ADInertia inertia(const int k) const
        {
          ADVector3 lever;
          typename ADSymmetric3::Vector6 I;
          for (int r = 0; r < 3; ++r)
            lever[r] = c(k, SLOT_LEVER + r);
          for (int r = 0; r < 6; ++r)
            I[r] = c(k, SLOT_ISYM + r);
          return ADInertia(c(k, SLOT_MASS), lever, ADSymmetric3(I));
        }

        /// \brief Dynamic parameters of the inertia (see SLOT_DYN).
        void dynamicParameters(const int k, AD & m, ADVector3 & h, ADMatrix3 & I) const
        {
          m = c(k, SLOT_DYN);
          for (int r = 0; r < 3; ++r)
            h[r] = c(k, SLOT_DYN + 1 + r);
          I(0, 0) = c(k, SLOT_DYN + 4);
          I(0, 1) = I(1, 0) = c(k, SLOT_DYN + 5);
          I(1, 1) = c(k, SLOT_DYN + 6);
          I(0, 2) = I(2, 0) = c(k, SLOT_DYN + 7);
          I(1, 2) = I(2, 1) = c(k, SLOT_DYN + 8);
          I(2, 2) = c(k, SLOT_DYN + 9);
        }

        ADMatrix6 inertiaMatrix(const int k) const
        {
          ADMatrix6 m;
          int i = SLOT_IMAT;
          for (int r = 0; r < 6; ++r)
            for (int cc = r; cc < 6; ++cc)
              m(r, cc) = m(cc, r) = c(k, i++);
          return m;
        }
      };

      static void symmetrize(ADMatrix6 & m)
      {
        for (int r = 0; r < 6; ++r)
          for (int c = 0; c < r; ++c)
            m(r, c) = m(c, r);
      }

      static ADMatrix6 symFromUpper(const ADVector & X, const Eigen::Index offset)
      {
        ADMatrix6 m;
        Eigen::Index i = offset;
        for (int r = 0; r < 6; ++r)
          for (int c = r; c < 6; ++c)
            m(r, c) = m(c, r) = X[i++];
        return m;
      }

      static std::vector<char> slots(const std::vector<int> & list)
      {
        std::vector<char> used(SLOT_COUNT, 0);
        for (const int s : list)
          used[static_cast<std::size_t>(s)] = 1;
        return used;
      }

      static std::vector<char> placementSlots(std::vector<char> used)
      {
        for (int s = SLOT_R; s < SLOT_P + 3; ++s)
          used[static_cast<std::size_t>(s)] = 1;
        return used;
      }

      static std::unique_ptr<ADFun> finish(ADVector & X, ADVector & Y)
      {
        std::unique_ptr<ADFun> fun(new ADFun());
        fun->Dependent(X, Y);
        fun->optimize("no_compare_op");
        return fun;
      }

      // ---------------------------------------------------------------------------------------
      // Kernels of the lane groups

      /// RNEA: inputs v_att(6), a_att(6), per node j0, j1, qd, qdd;
      ///       outputs per node tau, then the force on the attachment body (6).
      std::unique_ptr<ADFun> traceRNEA(const LimbLaneGroup & G, const LaneTable & t)
      {
        const int N = t.N;
        KernelTrace K(G, t, 12 + 4 * N);
        const ADVector & X = K.X;
        const ADMotion v_att(ADVector6(X.template segment<6>(0))),
          a_att(ADVector6(X.template segment<6>(6)));
        std::vector<ADSE3> M(static_cast<std::size_t>(N));
        std::vector<ADMotion> v(static_cast<std::size_t>(N)), a(static_cast<std::size_t>(N));
        std::vector<ADForce> f(static_cast<std::size_t>(N));
        for (int k = 0; k < N; ++k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          const int p = G.parent[k_];
          const ADMotion & vp = p < 0 ? v_att : v[static_cast<std::size_t>(p)];
          const ADMotion & ap = p < 0 ? a_att : a[static_cast<std::size_t>(p)];
          const AD &j0 = X[12 + 4 * k], &j1 = X[13 + 4 * k], &qd = X[14 + 4 * k],
                   &qdd = X[15 + 4 * k];
          M[k_] = K.placement(k, j0, j1);
          const ADMotion vJ = K.jointMotion(k, qd);
          v[k_] = M[k_].actInv(vp) + vJ;
          a[k_] = M[k_].actInv(ap) + K.jointMotion(k, qdd) + v[k_].cross(vJ);
          const ADInertia I = K.inertia(k);
          f[k_] = I * a[k_] + v[k_].cross(I * v[k_]);
        }
        ADVector Y(N + 6);
        ADForce f_att(ADForce::Zero());
        for (int k = N - 1; k >= 0; --k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          Y[k] = f[k_].toVector()[K.axis(k)] + K.c(k, SLOT_ARMATURE) * X[15 + 4 * k];
          const int p = G.parent[k_];
          (p < 0 ? f_att : f[static_cast<std::size_t>(p)]) += M[k_].act(f[k_]);
        }
        Y.template tail<6>() = f_att.toVector();
        return finish(K.X, Y);
      }

      /// ABA, first part (passes 1 and 2): inputs v_att(6), per node j0, j1, qd, tau;
      /// outputs the articulated inertia (21, upper triangle) and bias force (6) on the
      /// attachment body, then per node UDinv(6), Dinv u, c(6).
      std::unique_ptr<ADFun> traceABA1(const LimbLaneGroup & G, const LaneTable & t)
      {
        const int N = t.N;
        KernelTrace K(G, t, 6 + 4 * N);
        const ADVector & X = K.X;
        const ADMotion v_att(ADVector6(X.template segment<6>(0)));
        std::vector<ADSE3> M(static_cast<std::size_t>(N));
        std::vector<ADMotion> v(static_cast<std::size_t>(N)), cb(static_cast<std::size_t>(N));
        std::vector<ADMatrix6> Ia(static_cast<std::size_t>(N));
        std::vector<ADVector6> pA(static_cast<std::size_t>(N));
        for (int k = 0; k < N; ++k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          const int p = G.parent[k_];
          const ADMotion & vp = p < 0 ? v_att : v[static_cast<std::size_t>(p)];
          M[k_] = K.placement(k, X[6 + 4 * k], X[7 + 4 * k]);
          const ADMotion vJ = K.jointMotion(k, X[8 + 4 * k]);
          v[k_] = M[k_].actInv(vp) + vJ;
          cb[k_] = v[k_].cross(vJ);
          Ia[k_] = K.inertiaMatrix(k);
          const ADForce h(ADVector6(Ia[k_] * v[k_].toVector()));
          pA[k_] = v[k_].cross(h).toVector();
        }
        ADVector Y(27 + 13 * N);
        ADMatrix6 Ia_att(ADMatrix6::Zero());
        ADVector6 pa_att(ADVector6::Zero());
        for (int k = N - 1; k >= 0; --k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          const int ax = K.axis(k);
          symmetrize(Ia[k_]);
          const AD u = X[9 + 4 * k] - pA[k_][ax];
          const ADVector6 U = Ia[k_].col(ax);
          const AD Dinv = AD(1) / (U[ax] + K.c(k, SLOT_ARMATURE));
          const ADVector6 UDinv = U * Dinv;
          ADMatrix6 IaA = Ia[k_] - UDinv * U.transpose();
          symmetrize(IaA);
          const ADVector6 pa = pA[k_] + IaA * cb[k_].toVector() + UDinv * u;
          Y.template segment<6>(27 + 13 * k) = UDinv;
          Y[27 + 13 * k + 6] = Dinv * u;
          Y.template segment<6>(27 + 13 * k + 7) = cb[k_].toVector();
          const int p = G.parent[k_];
          ADMatrix6 & Ip = p < 0 ? Ia_att : Ia[static_cast<std::size_t>(p)];
          impl::internal::SE3actOn<AD>::addTo(M[k_], IaA, Ip);
          symmetrize(Ip);
          (p < 0 ? pa_att : pA[static_cast<std::size_t>(p)]) += M[k_].act(ADForce(pa)).toVector();
        }
        int i = 0;
        for (int r = 0; r < 6; ++r)
          for (int c = r; c < 6; ++c)
            Y[i++] = Ia_att(r, c);
        Y.template segment<6>(21) = pa_att;
        return finish(K.X, Y);
      }

      /// ABA, second part (pass 3): inputs a_att(6), per node j0, j1, then per node the 13
      /// outputs of the first part; outputs ddq per node.
      std::unique_ptr<ADFun> traceABA2(const LimbLaneGroup & G, const LaneTable & t)
      {
        const int N = t.N;
        KernelTrace K(G, t, 6 + 15 * N);
        const ADVector & X = K.X;
        const ADMotion a_att(ADVector6(X.template segment<6>(0)));
        std::vector<ADMotion> a(static_cast<std::size_t>(N));
        ADVector Y(N);
        for (int k = 0; k < N; ++k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          const int p = G.parent[k_];
          const int o = 6 + 2 * N + 13 * k;
          const ADSE3 M = K.placement(k, X[6 + 2 * k], X[7 + 2 * k]);
          a[k_] = M.actInv(p < 0 ? a_att : a[static_cast<std::size_t>(p)])
                  + ADMotion(ADVector6(X.template segment<6>(o + 7)));
          const AD qdd = X[o + 6] - X.template segment<6>(o).dot(a[k_].toVector());
          a[k_] += K.jointMotion(k, qdd);
          Y[k] = qdd;
        }
        return finish(K.X, Y);
      }

      /// \brief Pairs (a, b) of nodes of a group, with a an ancestor of b or b itself: the
      ///        entries of the mass matrix computed by the CRBA kernel.
      static std::vector<std::pair<int, int>> crbaPairs(const LimbLaneGroup & G)
      {
        std::vector<std::pair<int, int>> pairs;
        for (int b = 0; b < static_cast<int>(G.parent.size()); ++b)
          for (int a = b; a >= 0; a = G.parent[static_cast<std::size_t>(a)])
            pairs.emplace_back(a, b);
        return pairs;
      }

      /// \brief Inertia in the linear form of its dynamic parameters: mass m, first moment
      ///        h = m c and rotational inertia I about the origin. Composite inertias are
      ///        then plain sums, without the division of InertiaTpl::operator+=.
      struct DynamicInertia
      {
        AD m;
        ADVector3 h;
        ADMatrix3 I;

        /// \brief this += M.act(Y)
        void addAct(const ADSE3 & M, const DynamicInertia & Y)
        {
          const ADMatrix3 & R = M.rotation();
          const ADVector3 & p = M.translation();
          const ADVector3 hr = R * Y.h;
          m += Y.m;
          h += hr + Y.m * p;
          // R I R^T - [R h]x [p]x - [p]x [R h]x - m [p]x^2, upper triangle
          const ADMatrix3 RI = R * Y.I;
          const AD d = AD(2) * hr.dot(p) + Y.m * p.dot(p);
          for (int r = 0; r < 3; ++r)
            for (int c = r; c < 3; ++c)
            {
              AD v = RI.row(r).dot(R.row(c)) - p[r] * hr[c] - hr[r] * p[c] - Y.m * p[r] * p[c];
              if (r == c)
                v += d;
              I(r, c) += v;
              if (r != c)
                I(c, r) = I(r, c);
            }
        }

        /// \brief Y S, for the joint axis z
        ADForce column(const bool prismatic) const
        {
          ADForce F;
          if (prismatic)
          {
            F.linear() << AD(0), AD(0), m;
            F.angular() << h[1], -h[0], AD(0);
          }
          else
          {
            F.linear() << -h[1], h[0], AD(0);
            F.angular() = I.col(2);
          }
          return F;
        }
      };

      /// CRBA: inputs per node j0, j1; outputs the entries of crbaPairs, the first moment (3)
      /// and the rotational inertia (6, Symmetric3 order) of the composite inertia on the
      /// attachment body, then per node the column Ycrb S of the node expressed on the
      /// attachment body (6).
      std::unique_ptr<ADFun> traceCRBA(const LimbLaneGroup & G, const LaneTable & t)
      {
        const int N = t.N;
        KernelTrace K(G, t, 2 * N);
        const ADVector & X = K.X;
        const std::vector<std::pair<int, int>> pairs = crbaPairs(G);
        const int P = static_cast<int>(pairs.size());
        auto pairIndex = [&pairs](const int a, const int b) {
          return static_cast<int>(
            std::find(pairs.begin(), pairs.end(), std::make_pair(a, b)) - pairs.begin());
        };
        std::vector<ADSE3> M(static_cast<std::size_t>(N));
        std::vector<DynamicInertia> Yc(static_cast<std::size_t>(N));
        for (int k = 0; k < N; ++k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          M[k_] = K.placement(k, X[2 * k], X[2 * k + 1]);
          K.dynamicParameters(k, Yc[k_].m, Yc[k_].h, Yc[k_].I);
        }
        ADVector Y(P + 9 + 6 * N);
        DynamicInertia Y_att;
        Y_att.m = AD(0);
        Y_att.h.setZero();
        Y_att.I.setZero();
        for (int k = N - 1; k >= 0; --k)
        {
          const std::size_t k_ = static_cast<std::size_t>(k);
          ADForce F = Yc[k_].column(K.prismatic(k));
          Y[pairIndex(k, k)] = F.toVector()[K.axis(k)] + K.c(k, SLOT_ARMATURE);
          int a = k;
          while (G.parent[static_cast<std::size_t>(a)] >= 0)
          {
            F = M[static_cast<std::size_t>(a)].act(F);
            a = G.parent[static_cast<std::size_t>(a)];
            Y[pairIndex(a, k)] = F.toVector()[K.axis(a)];
          }
          F = M[static_cast<std::size_t>(a)].act(F);
          Y.template segment<6>(P + 9 + 6 * k) = F.toVector();
          const int p = G.parent[k_];
          (p < 0 ? Y_att : Yc[static_cast<std::size_t>(p)]).addAct(M[k_], Yc[k_]);
        }
        Y.template segment<3>(P) = Y_att.h;
        Y[P + 3] = Y_att.I(0, 0);
        Y[P + 4] = Y_att.I(0, 1);
        Y[P + 5] = Y_att.I(1, 1);
        Y[P + 6] = Y_att.I(0, 2);
        Y[P + 7] = Y_att.I(1, 2);
        Y[P + 8] = Y_att.I(2, 2);
        return finish(K.X, Y);
      }

      // ---------------------------------------------------------------------------------------
      // C source

      std::string num(const Scalar d) const
      {
        std::ostringstream s;
        s.precision(std::numeric_limits<Scalar>::max_digits10);
        s << d;
        std::string r = s.str();
        if (r.find_first_of(".eEn") == std::string::npos)
          r += ".";
        return r + Traits::literalSuffix();
      }

      static std::string vecType(const int W)
      {
        return "cgl" + std::to_string(W) + "_t";
      }

      void writeLanePreamble(std::ostream & s) const
      {
        const std::string T = Traits::typeName(), sfx = Traits::mathSuffix();
        std::vector<int> widths;
        for (const LimbLaneGroup & G : layout.groups)
          if (std::find(widths.begin(), widths.end(), G.width) == widths.end())
            widths.push_back(G.width);
        for (const int W : widths)
        {
          const int bytes = W * static_cast<int>(sizeof(Scalar));
          const std::string V = vecType(W), P = "cgl" + std::to_string(W) + "_",
                            Ws = std::to_string(W);
          s << "\ntypedef " << T << " " << V << " __attribute__((vector_size(" << bytes
            << ")));\n"
               "static inline "
            << V << " " << P << "set1(" << T << " a) { return (" << V << "){0} + a; }\n";
          std::string cond, isa;
          if (bytes == 16)
            cond = "1", isa = "b";
          else if (bytes == 32)
            cond = "defined(__AVX2__)", isa = "d";
          else if (bytes == 64)
            cond = "defined(__AVX512F__)", isa = "e";
          const std::string lanewise = "static inline " + V + " " + P + "sin(" + V + " a) { " + V
                                       + " r; int l; for (l = 0; l < " + Ws + "; ++l) r[l] = sin"
                                       + sfx + "(a[l]); return r; }\n" + "static inline " + V + " "
                                       + P + "cos(" + V + " a) { " + V
                                       + " r; int l; for (l = 0; l < " + Ws + "; ++l) r[l] = cos"
                                       + sfx + "(a[l]); return r; }\n";
          if (cond.empty())
          {
            s << lanewise;
            continue;
          }
          auto mvec = [&](const std::string & i) {
            const std::string sin_name = "_ZGV" + i + "N" + Ws + "v_sin" + sfx,
                              cos_name = "_ZGV" + i + "N" + Ws + "v_cos" + sfx;
            return "extern " + V + " " + sin_name + "(" + V + ");\nextern " + V + " " + cos_name
                   + "(" + V + ");\nstatic inline " + V + " " + P + "sin(" + V + " a) { return "
                   + sin_name + "(a); }\nstatic inline " + V + " " + P + "cos(" + V
                   + " a) { return " + cos_name + "(a); }\n";
          };
          s << "#if defined(CGV_HAVE_MVEC) && " << cond << "\n" << mvec(isa);
          if (bytes == 32)
            s << "#elif defined(CGV_HAVE_MVEC) && defined(__AVX__)\n" << mvec("c");
          s << "#else\n" << lanewise << "#endif\n";
        }
      }

      /// \brief Replaces the indexed accesses name[k] (name: x or y) by f(name, k), unless
      ///        f returns an empty string.
      static std::string renameIndexed(
        const std::string & body, const std::function<std::string(char, std::size_t)> & f)
      {
        std::string out;
        out.reserve(body.size());
        for (std::size_t k = 0; k < body.size();)
        {
          const char c = body[k];
          const bool start =
            k == 0
            || !(std::isalnum(static_cast<unsigned char>(body[k - 1])) || body[k - 1] == '_');
          if (start && (c == 'x' || c == 'y') && k + 1 < body.size() && body[k + 1] == '[')
          {
            std::size_t e = k + 2;
            while (e < body.size() && std::isdigit(static_cast<unsigned char>(body[e])))
              ++e;
            if (e > k + 2 && e < body.size() && body[e] == ']')
            {
              const std::string r = f(c, std::stoul(body.substr(k + 2, e - k - 2)));
              if (!r.empty())
              {
                out += r;
                k = e + 1;
                continue;
              }
            }
          }
          out += c;
          ++k;
        }
        return out;
      }

      /// \brief Writes a kernel as an inline function on vectors of W Scalar, whose
      ///        parameters are read from a static table.
      void writeKernel(ADFun & fun, const int n_in, const LaneTable & t, const std::string & name)
      {
        std::size_t n_tmp = 0;
        const std::string body = printForwardZeroBody(fun, n_tmp);
        std::string vbody;
        for (std::size_t start = 0; start < body.size();)
        {
          const std::size_t end = body.find(';', start);
          if (end == std::string::npos)
            break;
          if (!rewriteBatchStatement(
                body.substr(start, end - start), Traits::literalSuffix(), vbody))
            throw std::runtime_error("limb lanes: unsupported statement in " + name);
          start = end + 1;
        }
        const std::string V = vecType(t.W), P = "cgl" + std::to_string(t.W) + "_";
        vbody = renameIndexed(vbody, [&](const char c, const std::size_t k) -> std::string {
          if (c == 'x' && static_cast<int>(k) >= n_in)
            return name + "_p[" + std::to_string(static_cast<int>(k) - n_in) + "]";
          return std::string();
        });
        std::string out;
        const std::string set1 = "cgv_set1(";
        for (std::size_t k = 0; k < vbody.size();)
        {
          if (vbody.compare(k, set1.size(), set1) == 0)
          {
            out += P + "set1(";
            k += set1.size();
          }
          else if (vbody.compare(k, 4, "cgv_") == 0)
            throw std::runtime_error("limb lanes: unsupported math function in " + name);
          else
            out += vbody[k++];
        }
        // parameters: the lane values of the model constants that differ between lanes
        std::vector<std::vector<Scalar>> params(static_cast<std::size_t>(t.n_params));
        for (int k = 0; k < t.N; ++k)
          for (int s = 0; s < SLOT_COUNT; ++s)
          {
            const int p = t.pidx[static_cast<std::size_t>(k * SLOT_COUNT + s)];
            if (p >= 0)
              params[static_cast<std::size_t>(p)].assign(
                t.val.begin() + (k * SLOT_COUNT + s) * t.W,
                t.val.begin() + (k * SLOT_COUNT + s + 1) * t.W);
          }
        kernels << "\nstatic const " << V << " " << name << "_p[" << std::max(1, t.n_params)
                << "] = {";
        if (params.empty())
          kernels << "{0}";
        for (const std::vector<Scalar> & p : params)
        {
          kernels << "{";
          for (std::size_t l = 0; l < p.size(); ++l)
            kernels << (l ? ", " : "") << num(p[l]);
          kernels << "},";
        }
        kernels << "};\n"
                << "static inline __attribute__((always_inline)) void " << name << "(const " << V
                << " * restrict x, " << V << " * restrict y)\n{\n   " << V << " v[" << n_tmp
                << "];\n"
                << out << "}\n";
      }

      ///
      /// \brief Writes a scalar torso function
      ///   name(x, e, y, ta, cg_s, cg_c)
      /// of the inputs x (the first nx inputs of fun) and e (the next ones): the sine and
      /// cosine of the inputs are read from cg_s and cg_c, and output k is written to
      /// output(k).
      ///
      void writeTorso(
        ADFun & fun,
        const std::size_t nx,
        const std::string & name,
        const std::function<std::string(std::size_t)> & output)
      {
        std::size_t n_tmp = 0;
        const std::size_t n_hoisted = hoisted.size();
        std::string body = replaceInputTrigonometry(printForwardZeroBody(fun, n_tmp), hoisted);
        for (std::size_t j = n_hoisted; j < hoisted.size(); ++j)
          if (hoisted[j] >= nx)
            throw std::runtime_error("limb lanes: trigonometry of an intermediate input");
        body = renameIndexed(body, [&](const char c, const std::size_t k) -> std::string {
          if (c == 'x')
            return k >= nx ? "e[" + std::to_string(k - nx) + "]" : std::string();
          return output(k);
        });
        const std::string T = Traits::typeName();
        torso_functions << "\nstatic inline __attribute__((always_inline)) void " << name << "("
                        << T << " const * restrict x, " << T << " * restrict e, " << T
                        << " * restrict y, " << T << " * restrict ta, " << T
                        << " const * restrict cg_s, " << T << " const * restrict cg_c)\n{\n   " << T
                        << " v[" << n_tmp
                        << "];\n   (void)x; (void)e; (void)y; (void)ta; (void)cg_s; (void)cg_c;\n"
                        << body << "}\n";
      }

      /// \brief "(cglW_t){f(0), ..., f(W - 1)}"
      std::string
      laneVector(const LimbLaneGroup & G, const std::function<std::string(int)> & f) const
      {
        std::string s = "(" + vecType(G.width) + "){";
        for (int l = 0; l < G.width; ++l)
          s += (l ? ", " : "") + f(l);
        return s + "}";
      }

      /// \brief Writes the sine and cosine of the revolute joints of group g (arrays
      ///        gs<g>, gc<g>) and returns, per node, the expressions of the inputs j0, j1.
      std::vector<std::pair<std::string, std::string>>
      writeJointInputs(std::ostream & s, const std::size_t g) const
      {
        const LimbLaneGroup & G = layout.groups[g];
        const std::string gs = std::to_string(g), V = vecType(G.width),
                          P = "cgl" + std::to_string(G.width) + "_";
        const std::size_t N = G.parent.size();
        std::vector<std::pair<std::string, std::string>> res(N);
        s << "   " << V << " gs" << gs << "[" << N << "], gc" << gs << "[" << N << "];\n";
        for (std::size_t k = 0; k < N; ++k)
        {
          const std::string sk = "gs" + gs + "[" + std::to_string(k) + "]",
                            ck = "gc" + gs + "[" + std::to_string(k) + "]";
          if (G.prismatic[k])
          {
            res[k].first = laneVector(G, [&](const int l) -> std::string {
              const JointIndex j = G.joints[static_cast<std::size_t>(l)][k];
              return j == 0 ? num(0) : "x[" + std::to_string(model.joints[j].idx_q()) + "]";
            });
            res[k].second = laneVector(G, [&](int) { return num(0); });
            continue;
          }
          bool bounded = false, unbounded = false;
          for (int l = 0; l < G.width; ++l)
          {
            const JointIndex j = G.joints[static_cast<std::size_t>(l)][k];
            if (j == 0)
              continue;
            (model.joints[j].nq() == 2 ? unbounded : bounded) = true;
          }
          if (bounded || !unbounded)
          {
            s << "   {\n      const " << V << " q = "
              << laneVector(
                   G,
                   [&](const int l) -> std::string {
                     const JointIndex j = G.joints[static_cast<std::size_t>(l)][k];
                     return j == 0 || model.joints[j].nq() == 2
                              ? num(0)
                              : "x[" + std::to_string(model.joints[j].idx_q()) + "]";
                   })
              << ";\n      " << sk << " = " << P << "sin(q);\n      " << ck << " = " << P
              << "cos(q);\n   }\n";
          }
          if (!unbounded)
          {
            res[k] = std::make_pair(sk, ck);
            continue;
          }
          // unbounded revolute joints: q = (cos, sin)
          auto lane = [&](const int l, const bool sine) -> std::string {
            const JointIndex j = G.joints[static_cast<std::size_t>(l)][k];
            if (j != 0 && model.joints[j].nq() == 2)
              return "x[" + std::to_string(model.joints[j].idx_q() + (sine ? 1 : 0)) + "]";
            if (!bounded)
              return num(sine ? 0 : 1);
            return (sine ? sk : ck) + "[" + std::to_string(l) + "]";
          };
          res[k].first = laneVector(G, [&](const int l) { return lane(l, true); });
          res[k].second = laneVector(G, [&](const int l) { return lane(l, false); });
        }
        return res;
      }

      /// \brief Expression of a joint input (offset in x of the vector) of node k in lane l.
      std::string tangentInput(
        const LimbLaneGroup & G, const int l, const std::size_t k, const int offset) const
      {
        const JointIndex j = G.joints[static_cast<std::size_t>(l)][k];
        return j == 0 ? num(0) : "x[" + std::to_string(offset + model.joints[j].idx_v()) + "]";
      }

      const Unit * unitOfLane(const std::size_t g, const int l) const
      {
        for (const Unit & u : units)
          if (u.group == static_cast<int>(g) && u.lane == l)
            return &u;
        return nullptr;
      }

      /// \brief Torso joints in reverse order, and the joints visited by the visitors.
      template<typename Step, typename Args>
      void runTorso(
        const ADModel & ad_model, ADData & ad_data, const Args & args, const bool forward) const
      {
        if (forward)
          for (const JointIndex j : torso)
            Step::run(ad_model.joints[j], ad_data.joints[j], args);
        else
          for (std::size_t i = torso.size(); i-- > 0;)
            Step::run(ad_model.joints[torso[i]], ad_data.joints[torso[i]], args);
      }

      ADVector
      startTorso(const ADModel & ad_model, const Eigen::Index nx, const Eigen::Index ne) const
      {
        ADVector X = ADVector::Zero(nx + ne);
        X.head(model.nq) = neutral(ad_model);
        CppAD::Independent(X);
        return X;
      }

      // ---------------------------------------------------------------------------------------
      // RNEA

      void glueRNEA(std::ostream & s)
      {
        const int nq = model.nq, nv = model.nv;
        const std::size_t na = attach.size(), nt = torso.size(), nu = torso_units.size();
        const Eigen::Matrix<Scalar, 6, 1> minus_g = -model.gravity.toVector();
        const std::string T = Traits::typeName();
        typedef typename ADModel::ConfigVectorType Q;
        typedef typename ADModel::TangentVectorType V;
        const ADModel ad_model = model.template cast<AD>();

        if (nt > 0)
        {
          typedef impl::RneaForwardStep<AD, 0, JointCollectionDefaultTpl, Q, V, V> Pass1;
          typedef impl::RneaBackwardStep<AD, 0, JointCollectionDefaultTpl> Pass2;
          const Eigen::Index nx = nq + 2 * nv;
          {
            // forward: v and a_gf of the attachment bodies, f of the torso joints
            ADData ad_data(ad_model);
            ADVector X = startTorso(ad_model, nx, 0);
            const Q q = X.head(nq);
            const V v = X.segment(nq, nv), a = X.segment(nq + nv, nv);
            ad_data.v[0].setZero();
            ad_data.a_gf[0] = -ad_model.gravity;
            runTorso<Pass1>(
              ad_model, ad_data, typename Pass1::ArgsType(ad_model, ad_data, q, v, a), true);
            ADVector Y(12 * na + 6 * nt);
            for (std::size_t i = 0; i < na; ++i)
            {
              Y.template segment<6>(12 * i) = ad_data.v[attach[i]].toVector();
              Y.template segment<6>(12 * i + 6) = ad_data.a_gf[attach[i]].toVector();
            }
            for (std::size_t i = 0; i < nt; ++i)
              Y.template segment<6>(12 * na + 6 * i) = ad_data.f[torso[i]].toVector();
            std::unique_ptr<ADFun> fun = finish(X, Y);
            writeTorso(*fun, static_cast<std::size_t>(nx), prefix + "tf", [&](const std::size_t k) {
              return k < 12 * na ? "ta[" + std::to_string(k) + "]"
                                 : "e[" + std::to_string(k - 12 * na) + "]";
            });
          }
          {
            // backward, with e = [f of the torso joints, forces of the units]
            ADData ad_data(ad_model);
            ADVector X = startTorso(ad_model, nx, static_cast<Eigen::Index>(6 * (nt + nu)));
            const Q q = X.head(nq);
            const V v = X.segment(nq, nv), a = X.segment(nq + nv, nv);
            ad_data.v[0].setZero();
            ad_data.a_gf[0] = -ad_model.gravity;
            runTorso<Pass1>(
              ad_model, ad_data, typename Pass1::ArgsType(ad_model, ad_data, q, v, a), true);
            for (std::size_t i = 0; i < nt; ++i)
              ad_data.f[torso[i]] = ADForce(ADVector6(X.template segment<6>(nx + 6 * i)));
            for (std::size_t i = 0; i < nu; ++i)
              ad_data.f[units[static_cast<std::size_t>(torso_units[i])].attach] +=
                ADForce(ADVector6(X.template segment<6>(nx + 6 * (nt + i))));
            ad_data.tau.setZero();
            runTorso<Pass2>(ad_model, ad_data, typename Pass2::ArgsType(ad_model, ad_data), false);
            std::vector<int> out;
            ADVector Y(torso_nv);
            Eigen::Index o = 0;
            for (const JointIndex j : torso)
              for (int r = 0; r < model.joints[j].nv(); ++r)
              {
                const int iv = model.joints[j].idx_v() + r;
                Y[o++] = ad_data.tau[iv] + ad_model.armature[iv] * a[iv];
                out.push_back(iv);
              }
            std::unique_ptr<ADFun> fun = finish(X, Y);
            writeTorso(*fun, static_cast<std::size_t>(nx), prefix + "tb", [&](const std::size_t k) {
              return "y[" + std::to_string(out[k]) + "]";
            });
          }
          s << "   " << T << " ta[" << 12 * na + 1 << "], e[" << 6 * (nt + nu) + 1 << "];\n   "
            << prefix << "tf(x, e, y, ta, cg_s, cg_c);\n";
        }

        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          const LaneTable t = laneTable(
            G,
            placementSlots(slots(
              {SLOT_MASS, SLOT_LEVER, SLOT_LEVER + 1, SLOT_LEVER + 2, SLOT_ISYM, SLOT_ISYM + 1,
               SLOT_ISYM + 2, SLOT_ISYM + 3, SLOT_ISYM + 4, SLOT_ISYM + 5, SLOT_ARMATURE})),
            false);
          const std::string name = prefix + "g" + std::to_string(g), gs = std::to_string(g);
          std::unique_ptr<ADFun> fun = traceRNEA(G, t);
          const int N = t.N, n_in = 12 + 4 * N;
          writeKernel(*fun, n_in, t, name);
          const std::string V = vecType(G.width);
          const std::vector<std::pair<std::string, std::string>> jin = writeJointInputs(s, g);
          s << "   " << V << " gi" << gs << "[" << n_in << "], go" << gs << "[" << N + 6 << "];\n";
          for (int i = 0; i < 12; ++i)
            s << "   gi" << gs << "[" << i << "] = "
              << laneVector(
                   G,
                   [&](const int l) -> std::string {
                     const Unit * u = unitOfLane(g, l);
                     if (u && u->attach != 0)
                       return "ta[" + std::to_string(12 * attach_index[u->attach] + i) + "]";
                     return i < 6 ? num(0) : num(minus_g[i - 6]);
                   })
              << ";\n";
          for (int k = 0; k < N; ++k)
          {
            const std::size_t k_ = static_cast<std::size_t>(k);
            s << "   gi" << gs << "[" << 12 + 4 * k << "] = " << jin[k_].first << ";\n   gi" << gs
              << "[" << 13 + 4 * k << "] = " << jin[k_].second << ";\n   gi" << gs << "["
              << 14 + 4 * k
              << "] = " << laneVector(G, [&](const int l) { return tangentInput(G, l, k_, nq); })
              << ";\n   gi" << gs << "[" << 15 + 4 * k << "] = "
              << laneVector(G, [&](const int l) { return tangentInput(G, l, k_, nq + nv); })
              << ";\n";
          }
          s << "   " << name << "(gi" << gs << ", go" << gs << ");\n";
          for (int l = 0; l < G.n_units; ++l)
          {
            for (int k = 0; k < N; ++k)
            {
              const JointIndex j =
                G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
              if (j != 0)
                s << "   y[" << model.joints[j].idx_v() << "] = go" << gs << "[" << k << "][" << l
                  << "];\n";
            }
            const Unit * u = unitOfLane(g, l);
            if (u->attach != 0)
              for (int i = 0; i < 6; ++i)
                s << "   e["
                  << 6 * (nt + static_cast<std::size_t>(u->torso_index))
                       + static_cast<std::size_t>(i)
                  << "] = go" << gs << "[" << N + i << "][" << l << "];\n";
          }
        }
        if (nt > 0)
          s << "   " << prefix << "tb(x, e, y, ta, cg_s, cg_c);\n";
      }

      // ---------------------------------------------------------------------------------------
      // ABA

      void glueABA(std::ostream & s)
      {
        const int nq = model.nq, nv = model.nv;
        const std::size_t na = attach.size(), nt = torso.size(), nu = torso_units.size();
        const Eigen::Matrix<Scalar, 6, 1> minus_g = -model.gravity.toVector();
        const std::string T = Traits::typeName();
        typedef typename ADModel::ConfigVectorType Q;
        typedef typename ADModel::TangentVectorType V;
        const ADModel ad_model = model.template cast<AD>();
        const Eigen::Index nx = nq + 2 * nv;

        if (nt > 0)
        {
          typedef impl::AbaLocalConventionForwardStep1<AD, 0, JointCollectionDefaultTpl, Q, V>
            Pass1;
          typedef impl::AbaLocalConventionBackwardStep<AD, 0, JointCollectionDefaultTpl> Pass2;
          typedef impl::AbaLocalConventionForwardStep2<AD, 0, JointCollectionDefaultTpl> Pass3;
          {
            // pass 1: v of the attachment bodies, f and c of the torso joints
            ADData ad_data(ad_model);
            ADVector X = startTorso(ad_model, nx, 0);
            const Q q = X.head(nq);
            const V v = X.segment(nq, nv);
            ad_data.v[0].setZero();
            runTorso<Pass1>(
              ad_model, ad_data, typename Pass1::ArgsType(ad_model, ad_data, q, v), true);
            ADVector Y(6 * na + 12 * nt);
            for (std::size_t i = 0; i < na; ++i)
              Y.template segment<6>(6 * i) = ad_data.v[attach[i]].toVector();
            for (std::size_t i = 0; i < nt; ++i)
            {
              Y.template segment<6>(6 * na + 12 * i) = ad_data.f[torso[i]].toVector();
              Y.template segment<6>(6 * na + 12 * i + 6) = ad_data.a_gf[torso[i]].toVector();
            }
            std::unique_ptr<ADFun> fun = finish(X, Y);
            writeTorso(*fun, static_cast<std::size_t>(nx), prefix + "t1", [&](const std::size_t k) {
              return k < 6 * na ? "ta[" + std::to_string(k) + "]"
                                : "e[" + std::to_string(k - 6 * na) + "]";
            });
          }
          {
            // passes 2 and 3, with e = [f and c of the torso joints, Ia and pa of the units]
            ADData ad_data(ad_model);
            ADVector X = startTorso(ad_model, nx, static_cast<Eigen::Index>(12 * nt + 27 * nu));
            const Q q = X.head(nq);
            const V v = X.segment(nq, nv), tau = X.segment(nq + nv, nv);
            ad_data.v[0].setZero();
            ad_data.a_gf[0] = -ad_model.gravity;
            ad_data.f[0].setZero();
            ad_data.u = tau;
            runTorso<Pass1>(
              ad_model, ad_data, typename Pass1::ArgsType(ad_model, ad_data, q, v), true);
            for (std::size_t i = 0; i < nt; ++i)
            {
              ad_data.f[torso[i]] = ADForce(ADVector6(X.template segment<6>(nx + 12 * i)));
              ad_data.a_gf[torso[i]] = ADMotion(ADVector6(X.template segment<6>(nx + 12 * i + 6)));
            }
            for (std::size_t i = 0; i < nu; ++i)
            {
              const JointIndex att = units[static_cast<std::size_t>(torso_units[i])].attach;
              const Eigen::Index o = nx + static_cast<Eigen::Index>(12 * nt + 27 * i);
              ad_data.Yaba[att] += symFromUpper(X, o);
              ad_data.f[att] += ADForce(ADVector6(X.template segment<6>(o + 21)));
            }
            runTorso<Pass2>(ad_model, ad_data, typename Pass2::ArgsType(ad_model, ad_data), false);
            runTorso<Pass3>(ad_model, ad_data, typename Pass3::ArgsType(ad_model, ad_data), true);
            std::vector<int> out;
            ADVector Y(torso_nv + static_cast<Eigen::Index>(6 * na));
            Eigen::Index o = 0;
            for (const JointIndex j : torso)
              for (int r = 0; r < model.joints[j].nv(); ++r)
              {
                const int iv = model.joints[j].idx_v() + r;
                Y[o++] = ad_data.ddq[iv];
                out.push_back(iv);
              }
            for (std::size_t i = 0; i < na; ++i)
              Y.template segment<6>(o + static_cast<Eigen::Index>(6 * i)) =
                ad_data.a_gf[attach[i]].toVector();
            std::unique_ptr<ADFun> fun = finish(X, Y);
            const std::size_t ntv = out.size();
            writeTorso(
              *fun, static_cast<std::size_t>(nx), prefix + "t23", [&](const std::size_t k) {
                return k < ntv ? "y[" + std::to_string(out[k]) + "]"
                               : "ta[" + std::to_string(k - ntv) + "]";
              });
          }
          s << "   " << T << " ta[" << 6 * na + 1 << "], e[" << 12 * nt + 27 * nu + 1 << "];\n   "
            << prefix << "t1(x, e, y, ta, cg_s, cg_c);\n";
        }

        std::ostringstream pass3;
        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          std::vector<int> list = {SLOT_ARMATURE};
          for (int i = 0; i < 21; ++i)
            list.push_back(SLOT_IMAT + i);
          const LaneTable t = laneTable(G, placementSlots(slots(list)), true);
          const LaneTable t2 = laneTable(G, placementSlots(slots({})), true);
          const std::string name = prefix + "g" + std::to_string(g), gs = std::to_string(g);
          std::unique_ptr<ADFun> fun1 = traceABA1(G, t), fun2 = traceABA2(G, t2);
          const int N = t.N, n_in1 = 6 + 4 * N, n_out1 = 27 + 13 * N, n_in2 = 6 + 15 * N;
          writeKernel(*fun1, n_in1, t, name + "a");
          writeKernel(*fun2, n_in2, t2, name + "b");
          const std::string V = vecType(G.width);
          const std::vector<std::pair<std::string, std::string>> jin = writeJointInputs(s, g);
          s << "   " << V << " gi" << gs << "[" << n_in1 << "], go" << gs << "[" << n_out1
            << "];\n";
          for (int i = 0; i < 6; ++i)
            s << "   gi" << gs << "[" << i << "] = "
              << laneVector(
                   G,
                   [&](const int l) -> std::string {
                     const Unit * u = unitOfLane(g, l);
                     if (u && u->attach != 0)
                       return "ta[" + std::to_string(6 * attach_index[u->attach] + i) + "]";
                     return num(0);
                   })
              << ";\n";
          for (int k = 0; k < N; ++k)
          {
            const std::size_t k_ = static_cast<std::size_t>(k);
            s << "   gi" << gs << "[" << 6 + 4 * k << "] = " << jin[k_].first << ";\n   gi" << gs
              << "[" << 7 + 4 * k << "] = " << jin[k_].second << ";\n   gi" << gs << "["
              << 8 + 4 * k
              << "] = " << laneVector(G, [&](const int l) { return tangentInput(G, l, k_, nq); })
              << ";\n   gi" << gs << "[" << 9 + 4 * k << "] = "
              << laneVector(G, [&](const int l) { return tangentInput(G, l, k_, nq + nv); })
              << ";\n";
          }
          s << "   " << name << "a(gi" << gs << ", go" << gs << ");\n";
          for (int l = 0; l < G.n_units; ++l)
          {
            const Unit * u = unitOfLane(g, l);
            if (u->attach != 0)
              for (int i = 0; i < 27; ++i)
                s << "   e["
                  << 12 * nt + 27 * static_cast<std::size_t>(u->torso_index)
                       + static_cast<std::size_t>(i)
                  << "] = go" << gs << "[" << i << "][" << l << "];\n";
          }
          // pass 3 of the group, after the torso
          pass3 << "   {\n      " << V << " gb[" << n_in2 << "], gq[" << N << "];\n";
          for (int i = 0; i < 6; ++i)
            pass3 << "      gb[" << i << "] = " << laneVector(G, [&](const int l) -> std::string {
              const Unit * u = unitOfLane(g, l);
              if (u && u->attach != 0)
                return "ta[" + std::to_string(6 * attach_index[u->attach] + i) + "]";
              return num(minus_g[i]);
            }) << ";\n";
          for (int k = 0; k < N; ++k)
            pass3 << "      gb[" << 6 + 2 * k << "] = " << jin[static_cast<std::size_t>(k)].first
                  << ";\n      gb[" << 7 + 2 * k
                  << "] = " << jin[static_cast<std::size_t>(k)].second << ";\n";
          for (int i = 0; i < 13 * N; ++i)
            pass3 << "      gb[" << 6 + 2 * N + i << "] = go" << gs << "[" << 27 + i << "];\n";
          pass3 << "      " << name << "b(gb, gq);\n";
          for (int l = 0; l < G.n_units; ++l)
            for (int k = 0; k < N; ++k)
            {
              const JointIndex j =
                G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
              if (j != 0)
                pass3 << "      y[" << model.joints[j].idx_v() << "] = gq[" << k << "][" << l
                      << "];\n";
            }
          pass3 << "   }\n";
        }
        if (nt > 0)
          s << "   " << prefix << "t23(x, e, y, ta, cg_s, cg_c);\n";
        s << pass3.str();
      }

      // ---------------------------------------------------------------------------------------
      // CRBA

      void glueCRBA(std::ostream & s)
      {
        const int nq = model.nq, nv = model.nv;
        const std::size_t nt = torso.size(), nu = torso_units.size(), na = attach.size();
        const std::string T = Traits::typeName();
        typedef typename ADModel::ConfigVectorType Q;
        const ADModel ad_model = model.template cast<AD>();
        auto outIndex = [nv](const int i, const int j) {
          return i * nv - i * (i - 1) / 2 + (j - i);
        };
        std::vector<char> written(static_cast<std::size_t>(nv * (nv + 1) / 2), 0);

        // e: per unit attached to the torso, its composite inertia (9: first moment and
        // rotational inertia about the origin of the attachment body)
        if (nu > 0)
          s << "   " << T << " e[" << 9 * nu << "];\n";

        std::vector<int> P(layout.groups.size());
        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          std::vector<int> list = {SLOT_ARMATURE};
          for (int i = 0; i < 10; ++i)
            list.push_back(SLOT_DYN + i);
          const LaneTable t = laneTable(G, placementSlots(slots(list)), false);
          const std::string name = prefix + "g" + std::to_string(g), gs = std::to_string(g);
          std::unique_ptr<ADFun> fun = traceCRBA(G, t);
          const std::vector<std::pair<int, int>> pairs = crbaPairs(G);
          const int N = t.N;
          P[g] = static_cast<int>(pairs.size());
          writeKernel(*fun, 2 * N, t, name);
          const std::string V = vecType(G.width);
          const std::vector<std::pair<std::string, std::string>> jin = writeJointInputs(s, g);
          s << "   " << V << " gi" << gs << "[" << 2 * N << "], go" << gs << "[" << P[g] + 9 + 6 * N
            << "];\n";
          for (int k = 0; k < N; ++k)
            s << "   gi" << gs << "[" << 2 * k << "] = " << jin[static_cast<std::size_t>(k)].first
              << ";\n   gi" << gs << "[" << 2 * k + 1
              << "] = " << jin[static_cast<std::size_t>(k)].second << ";\n";
          s << "   " << name << "(gi" << gs << ", go" << gs << ");\n";
          for (int l = 0; l < G.n_units; ++l)
          {
            const std::vector<JointIndex> & J = G.joints[static_cast<std::size_t>(l)];
            for (int p = 0; p < P[g]; ++p)
            {
              const JointIndex
                ja = J[static_cast<std::size_t>(pairs[static_cast<std::size_t>(p)].first)],
                jb = J[static_cast<std::size_t>(pairs[static_cast<std::size_t>(p)].second)];
              if (ja == 0 || jb == 0)
                continue;
              const int o = outIndex(model.joints[ja].idx_v(), model.joints[jb].idx_v());
              written[static_cast<std::size_t>(o)] = 1;
              s << "   y[" << o << "] = go" << gs << "[" << p << "][" << l << "];\n";
            }
            const Unit * u = unitOfLane(g, l);
            if (u->attach != 0)
              for (int i = 0; i < 9; ++i)
                s << "   e["
                  << 9 * static_cast<std::size_t>(u->torso_index) + static_cast<std::size_t>(i)
                  << "] = go" << gs << "[" << P[g] + i << "][" << l << "];\n";
          }
        }
        if (nt == 0)
        {
          for (std::size_t o = 0; o < written.size(); ++o)
            if (!written[o])
              s << "   y[" << o << "] = 0;\n";
          return;
        }

        // Torso: its own entries of M, with the composite inertias of the units, and, for
        // each attachment body b and each of its supporting joints r, the motion subspace of
        // r expressed in b. The entries of M between r and the joints of the units on b are
        // then S_r^T F = (S_r expressed in b)^T (F expressed in b), with the columns F of the
        // units expressed on b by the kernels: these dot products are computed in lanes.
        typedef impl::CrbaLocalConventionForwardStep<AD, 0, JointCollectionDefaultTpl, Q> Pass1;
        typedef impl::CrbaLocalConventionBackwardStep<AD, 0, JointCollectionDefaultTpl> Pass2;
        ADData ad_data(ad_model);
        ADVector X = startTorso(ad_model, nq, static_cast<Eigen::Index>(9 * nu));
        const Q q = X.head(nq);
        runTorso<Pass1>(ad_model, ad_data, typename Pass1::ArgsType(ad_model, ad_data, q), true);
        for (std::size_t i = 0; i < nu; ++i)
        {
          const Unit & u = units[static_cast<std::size_t>(torso_units[i])];
          const LimbLaneGroup & G = layout.groups[static_cast<std::size_t>(u.group)];
          // the mass of the composite inertia of the unit is a constant
          Scalar mass = 0;
          for (const int k : u.nodes)
            mass +=
              model
                .inertias[G.joints[static_cast<std::size_t>(u.lane)][static_cast<std::size_t>(k)]]
                .mass();
          Eigen::Matrix<AD, 10, 1> params;
          params[0] = AD(mass);
          params.template tail<9>() = X.template segment<9>(nq + static_cast<Eigen::Index>(9 * i));
          if (mass > Scalar(0))
            ad_data.Ycrb[u.attach] += ADInertia::FromDynamicParameters(params);
          else
            ad_data.Ycrb[u.attach] += ADInertia(
              AD(0), ADVector3::Zero(),
              ADSymmetric3(typename ADSymmetric3::Vector6(params.template tail<6>())));
        }
        runTorso<Pass2>(ad_model, ad_data, typename Pass2::ArgsType(ad_model, ad_data), false);
        std::vector<int> out;
        std::vector<AD> y;
        for (const JointIndex j : torso)
        {
          const int i0 = model.joints[j].idx_v(), end = i0 + ad_data.nvSubtree[j];
          for (int r = i0; r < i0 + model.joints[j].nv(); ++r)
            for (int c = r; c < end; ++c)
            {
              if (layout.in_lanes[jointOfColumn(c)])
                continue;
              y.push_back(ad_data.M(r, c) + (r == c ? ad_model.armature[r] : AD(0)));
              out.push_back(outIndex(r, c));
              written[static_cast<std::size_t>(out.back())] = 1;
            }
        }
        const std::size_t n_entries = y.size();
        // ta[S_offset[a][r] + 6 c + i]: entry i of column c of S_r expressed in attach[a]
        std::vector<std::map<JointIndex, std::size_t>> S_offset(na);
        for (std::size_t a = 0; a < na; ++a)
        {
          ADSE3 rMb(ADSE3::Identity());
          for (JointIndex r = attach[a]; r != 0; r = model.parents[r])
          {
            S_offset[a][r] = y.size() - n_entries;
            const Eigen::Matrix<AD, 6, Eigen::Dynamic> S = ad_data.joints[r].S().matrix();
            for (int c = 0; c < model.joints[r].nv(); ++c)
            {
              const ADMotion Sb = rMb.actInv(ADMotion(ADVector6(S.col(c))));
              for (int i = 0; i < 6; ++i)
                y.push_back(Sb.toVector()[i]);
            }
            rMb = ad_data.liMi[r] * rMb;
          }
        }
        ADVector Y(static_cast<Eigen::Index>(y.size()));
        for (std::size_t i = 0; i < y.size(); ++i)
          Y[static_cast<Eigen::Index>(i)] = y[i];
        std::unique_ptr<ADFun> fun = finish(X, Y);
        writeTorso(*fun, static_cast<std::size_t>(nq), prefix + "t", [&](const std::size_t k) {
          return k < n_entries ? "y[" + std::to_string(out[k]) + "]"
                               : "ta[" + std::to_string(k - n_entries) + "]";
        });
        s << "   " << T << " ta[" << y.size() - n_entries + 1 << "];\n   " << prefix << "t(x, "
          << (nu > 0 ? "e" : "(" + T + " *)0") << ", y, ta, cg_s, cg_c);\n";

        for (std::size_t g = 0; g < layout.groups.size(); ++g)
        {
          const LimbLaneGroup & G = layout.groups[g];
          const std::string gs = std::to_string(g), V = vecType(G.width);
          const int N = static_cast<int>(G.parent.size());
          // rows: the degrees of freedom of the torso joints that support a unit of the group
          for (const JointIndex r : torso)
          {
            std::vector<int> lanes;
            for (int l = 0; l < G.n_units; ++l)
            {
              const Unit * u = unitOfLane(g, l);
              if (
                u->attach != 0
                && S_offset[static_cast<std::size_t>(attach_index[u->attach])].count(r))
                lanes.push_back(l);
            }
            if (lanes.empty())
              continue;
            for (int c = 0; c < model.joints[r].nv(); ++c)
            {
              const int row = model.joints[r].idx_v() + c;
              s << "   {\n";
              for (int i = 0; i < 6; ++i)
                s << "      const " << V << " S" << i << " = "
                  << laneVector(
                       G,
                       [&](const int l) -> std::string {
                         if (std::find(lanes.begin(), lanes.end(), l) == lanes.end())
                           return num(0);
                         const Unit * u = unitOfLane(g, l);
                         const std::size_t a = static_cast<std::size_t>(attach_index[u->attach]);
                         return "ta["
                                + std::to_string(
                                  S_offset[a].at(r) + static_cast<std::size_t>(6 * c + i))
                                + "]";
                       })
                  << ";\n";
              for (int k = 0; k < N; ++k)
              {
                std::vector<int> real;
                for (const int l : lanes)
                  if (G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)] != 0)
                    real.push_back(l);
                if (real.empty())
                  continue;
                const int f = P[g] + 9 + 6 * k;
                s << "      {\n         const " << V << " m = ";
                for (int i = 0; i < 6; ++i)
                  s << (i ? " + " : "") << "S" << i << " * go" << gs << "[" << f + i << "]";
                s << ";\n";
                for (const int l : real)
                {
                  const JointIndex j =
                    G.joints[static_cast<std::size_t>(l)][static_cast<std::size_t>(k)];
                  const int o = outIndex(row, model.joints[j].idx_v());
                  written[static_cast<std::size_t>(o)] = 1;
                  s << "         y[" << o << "] = m[" << l << "];\n";
                }
                s << "      }\n";
              }
              s << "   }\n";
            }
          }
        }
        for (std::size_t o = 0; o < written.size(); ++o)
          if (!written[o])
            s << "   y[" << o << "] = 0;\n";
      }

      /// \brief The joint of the model whose velocity has index iv.
      JointIndex jointOfColumn(const int iv) const
      {
        for (JointIndex j = 1; j < static_cast<JointIndex>(model.njoints); ++j)
          if (iv >= model.joints[j].idx_v() && iv < model.joints[j].idx_v() + model.joints[j].nv())
            return j;
        return 0;
      }

      const Model & model;
      const LimbLanesAlgorithm algo;
      LimbLaneLayout layout;
      std::vector<Matrix3> frame;
      std::vector<JointIndex> torso, attach;
      std::vector<int> attach_index;
      std::vector<Unit> units;
      std::vector<int> torso_units;
      Eigen::Index torso_nv = 0;

      std::string prefix;
      std::ostringstream kernels, torso_functions;
      std::vector<std::size_t> hoisted;
    };

  } // namespace internal
} // namespace pinocchio
