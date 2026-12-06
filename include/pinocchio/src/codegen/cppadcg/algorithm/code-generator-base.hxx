//
// Copyright (c) 2018-2020 CNRS INRIA
//

#pragma once

// IWYU pragma: private, include "pinocchio/codegen/cppadcg-algo.hpp"

#ifdef PINOCCHIO_LSP
  #undef PINOCCHIO_LSP
  #include "pinocchio/codegen/cppadcg-algo.hpp"
#endif // PINOCCHIO_LSP

namespace pinocchio
{

  template<typename _Scalar>
  struct CodeGenBase
  {
    typedef _Scalar Scalar;
    typedef CppAD::cg::CG<Scalar> CGScalar;
    typedef CppAD::AD<CGScalar> ADScalar;

    static constexpr int Options = 0;

    typedef pinocchio::ModelTpl<Scalar, Options> Model;
    typedef pinocchio::DataTpl<Scalar, Options> Data;
    typedef pinocchio::ModelTpl<CGScalar, Options> CGModel;
    typedef pinocchio::DataTpl<CGScalar, Options> CGData;
    typedef pinocchio::ModelTpl<ADScalar, Options> ADModel;
    typedef pinocchio::DataTpl<ADScalar, Options> ADData;

    typedef Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, Options> MatrixXs;
    typedef Eigen::Matrix<Scalar, Eigen::Dynamic, 1, Options> VectorXs;
    typedef Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, Options | Eigen::RowMajor>
      RowMatrixXs;
    typedef Eigen::Matrix<ADScalar, Eigen::Dynamic, 1, Options> ADVectorXs;
    typedef Eigen::Matrix<ADScalar, Eigen::Dynamic, Eigen::Dynamic, Options> ADMatrixXs;

    typedef typename Model::ConfigVectorType ConfigVectorType;
    typedef typename Model::TangentVectorType TangentVectorType;

    typedef typename ADModel::ConfigVectorType ADConfigVectorType;
    typedef typename ADModel::TangentVectorType ADTangentVectorType;

    typedef CppAD::ADFun<CGScalar> ADFun;

    CodeGenBase(
      const Model & model,
      const Eigen::Index dim_input,
      const Eigen::Index dim_output,
      const std::string & function_name,
      const std::string & library_name)
    : model(model)
    , ad_model(model.template cast<ADScalar>())
    , ad_data(ad_model)
    , function_name(function_name)
    , library_name(library_name + "_" + model.name)
    , build_forward(true)
    , build_jacobian(true)
    {
      ad_X = ADVectorXs(dim_input);
      ad_Y = ADVectorXs(dim_output);

      y = VectorXs(ad_Y.size());

      jac = RowMatrixXs(ad_Y.size(), ad_X.size());
    }

    virtual ~CodeGenBase()
    {
    }

    /// \brief build the mapping Y = f(X)
    virtual void buildMap() = 0;

    void initLib()
    {
      buildMap();

      // generates source code
      cgen_ptr = std::unique_ptr<CppAD::cg::ModelCSourceGen<Scalar>>(
        new CppAD::cg::ModelCSourceGen<Scalar>(ad_fun, function_name));
      cgen_ptr->setCreateForwardZero(build_forward);
      cgen_ptr->setCreateJacobian(build_jacobian);
      libcgen_ptr = std::unique_ptr<CppAD::cg::ModelLibraryCSourceGen<Scalar>>(
        new CppAD::cg::ModelLibraryCSourceGen<Scalar>(*cgen_ptr));
      if (build_batch && build_forward)
      {
        const std::string batch_source =
          internal::generateForwardZeroBatchSource<Scalar>(ad_fun, function_name);
        if (!batch_source.empty())
          libcgen_ptr->addCustomFunctionSource(
            function_name + "_forward_zero_batch.c", batch_source);
      }
      if (hoist_trigonometry && build_forward)
      {
        const std::string hoisted_source =
          internal::generateForwardZeroHoistedSource<Scalar>(ad_fun, function_name);
        if (!hoisted_source.empty())
          libcgen_ptr->addCustomFunctionSource(
            function_name + "_forward_zero_hoisted.c", hoisted_source);
      }

      limb_lanes_description.clear();
      limb_lanes_groups = 0;
      if (limb_lanes && build_forward)
      {
        const std::string lanes_source = generateLanesSource();
        if (!lanes_source.empty())
          libcgen_ptr->addCustomFunctionSource(
            function_name + "_forward_zero_lanes.c", lanes_source);
      }

      dynamicLibManager_ptr = std::unique_ptr<CppAD::cg::DynamicModelLibraryProcessor<Scalar>>(
        new CppAD::cg::DynamicModelLibraryProcessor<Scalar>(*libcgen_ptr, library_name));
    }

    CppAD::cg::ModelCSourceGen<Scalar> & codeGenerator()
    {
      return *cgen_ptr;
    }

    ///
    /// \brief Compiles the generated code into a dynamic library.
    ///
    /// \param[in] gcc_path Path to the C compiler. GCC and Clang are supported, e.g.
    ///            "/usr/bin/clang", which often produces faster code for these functions.
    /// \param[in] compile_options Optimization options, replacing the default "-O2" of
    ///            CppADCodeGen. Several options can be given separated by spaces, e.g.
    ///            "-O3 -march=native".
    ///
    void compileLib(
      const std::string & gcc_path = "/usr/bin/gcc", const std::string & compile_options = "-Ofast")
    {
      CppAD::cg::GccCompiler<Scalar> compiler(gcc_path);
      std::vector<std::string> compile_flags = compiler.getCompileFlags();
      std::vector<std::string> options;
      std::istringstream options_stream(compile_options);
      for (std::string option; options_stream >> option;)
        options.push_back(option);
      if (options.empty())
        compile_flags.erase(compile_flags.begin());
      else
      {
        compile_flags[0] = options[0];
        compile_flags.insert(compile_flags.begin() + 1, options.begin() + 1, options.end());
      }
      compiler.setCompileFlags(compile_flags);
#ifdef __linux__
      // The generated code calls libm functions (sin, cos, ...). With -ffast-math (implied by the
      // default -Ofast), GCC may also replace them by their vector variants from libmvec.
      // CppADCodeGen passes linker flags before the object files, where --as-needed (the default
      // on several distributions) would drop these libraries, hence --no-as-needed. Without
      // them, loading the library fails with undefined symbols such as _ZGVbN2v_cos.
      compiler.addLinkFlag("--no-as-needed");
  #if defined(__GLIBC__) && defined(__x86_64__)
      compiler.addLinkFlag("-lmvec");
  #endif
      compiler.addLinkFlag("-lm");
#endif
      dynamicLibManager_ptr->createDynamicLibrary(compiler, false);
    }

    bool existLib() const
    {
      const std::string filename = dynamicLibManager_ptr->getLibraryName()
                                   + CppAD::cg::system::SystemInfo<>::DYNAMIC_LIB_EXTENSION;
      std::ifstream file(filename.c_str());
      return file.good();
    }

    void compileAndLoadLib(const std::string & gcc_path)
    {
      compileLib(gcc_path);
      loadLib(false);
    }

    void loadLib(
      const bool generate_if_not_exist = true,
      const std::string & gcc_path = "/usr/bin/gcc",
      const std::string & compile_options = "-Ofast")
    {
      if (!existLib() && generate_if_not_exist)
        compileLib(gcc_path, compile_options);

      const auto it = dynamicLibManager_ptr->getOptions().find("dlOpenMode");
      if (it == dynamicLibManager_ptr->getOptions().end())
      {
        dynamicLib_ptr.reset(new CppAD::cg::LinuxDynamicLib<Scalar>(
          dynamicLibManager_ptr->getLibraryName()
          + CppAD::cg::system::SystemInfo<>::DYNAMIC_LIB_EXTENSION));
      }
      else
      {
        int dlOpenMode = std::stoi(it->second);
        dynamicLib_ptr.reset(new CppAD::cg::LinuxDynamicLib<Scalar>(
          dynamicLibManager_ptr->getLibraryName()
            + CppAD::cg::system::SystemInfo<>::DYNAMIC_LIB_EXTENSION,
          dlOpenMode));
      }

      generatedFun_ptr = dynamicLib_ptr->model(function_name.c_str());

      // Call the generated zero-order forward function directly when possible: the generic
      // model interface adds two virtual calls and argument checks to each evaluation.
      forward_zero_fun = nullptr;
      if (build_forward && generatedFun_ptr->getAtomicFunctionNames().empty())
        forward_zero_fun = reinterpret_cast<ForwardZeroFunction>(dynamicLib_ptr->loadFunction(
          function_name + "_" + CppAD::cg::ModelCSourceGen<Scalar>::FUNCTION_FORWAD_ZERO, false));

      forward_zero_hoisted_fun = nullptr;
      if (hoist_trigonometry && forward_zero_fun)
        forward_zero_hoisted_fun = reinterpret_cast<ForwardZeroHoistedFunction>(
          dynamicLib_ptr->loadFunction(function_name + "_forward_zero_hoisted", false));

      forward_zero_lanes_fun = nullptr;
      if (limb_lanes && build_forward && limb_lanes_groups > 0)
        forward_zero_lanes_fun = reinterpret_cast<ForwardZeroHoistedFunction>(
          dynamicLib_ptr->loadFunction(function_name + "_forward_zero_lanes", false));

      forward_zero_batch_fun = nullptr;
      batch_width = 0;
      if (build_batch)
      {
        typedef int (*BatchWidthFunction)();
        const BatchWidthFunction width_fun = reinterpret_cast<BatchWidthFunction>(
          dynamicLib_ptr->loadFunction(function_name + "_forward_zero_batch_width", false));
        if (width_fun)
        {
          forward_zero_batch_fun = reinterpret_cast<ForwardZeroBatchFunction>(
            dynamicLib_ptr->loadFunction(function_name + "_forward_zero_batch", true));
          batch_width = width_fun();
        }
      }
    }

    ///
    /// \brief Also generates a batched version of the function, which evaluates several
    ///        samples at once with SIMD instructions (see evalFunctionBatch). Must be called
    ///        before initLib.
    ///
    void setBuildBatch(const bool value)
    {
      build_batch = value;
    }

    ///
    /// \brief Whether the evaluation function computes the sine and cosine of all its inputs
    ///        first, by SIMD blocks with libmvec when available (default: false). Must be
    ///        called before initLib.
    ///
    /// The generated code otherwise calls the scalar math library once per revolute joint,
    /// which takes 15 to 25% of the evaluation of RNEA or CRBA. Hoisting these calls makes such
    /// functions 15 to 25% faster when their code fits in the instruction cache of the CPU,
    /// e.g. RNEA and CRBA of a humanoid compiled with "-O3 -march=native". Larger functions,
    /// such as CRBA of a humanoid compiled without -march, may get slower: the scalar calls
    /// give the CPU time to fetch the code that follows them. With libmvec, the results
    /// differ from the scalar math library by a few ulp.
    ///
    void setHoistTrigonometry(const bool value)
    {
      hoist_trigonometry = value;
    }

    ///
    /// \brief Whether the evaluation of one sample uses SIMD instructions across the limbs of
    ///        the robot ("limb lanes", default: false). Must be called before initLib.
    ///
    /// Supported by CodeGenRNEA, CodeGenABA and CodeGenCRBA. The subtrees of the model made of
    /// revolute or prismatic joints (legs, arms, fingers, ...) are evaluated together, one per
    /// lane of a SIMD register, and the rest of the model (any joint type) in scalar code. See
    /// internal::computeLimbLaneLayout for how the subtrees are chosen and packed. The model
    /// must have no mimic joint.
    ///
    /// Compiled with "-O3 -march=native" on an AVX2 CPU, on 14 robots (humanoids, quadrupeds,
    /// arms, hands), this makes RNEA 1.2 to 2.6 times and ABA 1.5 to 3.6 times faster than the
    /// scalar code with hoisted trigonometry. CRBA gains less (0.9 to 2.2 times): its scalar
    /// code already runs at a high instruction rate, and robots with branching hands in their
    /// limbs can be up to 10% slower.
    /// Evaluating many samples at once is still faster with the batched function (see
    /// setBuildBatch).
    ///
    /// \param[in] value Whether to generate the limb-lane function.
    /// \param[in] max_width Maximal number of lanes (Scalar per SIMD register). By default (0),
    ///            the width of the widest SIMD register of the CPU running initLib: the
    ///            library should then be compiled for this CPU, e.g. with -march=native.
    ///
    void setLimbLanes(const bool value, const int max_width = 0)
    {
      limb_lanes = value;
      limb_lanes_max_width = max_width;
    }

    /// \brief Description of the lane groups of the library (see setLimbLanes), empty if it
    ///        has none. Available after initLib.
    const std::string & getLimbLanesDescription() const
    {
      return limb_lanes_description;
    }

    /// \brief Number of lane groups of the library (see setLimbLanes). Available after
    ///        initLib.
    std::size_t getLimbLanesGroupCount() const
    {
      return limb_lanes_groups;
    }

    /// \brief Whether the evaluation functions use the limb-lane function (see setLimbLanes).
    bool usesLimbLanes() const
    {
      return forward_zero_lanes_fun != nullptr;
    }

    ///
    /// \brief Number of samples evaluated at once by the batched function (the number of
    ///        Scalar in a SIMD register of the compile target), or 0 if the library has no
    ///        batched function.
    ///
    Eigen::Index getBatchWidth() const
    {
      return batch_width;
    }

    ///
    /// \brief Evaluates the batched function on n_blocks blocks of getBatchWidth() samples,
    ///        with no copy.
    ///
    /// In a block, input i of the sample l (0 <= l < getBatchWidth()) is in[i * W + l] and
    /// output i of the sample l is written to out[i * W + l], with W = getBatchWidth(). Block
    /// b starts at in + b * W * getInputDimension() and out + b * W * getOutputDimension().
    ///
    void evalForwardZeroBatch(const Scalar * in, Scalar * out, const std::size_t n_blocks)
    {
      assert(forward_zero_batch_fun && "the library has no batched function");
      forward_zero_batch_fun(in, out, static_cast<unsigned long>(n_blocks));
    }

    ///
    /// \brief Evaluates the function on each column of X and writes the outputs to the
    ///        columns of Y, using the batched function when the library has one.
    ///
    /// \param[in] X Inputs, one sample per column (getInputDimension() rows).
    /// \param[out] Y Outputs, one sample per column (getOutputDimension() rows, as many
    ///            columns as X).
    ///
    template<typename InputMatrix, typename OutputMatrix>
    void evalFunctionBatch(
      const Eigen::MatrixBase<InputMatrix> & X, const Eigen::MatrixBase<OutputMatrix> & Y)
    {
      assert(build_forward);
      assert(X.rows() == getInputDimension());
      assert(Y.rows() == getOutputDimension() && Y.cols() == X.cols());
      OutputMatrix & Y_ = PINOCCHIO_EIGEN_CONST_CAST(OutputMatrix, Y);
      const Eigen::Index n_samples = X.cols();
      if (n_samples == 0)
        return;
      const Eigen::Index nx = getInputDimension(), ny = getOutputDimension();

      if (!forward_zero_batch_fun)
      {
        for (Eigen::Index s = 0; s < n_samples; ++s)
        {
          batch_in = X.col(s);
          evalForwardZero(batch_in.data(), y.data());
          Y_.col(s) = y;
        }
        return;
      }

      const Eigen::Index W = batch_width;
      const Eigen::Index n_blocks = (n_samples + W - 1) / W;
      batch_in.resize(n_blocks * W * nx);
      batch_out.resize(n_blocks * W * ny);
      for (Eigen::Index s = 0; s < n_blocks * W; ++s)
      {
        // the last block is padded with copies of the last sample
        const Eigen::Index src = std::min(s, n_samples - 1);
        Scalar * block = batch_in.data() + (s / W) * W * nx + (s % W);
        for (Eigen::Index i = 0; i < nx; ++i)
          block[i * W] = X(i, src);
      }
      forward_zero_batch_fun(
        batch_in.data(), batch_out.data(), static_cast<unsigned long>(n_blocks));
      for (Eigen::Index s = 0; s < n_samples; ++s)
      {
        const Scalar * block = batch_out.data() + (s / W) * W * ny + (s % W);
        for (Eigen::Index i = 0; i < ny; ++i)
          Y_(i, s) = block[i * W];
      }
    }

    template<typename Vector>
    void evalFunction(const Eigen::MatrixBase<Vector> & x)
    {
      assert(build_forward);
      assert(x.size() == getInputDimension());

      const Eigen::Ref<const VectorXs> x_(x.derived());
      evalForwardZero(x_.data(), y.data());
    }

    template<typename Vector>
    void evalJacobian(const Eigen::MatrixBase<Vector> & x)
    {
      assert(build_jacobian);

      CppAD::cg::ArrayView<const Scalar> x_(
        PINOCCHIO_EIGEN_CONST_CAST(Vector, x).data(), (size_t)x.size());
      CppAD::cg::ArrayView<Scalar> jac_(jac.data(), (size_t)jac.size());
      generatedFun_ptr->Jacobian(x_, jac_);
    }

    /// \brief Dimension of the input vector
    Eigen::Index getInputDimension() const
    {
      return ad_X.size();
    }
    /// \brief Dimension of the output vector
    Eigen::Index getOutputDimension() const
    {
      return ad_Y.size();
    }

  protected:
    /// \brief Signature of the zero-order forward function generated by CppADCodeGen.
    typedef void (*ForwardZeroFunction)(const Scalar * const *, Scalar * const *, ::LangCAtomicFun);
    /// \brief Signature of the batched function (see internal::generateForwardZeroBatchSource).
    typedef void (*ForwardZeroBatchFunction)(const Scalar *, Scalar *, unsigned long);
    /// \brief Signature of the function with hoisted trigonometry (see
    ///        internal::generateForwardZeroHoistedSource).
    typedef void (*ForwardZeroHoistedFunction)(const Scalar *, Scalar *);

    /// \brief Evaluates the generated function on the contiguous input x (of size
    ///        getInputDimension()) and writes the getOutputDimension() outputs to out.
    void evalForwardZero(const Scalar * x, Scalar * out)
    {
      if (forward_zero_lanes_fun)
        forward_zero_lanes_fun(x, out);
      else if (forward_zero_hoisted_fun)
        forward_zero_hoisted_fun(x, out);
      else if (forward_zero_fun)
      {
        const Scalar * inputs[1] = {x};
        Scalar * outputs[1] = {out};
        forward_zero_fun(inputs, outputs, ::LangCAtomicFun{});
      }
      else
        generatedFun_ptr->ForwardZero(
          CppAD::cg::ArrayView<const Scalar>(x, (size_t)getInputDimension()),
          CppAD::cg::ArrayView<Scalar>(out, (size_t)getOutputDimension()));
    }

    /// \brief Source of the limb-lane function (see setLimbLanes), empty if the algorithm or
    ///        the model does not support it.
    virtual std::string generateLanesSource()
    {
      return std::string();
    }

    /// \brief Generates the limb-lane source of algo, and records its description.
    std::string generateLimbLanesSource(const internal::LimbLanesAlgorithm algo)
    {
      const int max_width = limb_lanes_max_width > 0 ? limb_lanes_max_width
                                                     : internal::defaultLimbLaneMaxWidth<Scalar>();
      internal::LimbLanesGenerator<Scalar> generator(model, max_width, algo);
      const std::string source = generator.generate(function_name);
      if (!source.empty())
      {
        limb_lanes_groups = generator.numGroups();
        limb_lanes_description = generator.description();
      }
      return source;
    }

    /// \brief The model, for the generation of the limb-lane function
    const Model model;

    ADModel ad_model;
    ADData ad_data;

    /// \brief Name of the function
    const std::string function_name;
    /// \brief Name of the library
    const std::string library_name;

    /// \brief Options to generate or not the source code for the evaluation function
    bool build_forward;

    /// \brief Options to build or not the Jacobian of he function
    bool build_jacobian;

    /// \brief Options to build or not the batched version of the function
    bool build_batch = false;

    /// \brief Options to compute the sine and cosine of the inputs first in the evaluation
    ///        function (see setHoistTrigonometry)
    bool hoist_trigonometry = false;

    /// \brief Options of the limb-lane function (see setLimbLanes)
    bool limb_lanes = false;
    int limb_lanes_max_width = 0;
    std::string limb_lanes_description;
    std::size_t limb_lanes_groups = 0;

    ADVectorXs ad_X, ad_Y;
    ADFun ad_fun;

    ADConfigVectorType ad_q, ad_q_plus;
    ADTangentVectorType ad_dq, ad_v, ad_a;

    VectorXs y;
    RowMatrixXs jac;

    std::unique_ptr<CppAD::cg::ModelCSourceGen<Scalar>> cgen_ptr;
    std::unique_ptr<CppAD::cg::ModelLibraryCSourceGen<Scalar>> libcgen_ptr;
    std::unique_ptr<CppAD::cg::DynamicModelLibraryProcessor<Scalar>> dynamicLibManager_ptr;
    std::unique_ptr<CppAD::cg::DynamicLib<Scalar>> dynamicLib_ptr;
    std::unique_ptr<CppAD::cg::GenericModel<Scalar>> generatedFun_ptr;
    ForwardZeroFunction forward_zero_fun = nullptr;
    ForwardZeroBatchFunction forward_zero_batch_fun = nullptr;
    ForwardZeroHoistedFunction forward_zero_hoisted_fun = nullptr;
    ForwardZeroHoistedFunction forward_zero_lanes_fun = nullptr;
    Eigen::Index batch_width = 0;
    /// \brief Interleaved input and output buffers of evalFunctionBatch
    VectorXs batch_in, batch_out;

  }; // struct CodeGenBase

} // namespace pinocchio
