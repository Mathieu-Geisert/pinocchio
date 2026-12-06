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
    : ad_model(model.template cast<ADScalar>())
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
    /// \param[in] gcc_path Path to the C compiler.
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

    /// \brief Evaluates the generated function on the contiguous input x (of size
    ///        getInputDimension()) and writes the getOutputDimension() outputs to out.
    void evalForwardZero(const Scalar * x, Scalar * out)
    {
      if (forward_zero_fun)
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

  }; // struct CodeGenBase

} // namespace pinocchio
