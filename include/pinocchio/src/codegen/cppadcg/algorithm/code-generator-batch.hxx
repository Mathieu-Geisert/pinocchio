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
    template<typename Scalar>
    struct CodeGenBatchScalarTraits;

    template<>
    struct CodeGenBatchScalarTraits<double>
    {
      static const char * typeName()
      {
        return "double";
      }
      /// \brief Suffix of the libmvec function names (e.g. sin for double, sinf for float).
      static const char * mathSuffix()
      {
        return "";
      }
      /// \brief Suffix of the numeric constants in the generated code.
      static const char * literalSuffix()
      {
        return "";
      }
    };

    template<>
    struct CodeGenBatchScalarTraits<float>
    {
      static const char * typeName()
      {
        return "float";
      }
      static const char * mathSuffix()
      {
        return "f";
      }
      static const char * literalSuffix()
      {
        return "f";
      }
    };

    ///
    /// \brief Rewrites one statement "v[i] = expr" printed by CppAD::cg::LanguageC for the
    ///        vector type of the batched function: math calls are renamed to their cgv_
    ///        version, a right-hand side without any variable is broadcast, and
    ///        literal_suffix is appended to the numeric constants (e.g. "f" for float, as GCC
    ///        does not convert a double constant to a vector of float).
    ///
    /// \returns false if the statement uses a construct the batched code does not support.
    ///
    inline bool rewriteBatchStatement(
      const std::string & statement, const char * literal_suffix, std::string & out)
    {
      static const char * unary_functions[] = {"sin",  "cos",  "tan",  "asin",  "acos",
                                               "atan", "sinh", "cosh", "tanh",  "exp",
                                               "log",  "sqrt", "fabs", "log10", "pow"};
      const std::size_t eq = statement.find('=');
      if (eq == std::string::npos)
        return false;
      const std::string lhs = statement.substr(0, eq);
      // the left-hand side is a temporary or an output
      std::size_t b = lhs.find_first_not_of(" \t\n");
      if (b == std::string::npos || (lhs[b] != 'v' && lhs[b] != 'y') || lhs[b + 1] != '[')
        return false;

      std::string rhs;
      bool has_variable = false;
      int bracket_depth = 0;
      const std::string src = statement.substr(eq + 1);
      for (std::size_t k = 0; k < src.size();)
      {
        const char c = src[k];
        if (
          std::isdigit(static_cast<unsigned char>(c))
          || (c == '.' && k + 1 < src.size() && std::isdigit(static_cast<unsigned char>(src[k + 1]))))
        {
          // number: an index between brackets, or a constant such as 2.2e-16
          std::size_t e = k;
          while (e < src.size()
                 && (std::isdigit(static_cast<unsigned char>(src[e])) || src[e] == '.'))
            ++e;
          if (e < src.size() && (src[e] == 'e' || src[e] == 'E'))
          {
            ++e;
            if (e < src.size() && (src[e] == '+' || src[e] == '-'))
              ++e;
            while (e < src.size() && std::isdigit(static_cast<unsigned char>(src[e])))
              ++e;
          }
          rhs.append(src, k, e - k);
          if (bracket_depth == 0)
          {
            // make it a floating-point constant before appending the suffix
            if (src.find_first_of(".eE", k) >= e)
              rhs += ".";
            rhs += literal_suffix;
          }
          k = e;
        }
        else if (std::isalpha(static_cast<unsigned char>(c)) || c == '_')
        {
          std::size_t e = k;
          while (e < src.size()
                 && (std::isalnum(static_cast<unsigned char>(src[e])) || src[e] == '_'))
            ++e;
          const std::string id = src.substr(k, e - k);
          std::size_t next = src.find_first_not_of(" \t", e);
          if (next != std::string::npos && src[next] == '(')
          {
            // LanguageC prints the float versions of the math functions with an f suffix
            std::string base_name;
            for (const char * f : unary_functions)
              if (id == f || id == std::string(f) + "f")
                base_name = f;
            if (base_name.empty())
              return false;
            rhs += "cgv_" + base_name;
          }
          else if (id == "x" || id == "v" || id == "y")
          {
            has_variable = true;
            rhs += id;
          }
          else
            return false;
          k = e;
        }
        else
        {
          if (c == '[')
            ++bracket_depth;
          else if (c == ']')
            --bracket_depth;
          rhs += c;
          ++k;
        }
      }
      out += lhs;
      out += has_variable ? "=" + rhs : "= cgv_set1(" + rhs + ")";
      out += ";\n";
      return true;
    }

    ///
    /// \brief Writes the C preamble shared by the generated vectorized code: the vector type
    ///        cgv_t of CGV_W Scalar (the widest SIMD register enabled by the compile flags), its
    ///        unaligned view cgv_u, cgv_set1, and the cgv_ math functions. On x86-64 with glibc,
    ///        sin and cos come from libmvec and CGV_HAVE_MVEC is defined.
    ///
    template<typename Scalar>
    void writeVectorMathPreamble(std::ostream & s)
    {
      typedef CodeGenBatchScalarTraits<Scalar> Traits;
      const std::string T = Traits::typeName();
      const std::string sfx = Traits::mathSuffix();
      const std::string sizeof_T = "sizeof(" + T + ")";

      // lanes per SIMD register: literals, as they are pasted into libmvec function names
      const std::string w64 = std::to_string(64 / sizeof(Scalar)),
                        w32 = std::to_string(32 / sizeof(Scalar)),
                        w16 = std::to_string(16 / sizeof(Scalar));
      s << "#include <math.h>\n"
           "\n"
           "#if defined(__AVX512F__)\n"
           "#  define CGV_BYTES 64\n"
           "#  define CGV_W "
        << w64
        << "\n"
           "#  define CGV_MVEC_ISA e\n"
           "#elif defined(__AVX2__)\n"
           "#  define CGV_BYTES 32\n"
           "#  define CGV_W "
        << w32
        << "\n"
           "#  define CGV_MVEC_ISA d\n"
           "#elif defined(__AVX__)\n"
           "#  define CGV_BYTES 32\n"
           "#  define CGV_W "
        << w32
        << "\n"
           "#  define CGV_MVEC_ISA c\n"
           "#else\n"
           "#  define CGV_BYTES 16\n"
           "#  define CGV_W "
        << w16
        << "\n"
           "#  define CGV_MVEC_ISA b\n"
           "#endif\n"
           "typedef "
        << T
        << " cgv_t __attribute__((vector_size(CGV_BYTES)));\n"
           "/* unaligned and aliasing view on the user's input and output buffers */\n"
           "typedef "
        << T << " cgv_u __attribute__((vector_size(CGV_BYTES), aligned(" << sizeof_T
        << "), may_alias));\n"
           "\n"
           "static inline cgv_t cgv_set1("
        << T
        << " a) { return (cgv_t){0} + a; }\n"
           "#define CGV_LANEWISE(name, f) \\\n"
           "  static inline cgv_t name(cgv_t a) \\\n"
           "  { cgv_t r; for (int l = 0; l < CGV_W; ++l) r[l] = f(a[l]); return r; }\n"
           "static inline cgv_t cgv_pow(cgv_t a, cgv_t b)\n"
           "{ cgv_t r; for (int l = 0; l < CGV_W; ++l) r[l] = pow"
        << sfx
        << "(a[l], b[l]); return r; }\n"
           "\n"
           "/* glibc's libmvec provides the vector sin and cos on x86-64 */\n"
           "#if defined(__x86_64__) && defined(__GLIBC__) && !defined(CGV_NO_LIBMVEC)\n"
           "#  define CGV_CAT2(a, b, c, d) _ZGV##a##N##b##v_##c##d\n"
           "#  define CGV_CAT(a, b, c, d) CGV_CAT2(a, b, c, d)\n"
           "#  define CGV_HAVE_MVEC 1\n"
           "#  define CGV_MVEC(fn) CGV_CAT(CGV_MVEC_ISA, CGV_W, fn, "
        << sfx
        << ")\n"
           "extern cgv_t CGV_MVEC(sin)(cgv_t);\n"
           "extern cgv_t CGV_MVEC(cos)(cgv_t);\n"
           "static inline cgv_t cgv_sin(cgv_t a) { return CGV_MVEC(sin)(a); }\n"
           "static inline cgv_t cgv_cos(cgv_t a) { return CGV_MVEC(cos)(a); }\n"
           "#else\n"
           "CGV_LANEWISE(cgv_sin, sin"
        << sfx
        << ")\n"
           "CGV_LANEWISE(cgv_cos, cos"
        << sfx
        << ")\n"
           "#endif\n";
      for (const char * f :
           {"tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "exp", "log", "log10", "sqrt",
            "fabs"})
        s << "CGV_LANEWISE(cgv_" << f << ", " << f << sfx << ")\n";
    }

    ///
    /// \brief Prints the statements of the zero-order forward function of fun, as printed by
    ///        CppAD::cg::LanguageC with the default variable names: inputs x[i], outputs y[i]
    ///        and temporaries v[i], without comments.
    ///
    /// \param[out] n_tmp Number of temporaries (size of the v array, at least 1).
    ///
    template<typename Scalar>
    std::string printForwardZeroBody(CppAD::ADFun<CppAD::cg::CG<Scalar>> & fun, std::size_t & n_tmp)
    {
      typedef CppAD::cg::CG<Scalar> CGScalar;
      typedef CodeGenBatchScalarTraits<Scalar> Traits;

      CppAD::cg::CodeHandler<Scalar> handler;
      CppAD::vector<CGScalar> x(fun.Domain());
      handler.makeVariables(x);
      CppAD::vector<CGScalar> y = fun.Forward(0, x);

      CppAD::cg::LanguageC<Scalar> lang(Traits::typeName());
      CppAD::cg::LangCDefaultVariableNameGenerator<Scalar> names;
      std::ostringstream body_stream;
      handler.generateCode(body_stream, lang, y, names);
      n_tmp = std::max<std::size_t>(1, handler.getTemporaryVariableCount());

      // statements only: LanguageC also prints line comments, e.g. before constant outputs
      const std::string printed = body_stream.str();
      std::string body;
      body.reserve(printed.size());
      for (std::size_t k = 0; k < printed.size(); ++k)
      {
        if (printed.compare(k, 2, "//") == 0)
        {
          k = printed.find('\n', k);
          if (k == std::string::npos)
            break;
        }
        body += printed[k];
      }
      return body;
    }

    ///
    /// \brief Generates the C source of the batched zero-order forward function of fun.
    ///
    /// The generated library then exports:
    ///   - void <function_name>_forward_zero_batch(const Scalar * in, Scalar * out,
    ///     unsigned long n_blocks), which evaluates fun on n_blocks blocks of W samples. In a
    ///     block, input (resp. output) i of the sample (lane) l is stored at in[i * W + l]
    ///     (resp. out[i * W + l]), and the blocks follow each other.
    ///   - int <function_name>_forward_zero_batch_width(void), which returns W.
    ///
    /// W is the number of Scalar in the widest SIMD register enabled by the compile flags
    /// (e.g. 4 doubles with -mavx2, 8 with -mavx512f), so that each operation of the generated
    /// code processes one block at once.
    ///
    /// \returns an empty string if the function uses a construct that is not supported in batch
    ///          (e.g. conditional expressions or atomic functions).
    ///
    template<typename Scalar>
    std::string generateForwardZeroBatchSource(
      CppAD::ADFun<CppAD::cg::CG<Scalar>> & fun, const std::string & function_name)
    {
      typedef CodeGenBatchScalarTraits<Scalar> Traits;

      std::size_t n_tmp = 0;
      const std::string body = printForwardZeroBody(fun, n_tmp);

      std::string batch_body;
      batch_body.reserve(body.size() + body.size() / 4);
      for (std::size_t start = 0; start < body.size();)
      {
        std::size_t end = body.find(';', start);
        if (end == std::string::npos)
        {
          if (body.find_first_not_of(" \t\n", start) != std::string::npos)
            return std::string();
          break;
        }
        if (!rewriteBatchStatement(
              body.substr(start, end - start), Traits::literalSuffix(), batch_body))
          return std::string();
        start = end + 1;
      }

      const std::string T = Traits::typeName();
      const std::string fun_name = function_name + "_forward_zero_batch";

      std::ostringstream s;

      writeVectorMathPreamble<Scalar>(s);
      s << "\n"
           "int "
        << fun_name
        << "_width(void) { return CGV_W; }\n"
           "\n"
           "void "
        << fun_name << "(" << T << " const * in, " << T
        << " * out, unsigned long n_blocks)\n"
           "{\n"
           "   unsigned long b;\n"
           "   cgv_t v["
        << n_tmp
        << "];\n"
           "   for (b = 0; b < n_blocks; ++b)\n"
           "   {\n"
           "   cgv_u const * x = (cgv_u const *)(in + b * "
        << fun.Domain()
        << "ul * CGV_W);\n"
           "   cgv_u * y = (cgv_u *)(out + b * "
        << fun.Range() << "ul * CGV_W);\n"
        << batch_body
        << "   }\n"
           "}\n";
      return s.str();
    }

  } // namespace internal
} // namespace pinocchio
