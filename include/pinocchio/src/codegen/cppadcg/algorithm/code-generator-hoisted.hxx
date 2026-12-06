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
    /// \brief Replaces in body each call sin(x[k]) and cos(x[k]) (or sinf / cosf) on an input
    ///        by cg_s[j] and cg_c[j], where j indexes the distinct inputs k in hoisted_inputs.
    ///
    inline std::string
    replaceInputTrigonometry(const std::string & body, std::vector<std::size_t> & hoisted_inputs)
    {
      std::string out;
      out.reserve(body.size());
      for (std::size_t k = 0; k < body.size();)
      {
        const bool at_identifier_start =
          k == 0 || !(std::isalnum(static_cast<unsigned char>(body[k - 1])) || body[k - 1] == '_');
        const bool is_sin = body.compare(k, 3, "sin") == 0, is_cos = body.compare(k, 3, "cos") == 0;
        if (at_identifier_start && (is_sin || is_cos))
        {
          // sin(x[ or sinf(x[, then digits, then ])
          std::size_t e = k + 3;
          if (e < body.size() && body[e] == 'f')
            ++e;
          if (body.compare(e, 3, "(x[") == 0)
          {
            std::size_t d = e + 3, d_end = d;
            while (d_end < body.size() && std::isdigit(static_cast<unsigned char>(body[d_end])))
              ++d_end;
            if (d_end > d && body.compare(d_end, 2, "])") == 0)
            {
              const std::size_t input = std::stoul(body.substr(d, d_end - d));
              std::size_t j = 0;
              while (j < hoisted_inputs.size() && hoisted_inputs[j] != input)
                ++j;
              if (j == hoisted_inputs.size())
                hoisted_inputs.push_back(input);
              out += (is_sin ? "cg_s[" : "cg_c[") + std::to_string(j) + "]";
              k = d_end + 2;
              continue;
            }
          }
        }
        out += body[k];
        ++k;
      }
      return out;
    }

    ///
    /// \brief Generates the C source of a zero-order forward function of fun in which the sine
    ///        and cosine of the inputs (e.g. the angles of revolute joints) are all computed at
    ///        the beginning, by SIMD blocks with libmvec when available.
    ///
    /// The generated code otherwise computes them one by one, with a call to the scalar math
    /// library for each joint (sincos), which is a large part of the evaluation time of
    /// functions such as RNEA or CRBA.
    ///
    /// The generated library then exports
    ///   void <function_name>_forward_zero_hoisted(const Scalar * x, Scalar * y),
    /// which evaluates fun on the inputs x and writes its outputs to y.
    ///
    /// \returns an empty string if fun computes no sine or cosine of an input.
    ///
    template<typename Scalar>
    std::string generateForwardZeroHoistedSource(
      CppAD::ADFun<CppAD::cg::CG<Scalar>> & fun, const std::string & function_name)
    {
      typedef CodeGenBatchScalarTraits<Scalar> Traits;

      std::size_t n_tmp = 0;
      std::vector<std::size_t> inputs;
      const std::string body = replaceInputTrigonometry(printForwardZeroBody(fun, n_tmp), inputs);
      if (inputs.empty())
        return std::string();

      const std::string T = Traits::typeName();
      const std::string sfx = Traits::mathSuffix();
      std::ostringstream s;
      writeVectorMathPreamble<Scalar>(s);
      s << "\n"
           "#define CG_NA "
        << inputs.size()
        << "\n"
           "/* padded to a whole number of SIMD registers */\n"
           "#define CG_NP ((CG_NA + CGV_W - 1) / CGV_W * CGV_W)\n"
           "\n"
           "static void cg_sincos("
        << T << " const * q, " << T << " * s, " << T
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
        << sfx << "(q[j]);\n"
        << "      c[j] = cos" << sfx
        << "(q[j]);\n"
           "   }\n"
           "#endif\n"
           "}\n"
           "\n"
           "void "
        << function_name << "_forward_zero_hoisted(" << T << " const * x, " << T
        << " * y)\n"
           "{\n"
           "   "
        << T << " v[" << n_tmp
        << "];\n"
           "   "
        << T
        << " cg_q[CG_NP], cg_s[CG_NP], cg_c[CG_NP];\n"
           "   int j;\n";
      for (std::size_t j = 0; j < inputs.size(); ++j)
        s << "   cg_q[" << j << "] = x[" << inputs[j] << "];\n";
      s << "   for (j = CG_NA; j < CG_NP; ++j)\n"
           "      cg_q[j] = 0;\n"
           "   cg_sincos(cg_q, cg_s, cg_c);\n"
        << body << "}\n";
      return s.str();
    }

  } // namespace internal
} // namespace pinocchio
