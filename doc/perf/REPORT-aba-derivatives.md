# ABA derivatives: the two products by Minv

Two commits on the local branch `mgeisert/perf-aba-derivatives-products`, on top of local `devel` (`5bb47eec5`). Nothing is pushed.

| Commit | Subject |
|---|---|
| `aa5d57bf0` | Skip the zero blocks in the Minv products of the ABA derivatives |
| `0a2ea8e10` | Do the Minv products of the generated ABA derivatives with Eigen |

## 1. Summary

`computeABADerivatives` ends with two matrix products, `ddq_dq = -Minv * dtau_dq` and `ddq_dv = -Minv * dtau_dv`. Code generation printed them as scalar statements.

- **Generated code, one call: 16–35% faster on floating-base robots.** The generated function now stops at `dtau_dq`, `dtau_dv` and `Minv`, and `evalFunction` does the products with Eigen. Before this, the generated ABA derivatives were slower than online Pinocchio on these robots.
- **Generated code, batch: unchanged, on purpose.** In the batched function the products already run with SIMD across the samples, which is 40% faster than one Eigen product per sample. The library keeps them there.
- **Small or fixed-base robots: unchanged.** A 7-DoF arm keeps the products in the generated code (4–8% faster there); a fixed-base G1 is within 3% either way.
- **Online: 0–5% faster.** The product skips the zero blocks of `dtau_dq` and `dtau_dv`. This is the "skip the zeros" idea; it gives much less than I estimated (section 4).

Setup as in the other reports: Intel Core Ultra X7 358H, timings on P-core 2, AVX2, clang `-O3 -march=native` for generated code, 64 random inputs, best of 11 interleaved rounds (online: best of 5 runs of before and after, alternated). Noise is about ±5%.

## 2. Generated code, one call (ns)

| Robot | DoF | Before (products generated) | Products by Eigen, dense | Products by Eigen, blocks | New default | Online (after) |
|---|---|---|---|---|---|---|
| Panda | 7 | 1354 | 1440 (+6%) | 1463 (+8%) | 1354 (products kept) | 2333 |
| Unitree Go2, free flyer | 18 | 4630 | 3906 | 3900 (**−16%**) | 3900 | 5683 |
| Unitree G1, fixed base | 29 | 7661 | 8169 (+7%) | 7873 (+3%) | 7873 | 12228 |
| Unitree G1, free flyer | 35 | 19576 | 13738 | 13627 (**−30%**) | 13627 | 16575 |
| Talos, free flyer | 38 | 22346 | 15564 | 14603 (**−35%**) | 14603 | 17926 |
| G1 with hands, free flyer | 49 | 41289 | 26635 | 26651 (**−35%**) | 26651 | 29144 |

- **Why the base matters.** With a free flyer, `Minv` is dense and `dtau_dq` is about half full, so the products are large: 44000 of the 78600 multiplications of the G1. On a fixed base they are 27% of the operations, and the generated version is as fast as Eigen plus its call overhead.
- **The default follows the size of the products.** They are generated when they have fewer than 5000 multiplications (Panda: 700), and left to Eigen otherwise (Go2: 7800, fixed G1: 15000, floating G1: 45000). `setGenerateProducts(bool)` overrides this.
- **Hoisted trigonometry changes none of this** (within 3%; raw results in `aba-deriv-products/results/*_hoist.txt`).
- **Before this change, generated code was slower than online** on the three large floating-base robots (G1: 19.6 against 16.8 µs).

## 3. Generated code, batch (ns per sample, 4 samples per SIMD call, 64 samples)

| Robot | Products in the batched code (kept, default) | Batched without products + dense Eigen per sample | Same, blocks |
|---|---|---|---|
| Panda | 369 | 538 (+46%) | 544 |
| Go2 | 1351 | 1970 (+46%) | 1965 |
| G1, fixed base | 2781 | 5391 (+94%) | 4864 |
| G1, free flyer | 6863 | 9572 (+39%) | 9300 |
| Talos | 7941 | 11134 (+40%) | 10153 |
| G1 with hands | 16399 | 21996 (+34%) | 21901 |

So the batched function keeps the products. The library records two tapes when both functions are built: one without the products for one sample, one with them for the batch (`CodeGenBase::batchFunction`). The default library measures the same as the first column (within 1%).

## 4. Online, and the zero-skipping product

`internal::minusMinvTimesTorquePartial` cuts the tree in segments (chains between branch points). For a segment S with descendants D, the non-zero blocks of `dtau` are (S, S), (D, S) and (S, D): three dense Eigen products per segment at most.

**The product alone** (ns, one product, column-major matrices; `aba-deriv-products/pbench.cpp`):

| Robot | DoF | Non-zeros | Dense | Blocks |
|---|---|---|---|---|
| Panda | 7 | 100% | 75 | 78 |
| Go2 | 18 | 67% | 327 | 508 (+55%) |
| 4 Pandas | 28 | 25% | 845 | 450 (−47%) |
| G1, fixed base | 29 | 31% | 1013 | 772 (−24%) |
| G1, free flyer | 35 | 53% | 1883 | 1775 (−6%) |
| Talos, free flyer | 38 | 48% | 2309 | 1767 (−23%) |
| Centauro | 45 | 37% | 3861 | 2431 (−37%) |
| Tiago | 48 | 38% | 4332 | 2689 (−38%) |
| G1 with hands | 49 | 47% | 4761 | 4550 (−4%) |
| Talos with grippers | 50 | 43% | 5163 | 4556 (−12%) |

Below 24 DoF the function keeps the dense product, because of Go2.

**`computeABADerivatives` online** (ns, before → after):

| Robot | ABA derivatives | RNEA derivatives (unchanged code, shows the noise) |
|---|---|---|
| Panda | 2336 → 2333 | 2058 → 2031 |
| Go2 | 5665 → 5683 | 4187 → 4176 |
| G1, fixed base | 12622 → 12228 (−3%) | 8996 → 8945 |
| G1, free flyer | 16820 → 16575 (−1.5%) | 10227 → 10184 |
| Talos, free flyer | 18866 → 17926 (−5%) | 12228 → 11267 |
| G1 with hands | 29485 → 29144 (−1%) | 15437 → 15418 |

- **The gain is small, and partly inside the noise.** On Talos the unchanged RNEA derivatives moved by 8% between the two binaries.
- **My earlier estimate was wrong.** I expected about half the product time on the G1. Eigen's dense product is already efficient at these sizes, and each small product has a fixed cost of about 35 ns.
- **Other formulations were slower:** one rank-1 update per row, one matrix-vector product per run of rows, blocks per run of rows, and a hand-written kernel (all in `pbench.cpp`).

## 5. Correctness and tests

- **Benchmarks:** every timed variant is checked against online Pinocchio; the maximal relative error is the same with and without the products in the generated code (1e-10 on the floating-base G1, which the generated code had before too).
- **`unittest/aba-derivatives`:** new case comparing the block product with the dense one, in both storage orders, with and without the size threshold, and checking that the skipped entries are exactly zero.
- **`unittest/cppadcg/algorithms`:** the generated ABA derivatives against online, for the three configurations (default with a batched function, default without, products generated), the raw outputs, `evalFunctionBatch`, and the default on a small arm.
- **Passing:** `aba-derivatives`, `cppadcg/algorithms`, `cppadcg/batch`, `cppadcg/basic`, `cppadcg/scalar-optimizations`, `cppad/derivatives`.
- **Not run:** `cppad/algorithms` does not link in the header-only harness (missing CppAD symbols, unrelated to this change); the full CMake suite and the Python bindings, as before.
- **Test time:** the new test compiles its generated libraries with `-O0`. With the default `-Ofast`, gcc took 7 minutes on the three libraries; now 13 seconds.

## 6. Things to know

- **Raw outputs.** Someone calling `evalForwardZero` directly on `CodeGenABADerivatives` gets `(dtau_dq, dtau_dv, Minv)` column-major when the products are not generated, instead of `(ddq_dq, ddq_dv, Minv)` row-major. `evalFunction` and `evalFunctionBatch` return the same results as before.
- **Settings benchmark.** `pinocchio-benchmark-timings-cg-settings` now does the products for the one-sample variants of `aba-derivatives`, so they are compared with the batched function on the same outputs. On the floating-base G1 its default tolerance of 1e-10 rejects the hoisted and batched variants (errors of 1.4e-10 and 1.6e-10); pass `--tolerance 1e-8`. With it: 14.6 µs one call, 6.2 µs per sample batched.

## 7. Where things are

- **Code:** `include/pinocchio/src/algorithm/aba-derivatives.hxx` (the product), `code-generator-algo.hxx` (`CodeGenABADerivatives`), `code-generator-base.hxx` (`batchFunction`), `benchmark/timings-cg-settings.cpp`, `unittest/aba-derivatives.cpp`, `unittest/cppadcg/algorithms.cpp`.
- **Lab,** in `/home/mgeisert/pinocchio-perf-lab/aba-deriv-products/`:
  - `dabench.cpp`, `build.sh`, `run.sh`: the benchmark. `run.sh` expects a `before/include` directory (`git archive devel include`).
  - `results/`: final raw results. `results_v1/`: a first, partial pass with an earlier version of the code.
  - `pbench.cpp`: the product alone, all formulations.
  - `dsplit.cpp`: operation counts of the derivative functions. `dexp.cpp`: the first experiment.
  - `cgset_build.sh`: builds the settings benchmark outside CMake.
