# Faster single-call generated code: hoisted trigonometry, Clang, rounded model constants

Branch `mgeisert/perf-codegen-scalar`, on top of `mgeisert/perf-simd-batch` (the batched-SIMD work) in a local worktree.
It is local only and not pushed.

This report covers code generation for **one evaluation at a time**, i.e. the latency of one call. The batched SIMD path, for many samples at once, is in the main thread's report.

## 1. Summary

Four commits:

| Commit | Change | Effect (`-O3 -march=native`) |
|---|---|---|
| `324b338fb` | Share the body printer and vector preamble of the batched generator | Refactor, no change |
| `409324241` | **Hoisted trigonometry**: all joint `sin`/`cos` computed first, by SIMD blocks with libmvec. Opt-in, `setHoistTrigonometry(true)` | RNEA −16 to −25%, CRBA −13 to −20%, ABA −5 to −7% |
| `145f04240` | Document and test **Clang** as the compiler of generated code | CRBA −14 to −17%, RNEA/ABA −1 to −8% |
| `078ed251a` | **`roundModelConstants`**: remove rounding noise (2.2e-16 instead of 0) from the model before generating code | Panda RNEA −6%, CRBA −8%; no effect on G1 |

**All three together**, ns per call on one P-core:

| | gcc `-O3 -march=native` before | clang + hoisted + rounded | Gain |
|---|---|---|---|
| Panda RNEA | 131 | 85 | **−35%** |
| Panda ABA | 340 | 258 | −24% |
| Panda CRBA | 162 | 105 | **−35%** |
| Unitree G1 RNEA | 568 | 379 | **−33%** |
| Unitree G1 ABA | 1957 | 1822 | −7% |
| Unitree G1 CRBA | 689 | 409 | **−41%** |

**ABA on a humanoid gains little.** Its code doesn't fit in the CPU's instruction cache, and that is the subject of the next step (section 7).

## 2. Setup

- **Machine:** Intel Core Ultra X7 358H.
  - All timings run on P-core 2 (`taskset -c 2`) with nothing else on the P-cores.
  - All builds run on the E-cores (4–15).
  - Instruction cache: 64 KB L1i per P-core.
- **Compilers:** GCC 15 and Clang 21.
- **Models:**
  - Franka Panda: 7 revolute joints.
  - Unitree G1 with a fixed base: 29 revolute joints.
  - "Panda ×4": a synthetic model of 4 Panda arms on one base, 28 joints. It has Panda's per-joint work with 4× the code, which separates code-size effects from robot structure.
- **What is timed:**
  - Forward-only libraries (no Jacobian) through Pinocchio's `CodeGenRNEA` / `CodeGenABA` / `CodeGenCRBA` and `evalForwardZero`.
  - Inputs cycle through 64 random states.
  - Each number is the best of 5 interleaved rounds. Rounds agree to within about 1%.
- **Hardware counters:** cycles, instructions, instruction-cache stall cycles, uop-cache vs legacy-decoder uops, and store-forwarding blocks. They come from `perf stat` on the P-core PMU.

## 3. Where the time goes in generated code: the analysis behind the changes

Before changing anything, I analysed the generated code itself.

**1. The arithmetic dependency chain doesn't limit big robots.**
- I parsed the generated C and computed its critical path, using P-core latencies (add 2 cycles, multiply/FMA 4).
- **G1:** the critical path is 240–980 cycles, while a call takes 2,400–8,000. There are 7–16 independent operations available at any time.
- **Panda:** the critical path and the arithmetic-throughput bound are about equal.
- Either way, measured time is 1.7–2.2× above the pure-arithmetic bound, and that gap is the overhead to remove.

**2. Memory traffic is not the problem.**
- 65–80% of the generated instructions have a memory operand, because the temporaries are spilled to the stack.
- But the stack fits in L1, and the counters show about 0.1 store-forwarding blocks per call.
- The CPU runs RNEA and CRBA at **3.6–4.2 instructions per cycle**, close to its practical peak. So these functions can only get faster by executing **fewer instructions**.

**3. The trigonometry is the largest removable overhead.**
- The generated code computes each joint's sine and cosine with one scalar `sincos` libm call: gcc merges the `sin` and `cos` calls.
- Timed alone, these calls are **22–28% of RNEA and CRBA** and 10–11% of ABA, on both Panda and G1.
- libmvec computes 4 angles per call (AVX2), about 2.3× cheaper in total.

**4. Rounding noise in models costs real operations.**
- Code generation drops multiplications by an exact 0 and 1, but not by 2.2e-16.
- The Panda model has such noise in its rotations: it accounts for **16% of RNEA's operations** (716 → 604) and 8% of CRBA's. G1's model has none.

**5. ABA on big robots is limited by the instruction cache, not by arithmetic.**
- With `-march=native`, ABA's generated code is 27 KB on Panda but 120–132 KB on G1 and Panda ×4, twice the 64 KB instruction cache.
- The counters show **35–46% of cycles stalled on instruction-cache misses**, and instructions per cycle drop to 2.3–2.6.
- Its cost per DoF grows from 49 ns (Panda) to 62 ns (Panda ×4) and 67 ns (G1).
- RNEA (40–44 KB) and CRBA (51–55 KB) still fit and show no such stalls.

**6. `-O2` / `-O3` / `-Os` don't change this.**
- `-O2` and `-O3` give byte-identical code: straight-line code has no loops for `-O3` to work on.
- `-Os` gives slightly *larger* code.
- `-Ofast` adds about 10% arithmetic instructions.

## 4. The changes, one by one

### 4.1 Refactor of the batched generator, `324b338fb`

`printForwardZeroBody` (the generated statements without comments) and `writeVectorMathPreamble` (the SIMD vector type and the libmvec math functions) move out of `generateForwardZeroBatchSource`, so the hoisted generator can reuse them. The preamble now also defines `CGV_HAVE_MVEC` when `sin` and `cos` come from libmvec. There is no functional change, and the batch tests pass on this commit.

### 4.2 Hoisted trigonometry, `409324241`

**What:** with `setHoistTrigonometry(true)` before `initLib`, the library gets an additional function, `<function>_forward_zero_hoisted(const Scalar * x, Scalar * y)`.
- It holds the same statements as the normal generated function, except that every `sin(x[k])` and `cos(x[k])` of an input becomes a read from a small array.
- That array is filled at the start, by SIMD blocks of libmvec calls: 4 angles per call with AVX2, 8 with AVX-512 and 2 with SSE.
- Without libmvec (not x86-64 glibc), it falls back to a plain `sin`/`cos` loop.
- `evalForwardZero` uses this function when the library has it. That only happens when there are no atomic functions; otherwise the previous path is kept.
- The work lives in a new header, `code-generator-hoisted.hxx`. Libraries generated before this change, without the function, keep working.

**Why:** fewer instructions in total. libmvec's vector `sin`/`cos` cost less per angle than scalar `sincos`, and removing the call from the middle of the code saves the spills around it. On G1 CRBA with `-march=native`, instructions per call drop from 11.3k to 8.5k (−25%).

**Effect** (ns per call, P-core 2, same compiler and flags, hoisting off vs on):

| | gcc `-O3 -march=native` | + hoisted | gcc `-Ofast` (default flags) | + hoisted |
|---|---|---|---|---|
| Panda RNEA | 131 | 110 (**−16%**) | 143 | 115 (−19%) |
| Panda ABA | 340 | 316 (−7%) | 368 | 366 (−1%) |
| Panda CRBA | 162 | 142 (**−13%**) | 170 | 149 (−12%) |
| Panda ×4 RNEA | 519 | 390 (**−25%**) | 615 | 498 (−19%) |
| Panda ×4 ABA | 1760 | 1655 (−6%) | 2686 | 2718 (+1%) |
| Panda ×4 CRBA | 686 | 548 (**−20%**) | 784 | 815 (**+4%**) |
| G1 RNEA | 568 | 446 (**−21%**) | 622 | 533 (−14%) |
| G1 ABA | 1957 | 1853 (−5%) | 2908 | 2910 (0%) |
| G1 CRBA | 689 | 560 (**−19%**) | 1054 | 1203 (**+14%**) |

**Why it is opt-in:**
- **The regression:** with the default flags (`-Ofast`, no `-march`), the code uses SSE instructions and is about 50% larger, e.g. G1 CRBA is 16k instructions and 82 KB. It no longer fits the instruction cache.
- **What the counters show:** hoisting still removes 10% of the instructions, but it doubles the instruction-cache stall cycles (380M → 650M over the run), so G1 CRBA gets 14% slower.
- **My explanation:** while each scalar `sincos` call runs, the CPU's instruction prefetcher fetches the code that follows, which hides the misses. Hoisted, the code streams without those pauses and the misses show.
- **The rule:** hoisting is a clear win when the function fits in the instruction cache (every case with `-march=native`), and can lose when it doesn't. A default-on change that slows one default configuration by 14% isn't acceptable, so it's opt-in, and `setHoistTrigonometry` documents when to enable it.

**Accuracy:** libmvec's `sin`/`cos` are within 4 ulp. Outputs match the non-hoisted function and online Pinocchio to within 1e-13 relative.

### 4.3 Clang as the compiler, `145f04240`

**What:**
- `loadLib(true, compiler_path, flags)` already took a compiler path, used through CppADCodeGen's GCC driver.
- I checked that Clang works through it unchanged: same flags, same `-lmvec -lm` link options.
- The commit documents this on `compileLib` and adds a test (gcc vs clang outputs, skipped when `/usr/bin/clang` is missing).

**Effect** (ns per call, `-O3 -march=native`):

| | gcc | clang | clang + hoisted + rounded |
|---|---|---|---|
| Panda RNEA / ABA / CRBA | 131 / 340 / 162 | 125 / 314 / 139 | **85 / 258 / 105** |
| Panda ×4 | 519 / 1760 / 686 | 499 / 1744 / 589 | **311 / 1549 / 368** |
| G1 | 568 / 1957 / 689 | 520 / 1864 / 570 | **379 / 1822 / 409** |

- **On its own,** Clang gains 1–8% on RNEA/ABA and 14–17% on CRBA.
- **Combined with hoisting it gains more:** on Panda RNEA, hoisting alone gives −16% and Clang alone −5%, but together with rounding they give −35%. In my standalone tests, Clang schedules the straight-line code after hoisting better than GCC.
- **No default change:** GCC stays the default, because Clang isn't always installed. Clang is documented as the faster choice.

### 4.4 `roundModelConstants`, `078ed251a`

**What:** `roundModelConstants(model, tolerance = 1e-12)` returns a copy of the model in which the entries of the joint placements (rotation, translation) and of the body inertias (lever, rotational inertia) within `tolerance` of 0, 1 or −1 are set to exactly that value. It is meant for use before building the CodeGen objects:

```cpp
const Model rounded = pinocchio::roundModelConstants(model);
CodeGenRNEA<double> rnea_cg(rounded);
```

**Why:** URDF exporters write rotations by π/2 as rpy angles, which leaves 2.2e-16 instead of 0. Code generation can only remove operations on exact zeros and ones.

**Effect:**
- **Panda:** RNEA −6% and CRBA −8% (−22% and −20% together with hoisting); ABA −1%.
- **G1:** none, since its model has no noise. The benefit depends on how the URDF was written.
- **Accuracy:** outputs change at the 1e-16 level relative to the unrounded model. The test checks RNEA against the noisy model to within 1e-12.

**Not covered:** joint axes inside the joint models (`RevoluteUnaligned`, `PrismaticUnaligned`) and frame placements, which don't enter the dynamics.

## 5. Correctness and tests

- **New test `unittest/cppadcg/scalar-optimizations.cpp`,** registered with `add_cppadcg_unit_test`:
  - Hoisted vs generic vs non-hoisted evaluation of RNEA, ABA and CRBA, on `manipulator` (revolute) and `humanoidRandom` (free-flyer + revolute). It also checks that the hoisted function is loaded only when requested.
  - GCC vs Clang outputs, when Clang is installed.
  - `roundModelConstants`: noise on the exact 0 / ±1 entries is removed exactly, a zero tolerance changes nothing, and RNEA is unchanged to within 1e-12.
- **Results:**
  - On HEAD, `cppadcg/scalar-optimizations`, `cppadcg/batch`, `cppadcg/basic` and `cppadcg/algorithms` all pass. `algorithms` covers the RNEA, ABA, CRBA, Minv and derivatives code generators.
  - The intermediate commits pass on their own: `324b338fb` (batch, basic) and `409324241` (scalar-optimizations, batch).
- **Benchmark correctness:** in every configuration, generated RNEA and ABA match online Pinocchio on the *unrounded* model to within 2e-13 relative.
- **Not run:** the full CMake test suite and the Python bindings. As before, the tests are built header-only against the `pin` wheel's dependencies.

## 6. Other findings (not code changes)

- **Derivatives** (ns per sample, `-O3 -march=native`):

| | Online | Codegen (Pinocchio analytic derivatives traced) | Codegen batched ×4 | Codegen of CppAD's Jacobian |
|---|---|---|---|---|
| Panda RNEA derivatives | 2337 | 725 | 225 | 1239 |
| Panda ABA derivatives | 2659 | 1376 | 351 | 5994 |
| G1 RNEA derivatives | 10135 | 4790 | 2059 | 6312 |
| G1 ABA derivatives | 13979 | 7279 | 2703 | 51129 |

  - Use `CodeGenRNEADerivatives` / `CodeGenABADerivatives`, never the CppAD Jacobian of `CodeGenRNEA`/`ABA`. For G1 ABA, the Jacobian library is 3.4 MB and 3.7× slower than online.
  - The analytic derivative libraries for G1 are 330–500 KB, far over the instruction cache. That probably explains why codegen gains only 2× on G1 against 2–3× on Panda; I didn't take counters on these.
  - The codegen RNEA derivatives return M (`dtau_da`) with only the upper triangle filled, as online.
- **Operation count:** codegen ABA does 227–249 multiplications per joint. The best hand-optimized revolute serial-chain ABA I found is about 224n − 259 multiplications ([NPS thesis](https://calhoun.nps.edu/server/api/core/bitstreams/7b7d1160-592f-4574-9be4-d8ec89d6ff73/content); the scan is partly garbled). So algebraic simplification of the generated code, the CasADi-fork idea, could gain ABA at most about 15–20%. I found no reliable published count for RNEA.

## 7. Next step (separate report)

**Shrink ABA's generated code for big robots**, since its time on G1 is dominated by instruction-cache misses:
- Compute the articulated inertia's symmetric 6×6 blocks once: 21 distinct entries instead of 36, roughly a third less ABA code. This is an implementation change, not a new algorithm.
- Re-measure the instruction-cache stalls.
- Apply the same to the derivative functions.

Once ABA fits in the instruction cache, hoisting can also be considered as a default.

## 8. Where things are

- **Commits:** `324b338fb..078ed251a` on `mgeisert/perf-codegen-scalar`.
- **New headers:**
  - `include/pinocchio/src/codegen/cppadcg/algorithm/code-generator-hoisted.hxx`;
  - `include/pinocchio/src/codegen/cppadcg/algorithm/round-model-constants.hxx`.
- **Benchmarks and analysis tools,** in `/home/mgeisert/pinocchio-perf-lab/` (temporary, so copy what you want to keep):
  - `opt/optbench.cpp` and `opt/raw.txt`: the before/after timings in this report;
  - `size/critpath.py`, `size/measure.py` and `size/src/`: critical path, code size and the dumped generated sources;
  - `lab/`: standalone kernels, gcc vs clang, and `counters.py` for the hardware counters;
  - `deriv/derivbench.cpp` and `deriv/results.txt`: derivatives.
- **Unrelated:** an untracked `uv.lock` in the worktree, created by an earlier run of `uvx` inside the repo. It isn't committed.
