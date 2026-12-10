# Pinocchio lean-kernel changes: what they do and what they gain

Branch `mgeisert/perf-lean-kernels` in a local worktree.
It is local only and not pushed. Pinocchio's CONTRIBUTING.md does not accept contributions from AI agents.

## 1. Summary

Seven commits sit on top of `devel`, plus the two bug fixes made in the side thread.

| # | Commit | Change | Helps online | Helps codegen |
|---|---|---|---|---|
| 0 | `fb56b129a` | Link code-generated libraries with libm and libmvec (**bug fix**) | – | Needed: without it, G1 codegen fails to load |
| 1 | `6c411767d` | Allow joint `calc()` to be inlined (`PINOCCHIO_DONT_INLINE` now opt-in) | ~0–3%, within noise | – |
| 2 | `7f2fa21ee` | `liMi = placement * jointTransform` computed in place | **RNEA −11 to −13%, CRBA −4 to −8%** | Panda RNEA ~−8%, otherwise ~0 |
| 3 | `8fa2c6f3f` | Small spatial operations computed in local `Vector3`s | **RNEA a further −8 to −10%**, WORLD ABA −5 to −7% | ~0 |
| 4 | `88c75b413` | ABA articulated-inertia transform without 6×6 temporaries | LOCAL ABA 0 to −10% (depends on code layout) | ~0 |
| 5a | `ec8c8e042` | `compileLib` accepts several options, so `-O3 -march=native` works | – | **G1 ABA −33%, CRBA −30%, RNEA −10%** |
| 5b | `b58d385af` | Call the generated `forward_zero` function directly | – | 1–3 ns per call (−1 to −2% on Panda) |

**From `devel` to HEAD, online** (interleaved A/B, best of 7 rounds):

| Model | RNEA | ABA LOCAL | ABA WORLD | CRBA LOCAL | CRBA WORLD |
|---|---|---|---|---|---|
| Panda (nv=7) | 500 → 398 ns (**−20%**) | 984 → 943 (−4%) | 956 → 879 (−8%) | 294 → 273 (−7%) | 425 → 394 (−7%) |
| Unitree G1, fixed base (nv=29) | 2047 → 1639 (**−20%**) | 4300 → 3715 (**−14%**) | 4045 → 3872 (−4%) | 1240 → 1162 (−6%) | 1760 → 1582 (−10%) |
| Talos, free-flyer (nv=38) | 2479 → 1948 (**−21%**) | 4923 → 4476 (−9%) | 4810 → 4571 (−5%) | 1575 → 1519 (−4%) | 2129 → 1967 (−8%) |

**Codegen, `devel` (`-Ofast`, generic call) → HEAD (`-Ofast -march=native`, direct call):**

| Model | RNEA | ABA | CRBA |
|---|---|---|---|
| Panda | 154 → 128 ns (−17%) | 371 → 306 (−18%) | 175 → 157 (−10%) |
| G1 | 585 → 513 (−12%) | 2658 → 1717 (**−35%**) | 1070 → 749 (**−30%**) |

Nearly all of the codegen gain comes from compiling for the host CPU, not from the C++ kernel changes.

**Correctness:**
- Every stage reproduces the baseline RNEA τ, ABA `ddq` / `data.a` (LOCAL and WORLD) and CRBA M to within 4e-13 relative error. The differences are only reassociation.
- Codegen agrees with online to within 2e-13.
- 19 unit-test suites pass on HEAD.

## 2. Setup and how to read the numbers

- **Machine:** Intel Core Ultra X7 358H (Panther Lake). P-cores 0–3, AVX2/FMA, no AVX-512. GCC 15.
- **Benchmark build:** `-O3 -march=native -DNDEBUG`.
- **Pinning:** timing runs on core 2 (`taskset -c 2`) with nothing else compiling.
- **Pinocchio headers:** used header-only, straight from each commit (`git archive`), with Eigen, Boost and CppADCodeGen from the `pin` wheel.
- **Models:**
  - Panda: 7 revolute joints.
  - Unitree G1 with a fixed base: 29 revolute joints.
  - Talos: free-flyer plus 32 revolute joints, nq=39 and nv=38. Talos is online only.
- **Measurement:** each number is the best of 9 repetitions of 200k calls (Panda) or 40–50k calls (G1, Talos). Inputs cycle through 64 random states, to avoid a single hot input.
- **Code layout causes ±5–12% swings.**
  - Moving unrelated code changes alignment and branch-predictor aliasing. A single build can swing by ±5–12% with no code change in that path.
  - Example: s4 and s5b have identical online kernels. Single runs gave Panda RNEA 399 vs 435 ns for them.
  - The online numbers above therefore come from `abtest.py`, which runs all stages interleaved for 7 rounds and keeps each one's best. Even so, read single-percent differences (and ABA in particular) as ±3–5%.
  - RNEA and CRBA gains are stable across every run. ABA results move around more.
- **Codegen numbers** come from one pinned run per variant. Their noise is about ±3–5%; for example, s1 has a −6% Panda ABA codegen result although it can't change the generated code.

## 3. The changes, one by one

### 0. Link the generated libraries against libm and libmvec (bug fix), `fb56b129a`

**The problem.** CppADCodeGen's generated C calls `sin`/`cos`, and the default `-Ofast` turns on `-ffast-math`. GCC can then replace pairs of `cos` calls with libmvec's vector variant `_ZGVbN2v_cos`, but the shared library was never linked against libm or libmvec:
- Plain libm symbols only resolved because the host program happened to have libm loaded.
- The libmvec symbol made `dlopen` fail outright.

It showed up on G1 as soon as stage 2 changed the RNEA expression slightly. It's a latent bug in `devel`, not something our changes caused.

**The fix.**
- Add `-lmvec -lm` (libmvec on glibc x86-64 only).
- Pass them with `--no-as-needed`. CppADCodeGen puts linker flags *before* the object files, so Ubuntu's default `--as-needed` would otherwise drop the libraries.

**Effect:** correctness only. All benchmark stages include this commit, so codegen on G1 works for every stage, including the baseline.

### 1. Allow joint `calc()` to be inlined, `6c411767d`

**What:** `calc()` of the revolute, free-flyer, helical, spherical and mimic joints was marked `PINOCCHIO_DONT_INLINE`. It now uses `PINOCCHIO_JOINT_CALC_ATTRIBUTE`, which stays empty unless `PINOCCHIO_JOINT_CALC_DONT_INLINE` is defined. The old behaviour is still available through that define.

**Why it could help:** a forced out-of-line call per joint and per pass blocks optimization across the joint update and the algorithm step around it.

**Online effect:** −0 to −3% on RNEA, and nothing outside the noise elsewhere. The `boost::variant` visitor already puts a call boundary around each joint, so removing the attribute alone doesn't unlock much. Separately, the dispatch cost itself was measured (with `attrib.cpp`) at only 0–4%.

The commit is kept because it has no downside at runtime and it lets the later changes inline fully. The opt-out flag covers anyone who relied on it for compile time or code size.

**Codegen effect:** none. CppAD records the operations, not the calls.

### 2. Compute `liMi` in place, `7f2fa21ee`

**What:** every algorithm computed `data.liMi[i] = model.jointPlacements[i] * jdata.M()`:
- This builds a temporary `SE3` (a 3×3 product plus a translation), then copies its 12 doubles into `liMi[i]`.
- `liMi[i]` is read again right away, so the CPU stalls on store-to-load forwarding of data it just wrote.

The new `placementTimesJointTransform(placement, M, res)` writes into `res` directly:
- The generic version keeps the old expression.
- `TransformRevoluteTpl` gets an overload that uses its structure. The joint is a rotation by θ about one axis with no translation, so the product's axis column equals the placement's column, and the translation equals the placement translation.
- Only the two other columns are recomputed, both directly (for example `c*col1 − s*col0`), instead of deriving the third one with a cross product.

All 34 call sites are switched over: RNEA, ABA, CRBA, kinematics, Jacobians, derivatives, PV, Delassus, composite joints and loop-constrained ABA.

**Online effect:** RNEA −11 to −13% and CRBA −4 to −8% on all three models. ABA is mixed: LOCAL −4 to −10%, while WORLD G1 showed a +11% outlier that the next stage takes back. This is the biggest single online gain.

**Codegen effect:** Panda RNEA drops 152 → 140 ns (−8%). The generated code really has fewer operations, because the cross product is gone. On G1 the codegen numbers don't move beyond noise.

### 3. Small spatial operations in local `Vector3`s, `8fa2c6f3f`

**What:** these operations wrote their 6D output in several steps:
- `MotionDense::motionAction` (v × m);
- the motion `se3Action` / `se3ActionInverse`;
- the same three for `ForceDense` (v ×* f and the force actions);
- `Inertia * motion`.

For example, they stored the linear part, then read it back from the output vector to finish the angular part. Since the output might alias the input, the compiler has to actually store and reload it.

Each operation now computes its linear and angular parts in local `Vector3`s that stay in registers, then stores both once. As a side effect, the operations are now safe when the output aliases an input.

**Online effect:** RNEA a further −8 to −10%, bringing the total to −20%. ABA WORLD gains −5 to −7%; ABA LOCAL is roughly unchanged. CRBA is unchanged, since it barely uses these operations.

**Codegen effect:** none. The operations and their count are the same; only the memory traffic changed, and that doesn't exist in the generated straight-line code.

### 4. ABA articulated inertia without 6×6 temporaries, `88c75b413`

**What:** in the backward pass of ABA (LOCAL), `internal::SE3actOn` computed Xᵀ·Ia·X into a 6×6 matrix (36 doubles) that it returned by value. The caller then added it to `Yaba[parent]`.

The new code:
- Computes only the three distinct 3×3 blocks in local matrices, with P = [t]×:
  - A' = R·A·Rᵀ
  - C = R·B·Rᵀ − A'·P
  - D' = R·D·Rᵀ + P·C − (R·B·Rᵀ)ᵀ·P
- Adds them into the parent in place with `SE3actOn::addTo`.

`Yaba[i]` is also filled in place with `inertias[i].matrix(Yaba[i])` instead of copying a temporary. PV (2 sites) and the rigid-body Delassus operator use the same `addTo`.

**Online effect:** ABA LOCAL gains between 0 and −10%, depending on the run:
- The dedicated s3-vs-s4 A/B done earlier gave −8 to −10% on all three models.
- The final 6-stage A/B gives −8% on Talos and +1 to +2% (noise) on Panda and G1.
- The arithmetic barely changes. The gain is memory traffic, which is exactly what layout noise distorts.

The commit message currently says "8–10%"; "up to ~10%" would be more honest. RNEA, CRBA and ABA WORLD are unaffected, as they don't use this code.

**Codegen effect:** none.

### 5a. Several compile options in `CodeGenBase::compileLib`, `ec8c8e042`

**What:** `compileLib` / `loadLib` replaced CppADCodeGen's first compiler flag with `compile_options` as one argument. Passing `"-O3 -march=native"` therefore handed gcc a single invalid option. The string is now split on whitespace.

It's an API-compatible fix, and it's what makes a codegen compiler-flag choice possible at all from Pinocchio.

**Codegen effect.** Same generated code, compiled with different flags (HEAD, forward functions only):

| Flags | Panda RNEA | Panda ABA | Panda CRBA | G1 RNEA | G1 ABA | G1 CRBA |
|---|---|---|---|---|---|---|
| `-Ofast` (default) | 140 | 341 | 171 | 593 | 2660 | 1110 |
| `-O3` | 143 | 347 | 166 | 574 | 2600 | 1079 |
| `-O3 -march=native` | 126 | 321 | 181* | 528 | 1793 | 773 |
| `-Ofast -march=native` | **128** | **306** | **157** | **513** | **1717** | **749** |

\* Within noise: 159 ns in the s5a run with the same flags.

`-march=native` is what helps:
- With AVX2 and FMA, GCC vectorizes and fuses the long straight-line generated code, and the effect grows with the model size. ABA and CRBA have the most independent multiply-adds.
- `-O3` alone does nothing.
- `-Ofast` on top of `-march=native` adds a few percent through reassociation. Results stay within 1.3e-13 of online.

The catch: a library built with `-march=native` only runs on CPUs with the same instruction set. That's fine for a robot computing on its own machine. It shouldn't become the default for libraries that get shipped.

### 5b. Call the generated forward function directly, `b58d385af`

**What:** `evalFunction` went through `CppAD::cg::GenericModel::ForwardZero`, which adds two virtual calls, argument checks and `ArrayView` building. `CodeGenRNEA` / `CodeGenABA` then copied the output into `res`.

`loadLib` now looks up the generated `<function>_forward_zero` symbol and calls it directly. This only happens when the model has no atomic functions; otherwise the old path is kept. RNEA and ABA also write into `res` directly.

**Codegen effect:** about 1–3 ns per call. On Panda that's −1 to −2% (RNEA 141 → 140, ABA 344 → 341 with `-Ofast`; 127 → 126 and 325 → 321 with `-O3 -march=native`). On G1 it's lost in the noise. It's worth having only for small models called at high rates.

## 4. Online vs codegen: why the same change helps one and not the other

- **What helps online:** online Pinocchio is limited by **memory traffic and data dependencies**, not arithmetic.
  - Changes 2–4 win by avoiding temporaries, store-then-reload sequences and copies of SE3 and 6×6 objects.
  - The number of multiplications barely changes.
- **What helps codegen:** CppADCodeGen records the scalar operations into a graph and prints them as straight-line C with local variables. All of the above disappears in that process: temporaries, aliasing and copies. So the kernel changes leave codegen almost unchanged.
  - The exception is the Panda RNEA gain in stage 2, where the operation count really dropped.
  - What does matter for codegen is how the C gets compiled (5a), and the call overhead for small models (5b).
- **Gap between the two:** at HEAD, codegen is still 3× faster than online for RNEA (Panda 398 vs 128 ns, G1 1639 vs 513 ns). For ABA it's 3× on Panda and 2.2× on G1. The remaining online gap is dispatch, generic joint handling and loop/indexing overhead that codegen removes entirely.

## 5. Codegen compile time (benchmark harness only)

Pinocchio's `CodeGen*` classes generate and compile the Jacobian along with the forward function by default (`build_jacobian = true`). For these models, the Jacobian dominates both code generation and gcc time:

| Model | Forward + Jacobian (3 libraries) | Forward only (3 libraries) |
|---|---|---|
| Panda | ~20 s | ~1.5 s |
| G1 | ~90–110 s | ~4 s |

The benchmark therefore sets `build_jacobian = false`. The forward function is a separate C function, so its timing doesn't change.

This isn't in the commits. A possible follow-up would be a constructor option for it in Pinocchio, since `build_jacobian` is currently only a protected member.

To get faster runs, the benchmark was also reorganized into three phases:
1. Build the stage binaries in parallel.
2. Generate all codegen libraries in parallel, each in its own directory, because CppADCodeGen compiles in `./cppadcg_tmp`.
3. Time sequentially on core 2.

Phases 2 and 3 take about 4 minutes instead of 35+.

## 6. Correctness checks

- **Bit-level comparison with the baseline**, for every stage and model. The values compared are RNEA τ, ABA LOCAL `ddq` and all `data.a[i]`, ABA WORLD `ddq`, and the CRBA LOCAL and WORLD upper triangle, over 8 random states. Max relative error: Panda 4.4e-15, G1 3.9e-13, Talos 2.3e-13. This is pure floating-point reassociation.
- **Codegen against online** for each stage and flag set: at most 2.0e-13.
- **Unit tests**, built header-only from the worktree headers. All 19 pass on HEAD: `rnea`, `aba`, `crba`, `kinematics`, `joint-revolute`, `joint-generic`, `joint-composite`, `joint-mimic`, `spatial`, `pv-solver`, `delassus-operator-rigid-body`, `rnea-derivatives`, `aba-derivatives`, `frames`, `centroidal`, `constrained-dynamics`, `loop-constrained-aba`, `cppadcg/basic` and `cppadcg/algorithms`. The last one exercises the new link flags, the option parsing and the direct call.
- **Not run:** the full CMake test suite and the Python bindings. The C++ ABI mismatch with the `pin` wheel ruled out linking its compiled libraries. Running the CMake suite in a proper Pinocchio build is the remaining check before relying on this.

## 7. Tried and dropped

- **An identity-placement fast path** (`addLiMiAct` / `addLiMiActInv`, which skip the rotation when the joint placement is exactly the identity). Many URDF joints have an identity rotation, but the extra branch cost as much as it saved, and A/B results were within noise. Not committed.
- **Making joint dispatch cheaper** (a tag switch over compact concrete-joint arrays instead of `boost::variant`). Measured with `attrib.cpp`, it saves 0–4% of RNEA. That's not enough on its own to justify the restructuring.

## 8. What would go further

- **For codegen:**
  - Use `-march=native` (or a set target such as `-march=x86-64-v3`) when the library is built on the machine that runs it. That's −30% on G1 ABA/CRBA for free.
  - Expose `build_jacobian` / `build_forward` in the `CodeGen*` constructors, so users who only need the forward function don't wait for Jacobian compilation.
- **Online:** the remaining 2–3× gap to codegen calls for structural changes, not more micro-optimizations:
  - A revolute-specialized pass (the hand-written control kernel in `stagebench` is about 1.5× faster than HEAD on RNEA).
  - Structure-of-arrays storage for `liMi` / `oMi`.
  - Batching several states per call, so SIMD runs across states (the CPU / GPU direction from the earlier survey).

## 9. Where things are

- **Commits:** `fb56b129a..b58d385af` on `mgeisert/perf-lean-kernels`. History was rewritten once after the benchmarks, only to drop a stray `uv.lock` from the liMi commit; the tree content is unchanged.
- **Backup of the pre-reorder history:** branch `backup/perf-lean-kernels-pre-reorder`.
- **Benchmark harness and raw results**, in `<scratchpad>/bench/`:
  - `stagebench.cpp`: online + codegen benchmark with the correctness check.
  - `pipeline.sh`: the three-phase run.
  - `abtest.py`: the interleaved online A/B.
  - `results2/`: per-stage results and `ab_final.txt`.
- **Unit-test harness:** `<scratchpad>/ut/run_tests.sh`.

The scratchpad is temporary; copy anything worth keeping.
