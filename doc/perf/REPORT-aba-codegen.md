# Smaller generated code for big robots: local convention, symmetric articulated inertias

Branch `mgeisert/perf-codegen-aba`, on top of `devel` (`078ed251a`, which has the scalar-codegen work) in a local worktree.
It is local only and not pushed.

This is item 4 of the previous report: shrink the generated ABA code, which on big robots spent a large part of its time waiting on the instruction cache.

## 1. Summary

Three commits, with two independent sources of gain:

| Commit | Change | What it affects |
|---|---|---|
| `579bef4f7` | New test: the generated ABA, CRBA, Minv and ABA derivatives against the online algorithms. No test compared them before. | Tests only |
| `560044ecd` | **Symmetric articulated inertias** (our change): for AD and code-generation scalars, the lower triangle of the 6×6 articulated inertias is no longer computed. No change for `double`. | ABA, Minv, ABA derivatives |
| `434eaccca` | **Convention switch** (a setting already in Pinocchio): `CodeGenABA` and `CodeGenCRBA` trace the LOCAL convention instead of WORLD. Outputs unchanged. | ABA, CRBA |

**The convention switch is the larger gain, and it doesn't depend on our other work.** On upstream Pinocchio (`origin/devel`), changing just those two lines gives:
- ABA −18% to −28%;
- CRBA −34% to −36%.

That's about the same as on our branch (section 5).

**ABA, gain from each change** (ns per call, one P-core, gcc 15, `-O3 -march=native`):

| | Before | Symmetric only (WORLD) | LOCAL only | Both (final) |
|---|---|---|---|---|
| Franka Panda (7 DoF) | 344 | 337 (−2%) | 280 (−18%) | 273 (−21%) |
| 4 Panda arms (28 DoF) | 1760 | 1611 (−8%) | 1369 (−22%) | 1118 (−36%) |
| Unitree G1 (29 DoF) | 1961 | 1667 (−15%) | 1408 (−28%) | **1190 (−39%)** |

- **The two gains add up.** On top of LOCAL, the symmetric change takes another 3% (Panda), 18% (Panda ×4) and 15% (G1).
- **With clang the picture is the same.** G1 goes 1867 → 1678 (symmetric only) or 1323 (LOCAL only) → 1084 ns (both, −42%).

**Other algorithms:**

| | Gain | From |
|---|---|---|
| CRBA | −32% to −36% (gcc), −18% to −30% (clang + hoisted) | Convention switch only (the symmetric change doesn't touch CRBA) |
| Minv | −1% to −8% (gcc), up to −21% (clang + hoisted, Panda ×4) | Symmetric change only (Minv has no local implementation) |
| ABA derivatives | −1% to −3% | Symmetric change only (no local implementation) |

**Other results:**
- **Generated ABA on G1, both changes:** the code shrinks from 132 KB to 83 KB, instruction-cache stalls drop from 24% to 9% of cycles, and instructions per cycle rise from 2.55 to 3.03.
- **Online `double` code is unchanged:** identical timings, bit-identical results.
- **Generated outputs are unchanged too:** `ddq` and `M` are joint-space quantities, the same in either convention. They differ from before only by rounding (about 1e-14), and now match online Pinocchio more closely.

## 2. Setup

Same as the previous report:
- **Hardware:** Intel Core Ultra X7 358H. Timings run on P-core 2, builds on the E-cores 4–15.
- **Compilers:** GCC 15 and Clang 21.
- **Models:** Panda, Panda ×4 (4 Panda arms on one base) and Unitree G1 with a fixed base.
- **Method:** forward-only libraries through the Pinocchio CodeGen classes, inputs cycling through 64 random states, best of 3 rounds × 5 repetitions. Differences below about 2% are within noise.
- **Tools:**
  - `aba/cglab.cpp` builds and times one generated function and checks it against online Pinocchio.
  - `aba/opsplit.cpp` counts the operations of parts of the algorithms.
  - `aba/cgmatrix.sh` runs the whole matrix of variants, algorithms, compilers and models.
  - `up/uplab.cpp` does the same against upstream's API (section 5).

## 3. Analysis

### 3.1 Where ABA's operations go

The generated code is traced from Pinocchio's algorithm, so its operation count is the algorithm's, minus what CppAD can simplify. Multiplications of the world-convention ABA (`CodeGenABA` before this work) on G1:

| Multiplications per DoF | |
|---|---|
| Pass 1, kinematics (`oMi`, `J`, `ov`, `oa_gf`) | 44 |
| Pass 1, inertia to world frame (`oinertias`) | 34 |
| Pass 1, 6×6 matrix `oYaba` | 14 |
| Pass 1, `oh = I v` and `of = v × I v` | 38 |
| Backward pass and pass 2 | 118 |
| **Total** | **249** |

Two kinds of waste stood out:

1. **The world convention.** It expresses every body's inertia in the world frame in pass 1 (48 multiplications per DoF) and keeps about 50 values per joint alive until the backward pass. In world coordinates, the joint axis is a full 6-vector, so `U = Ia · S` costs 36 multiplications.
   - The local convention works in each joint's frame. For a revolute joint, `U` is just a column of `Ia`.
   - The local convention does transform each articulated inertia to its parent frame, which costs more per transform. But the transform combines the model's constant placement with `Rz(q)`, and code generation simplifies constants.
2. **Symmetric matrices computed in full.** The articulated inertia `Ia` is symmetric, but its update `Ia -= U Dinv Uᵀ`, its transform and its addition to the parent compute all 36 entries.
   - CppAD merges identical expressions, but `Ia(j,k)` and `Ia(k,j)` are built in a different order (`U_j·Dinv·U_k` vs `U_k·Dinv·U_j`), so it can't tell that they are equal.

### 3.2 Why the code generators used WORLD

From the git history:
- **Until March 2020,** Pinocchio's ABA was the classic local-frame algorithm. Commit `9ac6ca705` (2020-03-13) replaced it with a world-frame version, probably because the analytical derivatives build on world-frame quantities. CRBA was world-frame then too.
- **The code generators called the default `aba()` and `crba()`,** so from 2020 they generated world-frame code.
- **In May 2024** (Pinocchio 3), `Convention::LOCAL` was added and made the default for online `aba()` and `crba()`. The code generators were set explicitly to `Convention::WORLD` (`26fcbe67f`, `d2fb282c9`, `c10469e9d`), most likely to keep their behavior unchanged.

The difference is invisible online: for `double`, the two conventions are within about 5% of each other, and neither is consistently faster. It only shows after code generation simplifies the constants.

### 3.3 What doesn't help

- **Compiler options.** `-O1/-O2/-O3/-Os`, `-fsched-pressure`, `-fno-tree-pre`, `-fno-tree-reassoc` and `-fno-tree-ter`: the best is −2%, and code size doesn't change.
- **Scalar temporaries instead of the `v[]` array.** No change: GCC and Clang already keep the array in registers.
- **Reordering the generated statements.** About 40% of the instructions are spill loads and stores, but the number of live values (180 per call on Panda, 340 on G1) comes from the algorithm's structure: what pass 1 leaves for the backward pass. CppADCodeGen already orders the code depth-first from the outputs. Spills only go down by computing fewer values, which is what both changes do.

## 4. The changes

### 4.1 Test of the code generators against online algorithms (`579bef4f7`)

- **The gap:** no unit test compared `CodeGenABA`, `CodeGenCRBA`, `CodeGenMinv` or `CodeGenABADerivatives` with the online algorithms.
  - `cppadcg/algorithms` traces CRBA by hand.
  - `cppadcg/batch` and `scalar-optimizations` compare generated functions with each other.
- **The new test:** a test case in `unittest/cppadcg/algorithms.cpp` compares the four generators with online Pinocchio, on `humanoidRandom` with a free-flyer (a branching tree). The Jacobians aren't generated, to keep the compile time down.

### 4.2 Symmetric articulated inertias (`560044ecd`, our change)

**What:** a helper in `aba.hxx`, `internal::symmetrizeIfSymbolic`:
- for scalars that aren't floating-point (CppAD, CppADCodeGen, CasADi), it copies the upper triangle of a matrix into its lower triangle;
- for `double` and `float`, it does nothing.

It is called after each update of an articulated inertia:
- in the ABA, both conventions;
- in `computeMinverse`;
- in the ABA derivatives;
- in `SE3actOn` (the transform to the parent frame, used by the local ABA, PV and Delassus).

Nothing needs enabling: the scalar type decides, at compile time, through Pinocchio's existing `is_floating_point` trait.

**Why this works:** after the copy, the operations that computed the lower triangle no longer contribute to any output. CppAD's optimizer and CppADCodeGen drop such operations, so they disappear from the recorded function. This needs no new matrix routine, and the update code stays as it was.

**Why not for `double` too:** computing only one triangle is slower for `double`.
- The full update vectorizes: Eigen stores the 6×6 matrix by columns, so `Ia.col(j) -= UDinv * U[j]` is one broadcast and one fused multiply-add on 6 contiguous doubles (one 4-wide and one 2-wide AVX2 instruction). All 36 entries take about 12 vector instructions in straight-line code.
- The upper triangle has columns of 1 to 6 entries, which don't fit 4-wide registers. Eigen's triangular product handles them with generic loops that mostly do one scalar operation at a time: about 21 multiply-adds plus loop overhead.
- Copying the upper triangle into the lower one adds 15 loads and 15 stores. Reading a row of a column-major matrix is a strided access, so this doesn't vectorize well either, and the next step reads back the entries just stored.
- A first version that also computed only the triangle for `double` made online ABA in the world convention 5–15% slower.
- In generated code, none of this applies: each entry is its own scalar statement, and a copied entry is the same variable, so the copy is free.

**Effect alone** (world convention):

| G1, ABA | Multiplications | Additions | ns (gcc) | Code | i-cache data stalls |
|---|---|---|---|---|---|
| Before | 7235 | 6884 | 1961 | 132 KB | 24% |
| Symmetric | 6884 (−5%) | 6333 (−8%) | 1667 (−15%) | 110 KB | 18% |

The time gain is larger than the operation gain because the code also gets smaller and stalls less on the instruction cache. Minv and the ABA derivatives get the same treatment. The derivatives gain little because the derivative terms dominate their cost.

### 4.3 Local convention in `CodeGenABA` and `CodeGenCRBA` (`434eaccca`)

Both generators now call `aba(…, Convention::LOCAL)` and `crba(…, Convention::LOCAL)`.

**What callers see:** nothing changes.
- The generated function has the same inputs and outputs, in the same order: `ddq` for ABA, the upper triangle of `M` for CRBA.
- These are joint-space quantities, the same in either convention. Only the internal intermediate quantities (the body inertias, forces and accelerations) are expressed in different frames, and they never leave the generated function.
- Results differ from before only at the rounding level, about 1e-14, so they aren't bit-identical: an exact comparison against stored reference values would notice.
- Someone reading the protected traced `ad_data` in a subclass would find different fields filled.
- Online `aba()` and `crba()` already default to LOCAL, so the generators now match online Pinocchio's default.

**Operations per DoF** (multiplications / additions):

| | ABA WORLD | ABA LOCAL | ABA WORLD + symmetric | ABA LOCAL + symmetric | CRBA WORLD | CRBA LOCAL |
|---|---|---|---|---|---|---|
| Panda | 237 / 220 | 240 / 198 | 226 / 203 | 220 / 179 | 110 / 90 | 83 / 70 |
| Panda ×4 | 242 / 227 | 240 / 198 | 231 / 210 | 220 / 179 | 111 / 92 | 83 / 70 |
| G1 | 249 / 237 | 222 / 190 | 237 / 218 | **198 / 166** | 113 / 95 | **78 / 65** |

**Code size, live values and hardware counters**, ABA, gcc. "Mean live values" is the average number of temporaries alive at each statement.

| | Code | Mean live values | Time | Instr./cycle | i-cache data stalls |
|---|---|---|---|---|---|
| G1 WORLD (before) | 132 KB | 425 | 1962 ns | 2.55 | 24% |
| G1 WORLD + symmetric | 110 KB | 337 | 1666 ns | 2.71 | 18% |
| G1 LOCAL | 96 KB | 257 | 1409 ns | 2.90 | 19% |
| G1 LOCAL + symmetric (final) | **83 KB** | **213** | **1191 ns** | **3.03** | **9%** |
| Panda ×4 WORLD (before) | 120 KB | 225 | 1765 ns | 2.62 | 21% |
| Panda ×4 WORLD + symmetric | 108 KB | 184 | 1598 ns | 2.63 | 19% |
| Panda ×4 LOCAL | 98 KB | 136 | 1375 ns | 2.85 | 19% |
| Panda ×4 LOCAL + symmetric (final) | 87 KB | 117 | 1136 ns | 3.11 | 14% |

- **Even at equal operation counts, LOCAL is faster.** On Panda ×4, LOCAL alone has as many multiplications as WORLD (240 vs 242 per DoF) yet takes 1375 ns instead of 1765.
- **The reason is fewer live values:** fewer spills, smaller code, fewer instruction-cache misses.

**Accuracy:** against online Pinocchio, generated ABA now matches to 1e-14 instead of 5e-14 on G1, and CRBA to 1e-15 instead of up to 6e-15.

### 4.4 Hoisted trigonometry: a per-function choice

Effect of hoisting (`setHoistTrigonometry(true)`, off by default) on the final branch, ns per call:

| | gcc → gcc + hoisted | clang → clang + hoisted |
|---|---|---|
| ABA Panda | 277 → 260 (−6%) | 262 → 225 (−14%) |
| ABA Panda ×4 | 1131 → 1169 (**+3%**) | 1045 → 1135 (**+9%**) |
| ABA G1 | 1188 → 1248 (**+5%**) | 1083 → 1144 (**+6%**) |
| CRBA Panda / Panda ×4 / G1 | −12% / −22% / −21% | −25% / −30% / −36% |
| Minv Panda / Panda ×4 / G1 | −5% / −13% / 0% | −20% / −21% / −11% |
| ABA derivatives Panda / Panda ×4 / G1 | −10% / −9% / −1% | −3% / −1% / +1% |
| RNEA (previous report) | −16% to −25% | −33% to −40% (with rounding) |

Hoisting now loses only on ABA for the big robots. Before the switch, hoisting gained a little on WORLD ABA (G1 clang −2%, Panda ×4 −8%).

**Why, from the counters** (G1 ABA, clang):

| | Instructions per call | i-cache data stalls | Time |
|---|---|---|---|
| WORLD, without → with hoisting | 21.6k → 17.7k | 24% → 31% | 1873 → 1827 ns (−2%) |
| LOCAL, without → with hoisting | 16.0k → 12.3k | 6% → 28% | 1086 → 1149 ns (+6%) |

- **The code is unchanged:** the hoisted function is the same size as the normal one (80 KB for LOCAL G1).
- **The removed instructions are libm's.** They are the inside of the scalar `sincos` calls, which run fast because libm's code is small and stays in the instruction cache.
- **What changes is the stall share.** The generated code stalls on the instruction cache much more once the calls are gone.

**The test:** I built the hoisted G1 and Panda ×4 functions by hand, with an empty, non-inlined function call put back at each place where a `sin` or `cos` used to be (clang, `-O3 -march=native`):

| | Plain (trig calls) | Hoisted | Hoisted + empty calls |
|---|---|---|---|
| G1 ABA | 1087 ns | 1147 ns | 1091 ns |
| Panda ×4 ABA | 1049 ns | 1129 ns | 1086 ns |

- **The empty calls recover almost all of the loss.** So in a function this big, the calls spread through the code are what lets the instruction fetch keep up. My guess, not proven, is that each call gives the instruction prefetching time to catch up.
- **The trade-off:** the time saved by vectorizing the trig is about equal to what the instruction fetch loses without the calls.

**Why WORLD and LOCAL differ.** In the generated G1 ABA:
- In WORLD, each joint's `sin` and `cos` are used once, right away, to compose the world transform. The span from first to last use is 4% of the code on average.
- In LOCAL, they're used in the forward pass and again much later in the backward pass. The span is 29% of the code.
- In both, the trig calls are spread through the code (median position 37%), so where the calls sit matters more than when the trig is computed.

**There is no simple rule.**
- Code size doesn't predict the result: Minv on G1 is 89 KB and gains 11%, while ABA on G1 is 79 KB and loses 6%.
- The outcome will also depend on the CPU's instruction cache and prefetching.

So hoisting stays off by default, and it can be turned on per generated function (`setHoistTrigonometry` is a setting of each `CodeGen` object). The best choice comes from measurement; the tuning tool proposed in Topic #6 would make that automatic.

## 5. The convention switch alone, on upstream Pinocchio

To check that the convention gain doesn't depend on our other commits, I measured `origin/devel` (`e9a23704f`, none of our 15 commits).

- **Two variants:** as-is, and with only the two `Convention::WORLD` lines changed to `LOCAL`.
- **The `-march=native` workaround:** upstream's `compileLib` takes a single option string, so the flag was added through a small compiler wrapper script.
- **The call path:** generated functions were called through CppADCodeGen's generic interface, since upstream doesn't have our direct call.

**ns per call, upstream WORLD → upstream LOCAL, `-O3 -march=native`:**

| | ABA gcc | ABA clang | CRBA gcc | CRBA clang |
|---|---|---|---|---|
| Panda | 348 → 285 (−18%) | 319 → 280 (−12%) | 167 → 110 (−34%) | 140 → 105 (−25%) |
| Panda ×4 | 1789 → 1385 (−23%) | 1751 → 1242 (−29%) | 695 → 459 (−34%) | 576 → 441 (−23%) |
| G1 | 1965 → 1411 (−28%) | 1864 → 1324 (−29%) | 716 → 461 (−36%) | 549 → 443 (−19%) |

**With upstream's default settings** (`loadLib()`: gcc `-Ofast`, no `-march`):

| | ABA | CRBA |
|---|---|---|
| Panda | 390 → 334 (−15%) | 171 → 123 (−28%) |
| Panda ×4 | 2684 → 2307 (−14%) | 810 → 536 (−34%) |
| G1 | 2885 → 2307 (−20%) | 1013 → **fails to load** |

- **The convention gain doesn't come from our earlier commits:**
  - G1 ABA with LOCAL takes 1411 ns upstream and 1408 ns on our `devel`.
  - The operation counts match: upstream LOCAL G1 ABA has 221 multiplications per DoF, against 222 on our branch before the symmetric change.
- **The G1 CRBA failure** is `undefined symbol: _ZGVbN2v_cos`:
  - With `-Ofast`, gcc vectorizes some `cos` calls into glibc's libmvec, and upstream doesn't link generated libraries against it.
  - The bug exists upstream regardless of the convention (any generated code where gcc vectorizes trig fails); the LOCAL CRBA on G1 happens to trigger it.
  - Our commit `fb56b129a` ("Link code-generated libraries against libm and libmvec") fixes exactly this.

## 6. All results (final branch)

ns per call (best of 3 rounds), `-O3 -march=native`, before this work → after both changes. "h" means clang with hoisted trigonometry.

| Model | Algorithm | gcc | clang | clang h |
|---|---|---|---|---|
| Panda | ABA | 342 → 277 | 316 → 262 | 265 → 225 |
| | CRBA | 169 → 108 | 138 → 100 | 108 → 76 |
| | Minv | 270 → 256 | 234 → 231 | 192 → 184 |
| | ABA derivatives | 1378 → 1343 | 1322 → 1287 | 1293 → 1252 |
| Panda ×4 | ABA | 1755 → 1131 | 1743 → 1045 | 1599 → 1135 |
| | CRBA | 685 → 455 | 582 → 421 | 415 → 295 |
| | Minv | 1206 → 1166 | 1006 → 957 | 952 → 754 |
| | ABA derivatives | 6002 → 5889 | 5652 → 5495 | 5576 → 5440 |
| G1 | ABA | 1959 → 1188 | 1864 → 1083 | 1823 → 1144 |
| | CRBA | 692 → 468 | 546 → 453 | 409 → 290 |
| | Minv | 1662 → 1528 | 1662 → 1519 | 1517 → 1354 |
| | ABA derivatives | 7273 → 7148 | 7349 → 7171 | 7432 → 7222 |

- **What each row's gain comes from:** ABA from both changes (section 1), CRBA from the convention switch only, Minv and the ABA derivatives from the symmetric change only.
- **Accuracy:** in every case, the outputs match online Pinocchio to within 4e-13 relative.
- **Combined with the earlier work** (clang, hoisting where it helps), generated G1 code now takes 1083 ns for ABA, 290 ns for CRBA and about 380 ns for RNEA.

**Online `double`** (ns per call, unchanged within 1%; checksums bit-identical):

| | ABA WORLD | ABA LOCAL | ABA derivatives |
|---|---|---|---|
| Panda | 921 → 921 ns | 986 → 986 ns | 2322 → 2336 ns |
| G1 | 4014 → 4045 ns | 3952 → 3924 ns | 12608 → 12518 ns |

## 7. Correctness and tests

- **Passing:**
  - new test (generators vs online, free-flyer humanoid);
  - `cppadcg/basic`, `scalar-optimizations`, `batch`, `contact-dynamics`;
  - `cppad/algorithms` and `cppad/derivatives` (ABA and its derivatives with CppAD scalars);
  - `double` tests: `aba`, `aba-derivatives`, `pv-solver`, `delassus`, `delassus-operator-rigid-body`, `loop-constrained-aba`, `constrained-dynamics`.
- **Each commit tested alone:** the new test passes on `devel` with only the test commit, with the symmetric change added, and with the convention switch added.
- **Not run:**
  - The CasADi tests: CasADi isn't installed here. CasADi scalars also take the new symmetric path (`is_floating_point` is false for them). The copy is plain Eigen code, but this is untested.
  - The full CMake suite and the Python bindings, as before.
- **A note on the new test:** my first version read `CodeGenABA`'s result from the wrong member, because `evalFunction` writes `res` in ABA but `y` in the other generators. It now evaluates every generator the same way, through `evalForwardZero`.

## 8. Remaining opportunities

1. **ABA derivatives** (7.1 µs on G1, 350–480 KB of code). They are only implemented in the world convention, and the symmetric change gained only 1–3%. A local-convention version would be the next big step, but it is a substantial algorithmic project. Differentiating the local ABA with CppAD instead is no option: that library was 3.4 MB for G1 in an earlier measurement.
2. **Minv:** also world-convention only.
3. **ABA on G1 is still at 83 KB.** The remaining ideas are smaller:
   - transforming inertias with their principal axes (about 3–4% of operations);
   - the `oh`/`of` bias forces.
4. **Choosing options per robot and machine:**
   - Hoisting, compiler, flags and, later, algorithm variants (Topic #6) each have cases where they win or lose.
   - All existing options can already be set per generated function.
   - A tuning tool that measures them and writes a config file is proposed in Topic #6.

## 9. Where things are

- **Commits:** `579bef4f7`, `560044ecd`, `434eaccca` on `mgeisert/perf-codegen-aba`.
- **Changed files:**
  - `include/pinocchio/algorithm/aba.hpp` (`<type_traits>`);
  - `include/pinocchio/src/algorithm/aba.hxx`;
  - `include/pinocchio/src/algorithm/aba-derivatives.hxx`;
  - `include/pinocchio/src/codegen/cppadcg/algorithm/code-generator-algo.hxx`;
  - `unittest/cppadcg/algorithms.cpp`.
- **Tools and raw results,** in `/home/mgeisert/pinocchio-perf-lab/` (temporary, so copy what you want to keep):
  - `aba/`:
    - `cglab.cpp`, `opsplit.cpp`, `online.cpp`, `cgmatrix.sh`, `counters.sh`;
    - `mat_final.txt`, `mat_gcch.txt`, `mat_aba.txt`, `mat_bl.txt`, `mat_crba.txt` (the timings above);
    - `sc/live.py` (live-value profile) and `dumps/` (generated sources);
    - `hx/` (the empty-call experiment).
  - `up/`: upstream measurements (`uplab.cpp`, `times.txt`, `times_default.txt`).
