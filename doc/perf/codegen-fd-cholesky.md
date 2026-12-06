# Generated forward dynamics: CRBA + Cholesky against ABA

**Decision: not kept.** The generator that was tested (`CodeGenFDCholesky`) and its unit test stay on the local branch `mgeisert/perf-codegen-crba-cholesky` and are not on `devel`. This note records what was measured and why.

## 1. What was tested and why

Forward dynamics ddq = M(q)⁻¹ (τ − b(q, v)) can be computed two ways:

- **ABA**, the articulated-body algorithm, O(n). This is what `CodeGenABA` generates.
- **CRBA + Cholesky:**
  1. the joint-space inertia matrix M with the CRBA;
  2. its sparse factorization M = U D Uᵀ (`cholesky::decompose`, which exploits the branch-induced sparsity of trees);
  3. the bias forces b with `nonLinearEffects` (an RNEA with zero acceleration);
  4. `cholesky::solve` on τ − b.

On a CPU running straight-line generated code, the question was whether the second route can beat the first. Featherstone gives the classic rule that ABA wins for chains longer than about 9 joints. But generated code removes the operations involving zero and ±1 model constants, and robots with several limbs have a sparse M. Both shift that balance.

**Generator.** `CodeGenFDCholesky` (branch only) traces, as one function of (q, v, τ) like `CodeGenABA`:
- `crba` in the local convention;
- `cholesky::decompose`;
- `nonLinearEffects`;
- `cholesky::solve`.

It is checked against online `aba` on the free-flyer humanoid (`buildModels::humanoidRandom`) and on the manipulator.

**Setup.**

- **Models:** Franka Panda (n = 7, chain), 4 Panda arms on one fixed base (n = 28) and Unitree G1 with a fixed base (n = 29, tree). All are revolute joints, serialized from the earlier performance work.
- **Constants:** "raw" means as loaded; Panda's rotations then contain 2.2e-16 where 0 is meant. "Rounded" means after `roundModelConstants`; G1 is unchanged by it.
- **Operation counts:** the trace is optimized with `optimize("no_compare_op")` as the CodeGen classes do, printed as C, and the ` * `, ` + `/` - ` and ` / ` operators are counted. Divisions are counted separately; sin/cos are excluded.
- **Compilers:** gcc 15 and clang, `-O3 -march=native` (AVX2), each with and without hoisted trigonometry (`setHoistTrigonometry(true)`). That gives 4 configs.
- **Timing:**
  - Libraries are built on E-cores (`taskset -c 4-15`), one directory per library.
  - Each function is timed on P-core 2 only (`taskset -c 2`), with inputs cycling through 64 random states and 20000 calls per repetition.
  - The result is the best of 5 repetitions × 3 rounds, with rounds interleaved across all cells. Nothing else was benchmarking on the machine.
  - The generated ABA reproduces the earlier `devel` references (gcc 277 / 1131 / 1188 ns, clang 262 / 1045 / 1083, clang hoisted 225 / 1135 / 1144) within 1%.
- **Accuracy:** every timed cell is checked against online Pinocchio on 16 random states. ABA and CRBA + Cholesky are checked against `aba`, the bias pass against `nonLinearEffects`, and the Cholesky solve against online `crba` + `cholesky`. Error = max |generated − online| / (1 + max |online|).

## 2. Results

### 2.1 Operation counts per DoF (multiplications / additions)

| | Panda | Panda ×4 | G1 |
|---|---|---|---|
| ABA (local convention) | 220 / 179 | 220 / 179 | 198 / 166 |
| CRBA + Cholesky (one function) | 203 / 163 | 203 / 163 | 205 / 166 |
| same, rounded constants: ABA | 164 / 126 | 164 / 126 | (= raw) |
| same, rounded constants: CRBA + Cholesky | 162 / 125 | 162 / 125 | (= raw) |

Variants (raw, mul per DoF, Panda / G1):

| Variant | Panda | G1 |
|---|---|---|
| Bias via `rnea(q, v, 0)` instead of `nonLinearEffects` | 200.6 | 202.0 |
| Bias computed before the CRBA instead of after | 202.7 | 204.6 (no change) |
| Bias pass reusing the CRBA's joint transforms (hand-written) | 198.6 | 199.8 |
| CRBA in the world convention | 229.9 | 239.8 |

- **One function costs exactly the sum of its parts.** The fused function costs exactly CRBA + Cholesky plus a separately generated `nonLinearEffects`; only sin/cos are shared.
  - CppAD's optimizer does not merge repeated operations involving model constants: the CRBA traced twice costs exactly twice the CRBA.
- **Symmetry of M is not a lever.** The CRBA fills only the upper triangle, and `cholesky::decompose` reads only the upper triangle.

### 2.2 Against Featherstone's published counts

**Source:** Featherstone, *Rigid Body Dynamics Algorithms* (2008), Table 10.1, and "Efficient factorization of the joint-space inertia matrix for branched kinematic trees" (IJRR 2005).

**Formulas** (revolute joints, general Denavit–Hartenberg geometry, fixed base):
- RNEA: 93n − 69 multiplications, 81n − 66 additions.
- CRBA: 10n² + 22n − 32 / 6n² + 37n − 43.
- ABA: 224n − 259 / 205n − 248.
- Factorization + solve: D1 + D2 + n + 2·D1 / D2 + 2·D1, where D1 = Σ(d_k − 1) and D2 = Σ d_k (d_k − 1)/2, with d_k the depth of body k.
- Trees use the 2005 paper's sparsity formulas. Panda ×4 is 4 × Panda.

Totals mul / add, with divisions counted as multiplications as in the literature:

| Algorithm | Model | Published | Generated, raw | Ratio | Generated, rounded | Ratio |
|---|---|---|---|---|---|---|
| RNEA | Panda | 582 / 501 | 696 / 566 | 1.20 / 1.13 | 593 / 470 | 1.02 / 0.94 |
| RNEA | G1 | 2632 / 2291 | 2742 / 2315 | 1.04 / 1.01 | (= raw) | |
| CRBA | Panda | 612 / 510 | 580 / 489 | 0.95 / 0.96 | 394 / 314 | 0.64 / 0.62 |
| CRBA | G1 | 3215 / 2579 | 2268 / 1895 | 0.71 / 0.73 | (= raw) | |
| ABA | Panda | 1309 / 1187 | 1548 / 1252 | 1.18 / 1.05 | 1156 / 883 | 0.88 / 0.74 |
| ABA | G1 | 6303 / 5754 | 5773 / 4814 | 0.92 / 0.84 | (= raw) | |
| Factorization + solve | Panda | 126 / 98 | 153 / 98 | 1.21 / 1.00 | 153 / 98 | 1.21 / 1.00 |
| Factorization + solve | G1 | 776 / 630 | 918 / 630 | 1.18 / 1.00 | (= raw) | |

- **The published formulas don't exploit model-specific zero and ±1 constants; the generated code does.**
  - So generated CRBA and ABA land below the formulas on these robots, while RNEA stays at about its formula. RNEA is the furthest from its minimum.
- **The factorization's extra multiplications come from how `cholesky::decompose` is written.**
  - The solve is exactly minimal: n + 2·D1 = 49 multiplications on Panda.
  - `decompose` uses 3·D1 + D2 = 98 multiplications (+ n divisions), against D1 + D2 = 56 for Featherstone's in-place factorization.
  - The difference, 2·D1 (6 multiplications per DoF on Panda, 8 on G1), comes from forming the D·Uᵀ products and multiplying by D⁻¹.
- **RobCoGen:** no published operation counts were found. Its papers report run times.

### 2.3 Timing (ns per call)

Raw constants; gcc / gcc hoisted / clang / clang hoisted:

| Model | Function | gcc | gcc h | clang | clang h |
|---|---|---|---|---|---|
| Panda | ABA | 274 | 260 | 262 | **225** |
| | CRBA + Cholesky, one function | 232 | 214 | 230 | **192** |
| | split: Cholesky part + bias part (sum) | 286 | 239 | 272 | 213 |
| | Cholesky part: CRBA + factorization + solve of a given vector | 146 | 126 | 143 | 110 |
| | bias part: `nonLinearEffects` | 140 | 113 | 129 | 103 |
| | CRBA alone | 108 | 94 | 100 | 76 |
| Panda ×4 | ABA | 1137 | 1170 | **1046** | 1128 |
| | CRBA + Cholesky, one function | 960 | 805 | 902 | **761** |
| | split (sum) | 1077 | 831 | 1072 | 806 |
| | Cholesky part | 543 | 440 | 565 | 427 |
| | bias part | 534 | 391 | 507 | 379 |
| | CRBA alone | 454 | 357 | 422 | 292 |
| G1 | ABA | 1185 | 1250 | **1083** | 1145 |
| | CRBA + Cholesky, one function | 1230 | 1279 | **1075** | 1152 |
| | split (sum) | 1215 | 985 | 1165 | **872** |
| | Cholesky part | 647 | 536 | 638 | 486 |
| | bias part | 568 | 449 | 527 | 386 |
| | CRBA alone | 469 | 370 | 455 | 291 |

Rounded constants (Panda and Panda ×4; G1 is the same as raw):

| Model | Function | gcc | gcc h | clang | clang h |
|---|---|---|---|---|---|
| Panda | ABA | 227 | 224 | 218 | **164** |
| | CRBA + Cholesky, one function | 203 | 184 | 191 | **153** |
| | split (sum) | 231 | 204 | 232 | 170 |
| Panda ×4 | ABA | 936 | 781 | 853 | **651** |
| | CRBA + Cholesky, one function | 815 | 680 | 757 | **600** |
| | split (sum) | 910 | 695 | 918 | 644 |

Best config against best config:

| Model | Best ABA | Best CRBA + Cholesky, one function | Δ | Best split | Δ |
|---|---|---|---|---|---|
| Panda, raw | 225 | 192 | −15% | 213 | −5% |
| Panda ×4, raw | 1046 | 761 | −27% | 806 | −23% |
| G1 | 1083 | 1075 | −1% | 872 | −19% |
| Panda, rounded | 164 | 153 | −7% | 170 | +4% |
| Panda ×4, rounded | 651 | 600 | −8% | 644 | −1% |

Hoisted trigonometry with clang is the best config for the CRBA + Cholesky route on every model. For ABA it is only best on Panda.

### 2.4 Code size

KB of the `<fn>_forward_zero` symbol (`nm -S`), gcc / clang. The hoisted and non-hoisted symbols are the same size.

| | ABA | CRBA + Cholesky, one function | Cholesky part | bias part | CRBA |
|---|---|---|---|---|---|
| Panda, raw | 20 / 20 | 18 / 18 | 9 / 9 | 9 / 9 | 7 / 8 |
| Panda ×4, raw | 85 / 79 | 76 / 73 | 38 / 39 | 39 / 37 | 30 / 31 |
| G1 | 81 / 78 | 88 / 82 | 47 / 44 | 43 / 39 | 33 / 32 |
| Panda, rounded | 15 / 14 | 15 / 14 | 7 / 7 | 9 / 8 | 5 / 5 |
| Panda ×4, rounded | 64 / 56 | 63 / 57 | 31 / 29 | 34 / 31 | 22 / 22 |

### 2.5 Accuracy

Max relative error against online Pinocchio:

| Function | Panda | Panda ×4 | G1 |
|---|---|---|---|
| ABA | 5e-15 | 2e-15 | 1e-14 |
| CRBA + Cholesky (against `aba`) | 4e-15 | 4e-15 | 6e-13 |

On G1, the Cholesky route is about 40× less accurate than ABA. On the arms the two are equal.

## 3. Why it is not kept

- **It only beats plain scalar ABA.** `devel` now has two faster ABA paths, and against them the CRBA + Cholesky route loses or at best ties.
- **ABA with limb lanes (`setLimbLanes`, one call).** Lanes ABA does 316 ns on Panda ×4 and 623 ns on G1 with a floating base (n = 35); this route's best is 761 ns on Panda ×4 and 872 ns on G1 with a fixed base (n = 29).
  - These lanes numbers come from the limb-lanes report; I did not time lanes in this study.
  - On Panda ×4 the comparison is direct, with the same model and setup (the hoisted scalar ABA baselines agree, 1135 against 1128 ns).
  - On G1 the models differ: lanes ABA was timed on the larger floating-base model and still wins.
  - Putting lanes inside this route would not obviously help either; this is an estimate, not measured. Lanes CRBA (138 ns) + lanes RNEA (144 ns) already reach ~280 ns on Panda ×4 before the factorization, against 316 ns for lanes ABA. On G1 it would be ~295 + 235 + the factorization against 623 ns.
  - Lanes gain most on ABA (2.5–3.6×) and least on CRBA (1.1–2.2×).
- **Batched ABA (`setBuildBatch`, many samples).** Batched G1 ABA is 415 ns per sample and batched RNEA 181 ns (limb-lanes report, floating-base G1).
  - CRBA + Cholesky would need about a CRBA plus a bias pass plus the factorization. On those figures that already reaches the ABA figure before the factorization.
  - Batching also spreads the instruction-cache cost over the samples of a call.
  - Expected: no gain. This is an estimate; no batched CRBA + Cholesky was built or timed.
- **Accuracy is about 40× worse on G1** (6e-13 against 1e-14).
- **The only remaining gain is 7–15% on a single arm with scalar calls,** where there are no limbs to put in lanes. That does not justify a second forward-dynamics code path to maintain and test.

## 4. Caveats

- **The G1 split time (872 ns) is a sum.** It adds the Cholesky part and the bias part, each timed alone. It is not a pair of calls timed back to back; the second call might run on warm or cold caches differently.
- **The instruction-cache explanation is not established.** Hardware counters were taken only for clang with hoisted trigonometry, raw constants:

  | Function | KB | i-cache data stalls | i-cache tag stalls | IPC | ns |
  |---|---|---|---|---|---|
  | ABA, Panda ×4 | 79 | 27% | 14% | 2.58 | 1129 |
  | ABA, G1 | 78 | 27% | 14% | 2.50 | 1148 |
  | CRBA + Cholesky, G1 | 82 | 28% | 14% | 2.51 | 1156 |
  | CRBA + Cholesky, Panda ×4 | 73 | 1% | 13% | 3.55 | 763 |
  | CRBA, G1 / Panda ×4 | 32 / 31 | 0% | 0% | 3.98 / 3.89 | 290 / 298 |
  | bias part, G1 / Panda ×4 | 39 / 37 | 0% | 0% | 3.72 / 3.65 | 387 / 379 |

  - The hoisted functions of 78–82 KB stall about 27%; the hoisted 73 KB one does not.
  - Size and hoisting are not separated: every point is hoisted, there are no counters for non-hoisted builds, and there is no point between 40 and 73 KB.
  - The non-hoisted builds of the large functions are faster on G1 (ABA 1083 against 1145 ns), which suggests hoisting plays a part.
  - An earlier ABA study saw only 6–9% stalls for the non-hoisted ~80 KB ABA, and an 11% gain for a hoisted ~89 KB Minv.
  - So no size threshold is established. Counters on the non-hoisted clang build of the G1 one-function version (82 KB) would separate the two causes.
- **Function size excludes any separate functions.** `nm -S` gives the size of the `<fn>_forward_zero` symbol only.
- **The literature counts were checked against RBDA and the 2005 paper,** not the original papers they cite. The tree formulas for G1 assume one non-DH branch node (a body that can't use Denavit–Hartenberg frames because its parent has another child).

## 5. What could make it worthwhile later

- **Reusing M.** If a controller already computes M and its factorization, ddq only costs the bias part and the solve. Generating those pieces separately and reusing M would then pay, rather than a fused forward-dynamics function.
- **Per-robot tuning (topic #6).** A tool that generates several variants and keeps the fastest per robot could include the one-function and split CRBA + Cholesky as candidates, e.g. for single arms with scalar calls.
- **`cholesky::decompose`.** It spends about 2·D1 more multiplications than Featherstone's in-place factorization: 6 per DoF on Panda, 8 on G1. That matters wherever Pinocchio's sparse Cholesky is used, not only here.

## 6. Where things are

- **Branch** `mgeisert/perf-codegen-crba-cholesky` (local, not merged):
  - `14f48b083` adds `CodeGenFDCholesky` (`include/pinocchio/src/codegen/cppadcg/algorithm/code-generator-algo.hxx`, and the `cholesky.hpp` include in `include/pinocchio/codegen/cppadcg-algo.hpp`);
  - `99275d8dc` adds the test `test_fd_cholesky_code_generation` in `unittest/cppadcg/algorithms.cpp`.
- **Tools and raw data:** `/home/mgeisert/pinocchio-perf-lab/fd-cholesky/` (see its README):
  - `oplab.cpp` (operation counts of all variants);
  - `cglab.cpp`, `matrix.sh`, `counters.sh` (timing and perf counters);
  - `data/` (all counts, timings, code sizes, counters);
  - `dumps/` (generated statement bodies).
- **Models:** `/home/mgeisert/pinocchio-perf-lab/size/models/`.
- **Earlier reports referred to here:**
  - `/home/mgeisert/pinocchio-perf-lab/REPORT-aba-codegen.md` (ABA in the local convention, instruction-cache analysis);
  - `/home/mgeisert/pinocchio-limb-lanes-report.md` (limb lanes and batched numbers).
