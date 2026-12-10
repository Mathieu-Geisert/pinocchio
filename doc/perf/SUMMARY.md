# Pinocchio performance work: summary

Everything below is on the local `devel` branch of `/home/mgeisert/pinocchio` (22 commits on top of `origin/devel`, up to `5bb47eec5`). Nothing is pushed: Pinocchio's CONTRIBUTING.md does not accept contributions from AI agents, so anything that goes upstream must go through a person.

All timings: Intel Core Ultra X7 358H laptop, one performance core (core 2), AVX2 (no AVX-512), `double` unless stated, ns per call (per sample for batches). Run-to-run noise is about ±5%.

## 1. Overall gain against default Pinocchio

"Default" is upstream Pinocchio before this work: online algorithms, or code generation with its default settings (gcc `-Ofast`, no `-march`, generic call). "Ours" uses the best settings for each case, which is what `pinocchio-benchmark-timings-cg-settings` (section 4) recommends.

### Unitree G1, fixed base (29 DoF)

| | RNEA | ABA | CRBA |
|---|---|---|---|
| Online, default | 2047 | 4300 | 1240 |
| Online, ours | 1639 (**1.25×**) | 3715 (**1.16×**) | 1162 (**1.07×**) |
| Generated, default | 585 | 2658 | 1070 |
| Generated, ours, one call | ≈ 209 (**2.8×**) ¹ | ≈ 478 (**5.6×**) ¹ | 290 (**3.7×**) ² |
| Generated, ours, batch, double | 159 (**3.7×**) | 463 (**5.7×**) ³ | 214 (**5.0×**) ³ |
| Generated, ours, batch, float | 75 (**7.8×**) | 229 (**11.6×**) ³ | 103 (**10.4×**) ³ |
| Best ours against online default | **27×** (float batch), 10× (one call) | **19×** (float batch), 9× (one call) | **12×** (float batch), 4.3× (one call) |

Gains in parentheses are against the default of the same kind: online against online, generated against default generated.

1. Limb lanes, measured with the prototype generator on this model. The committed generator matches the prototype on the floating-base G1 (RNEA 235 against 229 ns, ABA 623 against 624 ns), but wasn't timed on the fixed base.
2. Scalar code (clang, hoisted trigonometry, local convention). Limb lanes for CRBA weren't timed on the fixed base; on the floating base they give another 1.5×, which would make it about 195 ns (5.5×).
3. Measured before the local convention and the symmetric inertias. Those made scalar ABA 1.7× and CRBA 1.4× faster, so the batched numbers are likely lower now, but they weren't re-measured.

### Franka Panda (7 DoF, one arm)

| | RNEA | ABA | CRBA |
|---|---|---|---|
| Online, default | 500 | 984 | 294 |
| Online, ours | 398 (**1.26×**) | 943 (1.04×) | 273 (1.08×) |
| Generated, default | 154 | 371 | 175 |
| Generated, ours, one call | 85 (**1.8×**) ⁴ | 225 (**1.65×**) | 76 (**2.3×**) |
| Generated, ours, batch, double | 46 (**3.3×**) | 101 (**3.7×**) ³ | not measured |
| Generated, ours, batch, float | 25 (**6.2×**) | 53 (**7.0×**) ³ | not measured |

A single arm has no limbs to pair, so limb lanes don't apply; the one-call numbers are scalar code with clang and hoisted trigonometry.

4. With `roundModelConstants`; the ABA and CRBA one-call numbers are without it.

### Unitree G1, floating base (35 DoF), final code only

Measured with the settings benchmark on the `example-robot-data` URDF (`g1_29dof_rev_1_0.urdf`), after all the changes. There is no default-Pinocchio measurement on this exact model, so this table shows how the variants compare, not the total gain.

| | RNEA | ABA | CRBA | Minv |
|---|---|---|---|---|
| Plain generated (clang `-O3 -march=native`, rounded constants) | 582 | 1632 | 530 | 2851 |
| Hoisted trigonometry | 454 | 1566 | 401 | **2645** |
| Limb lanes | **240** | **619** | **348** | not supported |
| Batch of 16, double, per sample | **198** | **455** | 360 (one lanes call per sample is faster: 333) | – |

### Many samples on several cores

G1 floating base, RNEA, 1024 samples, before the limb-lanes work: 27 µs on 4 cores in float, 45 µs on 16 threads in double. For comparison, GRiD's published table gives 105 µs on an RTX 5090 (73 µs with the data already on the GPU) and 67 µs for Pinocchio code generation on 24 threads of a desktop CPU. Different hardware, so this is indicative only.

## 2. What was added, and what each part gives

### Bug fixes

| Commit | Change | Benefit |
|---|---|---|
| `e5cd6aa0d` | ABA in the local convention computed `data.a` from a stale `data.oMi` | Correct `data.a` |
| `65ee7154d` | Custom joint collections without the mimic joint failed to compile | Compiles |
| `fb56b129a` | Link generated libraries against libm and libmvec | Without it, some generated libraries fail to load (`undefined symbol _ZGVbN2v_cos`), e.g. G1 CRBA in the local convention with default flags on upstream |

### Online algorithms (C++ kernels)

These help online Pinocchio only: code generation records the same scalar operations either way.

| Commit | Change | Benefit |
|---|---|---|
| `6c411767d` | Joint `calc()` may be inlined (opt-out define kept) | 0–3%, lets the next changes inline |
| `7f2fa21ee` | `liMi = placement * joint transform` computed in place, specialized for revolute joints | RNEA −11 to −13%, CRBA −4 to −8% (the largest online gain) |
| `8fa2c6f3f` | Small spatial operations computed in local 3-vectors | RNEA another −8 to −10%, ABA (world) −5 to −7% |
| `88c75b413` | ABA articulated-inertia transform without 6×6 temporaries | ABA (local) 0 to −10% |

Together: RNEA −20%, ABA −4 to −14%, CRBA −4 to −10% (section 1). Results equal the old ones to within 4e-13.

### Code generation: infrastructure

| Commit | Change | Benefit |
|---|---|---|
| `ec8c8e042` | `compileLib` accepts several options | Makes `-O3 -march=native` possible: G1 ABA −33%, CRBA −30%, RNEA −10%. This was the largest single gain of the early work. |
| `b58d385af` | Call the generated function directly | 1–3 ns per call, −1 to −2% on small robots |
| `145f04240` | Clang documented and tested as compiler of the generated code | CRBA −14 to −17%, RNEA and ABA −1 to −9% against gcc; never more than 0.3% slower in our measurements |

### Code generation: many samples at once

| Commit | Change | Benefit |
|---|---|---|
| `fdbdc6092` | `setBuildBatch(true)`: a batched function with the samples in SIMD lanes (4 doubles with AVX2), `evalFunctionBatch` | 2.9–4.3× per sample on one core |
| `f14de1b04` | Float in the batched function (8 per AVX2 register) | Another ≈ 2× (7–8× against scalar double). Float ABA can be inaccurate on floating-base humanoids (up to 5% in the worst sample on G1); RNEA and CRBA stay around 1e-6. |
| `324b338fb` | Refactor shared by the batched and hoisted generators | – |

### Code generation: one call at a time

| Commit | Change | Benefit |
|---|---|---|
| `409324241` | `setHoistTrigonometry(true)`: all `sin`/`cos` first, vectorized | RNEA −16 to −25%, CRBA −13 to −36%, Minv up to −21%. Mixed on ABA: −6 to −14% on Panda, +5 to +9% on big robots. Off by default, chosen per function by the benchmark. |
| `078ed251a` | `roundModelConstants(model)`: snap 2.2e-16-style noise in the model to exact 0 / ±1 | Panda RNEA −6%, CRBA −8%; nothing on G1. Up to 25% fewer operations on noisy URDFs. |
| `434eaccca` | Generated ABA and CRBA use the local convention (was world) | **ABA −18 to −29%, CRBA −19 to −36%.** Same outputs, better accuracy. Works on upstream as a two-line change. |
| `560044ecd` | Lower triangle of the ABA articulated inertias not computed for AD and code-generation scalars (no change for `double`) | ABA −1 to −18% on top of the local convention (G1 −15%), Minv −1 to −8%, ABA derivatives −1 to −3% |
| `357735d27` | `setLimbLanes(true)`: one call with similar limbs side by side in SIMD lanes, for RNEA, ABA and CRBA | **RNEA 1.2–2.6×, ABA 1.5–3.6×** over 14 robots; CRBA 0.9–2.2× (10% slower on two robots with hands in the limbs) |

### Tests, documentation and tools

| Commit | Content |
|---|---|
| `579bef4f7` | Test: generated ABA, CRBA, Minv and ABA derivatives against online Pinocchio (none existed) |
| `90d84a541` | Test: limb-lane RNEA, ABA and CRBA against online Pinocchio |
| `f519d46ea` | `doc/perf/codegen-fd-cholesky.md`: CRBA + Cholesky forward dynamics, tested and not kept |
| `5bb47eec5` | `pinocchio-benchmark-timings-cg-settings`: measures the settings for a given robot and machine and prints the code to use (section 4) |

## 3. Where the gain comes from, per case

- **Online:** memory traffic and temporaries, not arithmetic. Overall 1.1–1.25×. The remaining 3–10× gap to generated code is joint dispatch, generic joint handling and loop overhead, which only code generation removes.
- **Generated, one call:**
  - Compiling for the CPU (`-march=native`) and with clang.
  - Fewer operations: local convention, symmetric inertias, rounded constants.
  - Less instruction-cache pressure: smaller code, and hoisting where it helps.
  - Limb lanes, the largest single factor for RNEA and ABA on robots with several limbs (about half of their total gain).
- **Generated, batches:** SIMD across samples (about 4× in double), then float (another ≈ 2×). Limb lanes don't help batches, except CRBA on some robots, which the benchmark detects.

## 4. Settings to use

**Always:**
- `-O3 -march=native` when the library runs on the machine that builds it.
- Clang when installed.
- `roundModelConstants(model)` before building the generators; it changes results only around 1e-16.

**Fixed by the code:** local convention and symmetric inertias, nothing to set.

**Measured per robot and machine:** hoisting for every function, limb lanes for RNEA, ABA and CRBA, and batched against one call per sample:

```bash
pinocchio-benchmark-timings-cg-settings --model robot.urdf --cpu 2 \
  --algorithms rnea,aba,crba,minv --batch 1 --sequence
```

It prints the code to paste. As a rule of thumb from our robots: limb lanes for one call (RNEA, ABA, usually CRBA), the batched function for batches, hoisting for Minv and for robots without limbs to pair.

**Your choice:** `float` for batches, if its accuracy is enough (check ABA on floating-base robots).

## 5. Tried and not kept

- **CRBA + Cholesky forward dynamics:** beats scalar ABA, loses to limb-lane and batched ABA, about 40× less accurate (`doc/perf/codegen-fd-cholesky.md`).
- **2 samples × 2 mirrored limbs:** between 11% faster and 7% slower than batching samples; not worth a third code path.
- **Separate 2-lane left/right pairs:** always slower than one 4-lane group.
- **A per-robot config file loaded at code generation:** only two choices remain (hoisting, limb lanes), so the benchmark prints them as code instead.
- **Compiler flags beyond `-O3 -march=native`, `-Ofast`, reordering the generated statements:** at most −2%, or less accurate.
- **Cheaper joint dispatch, identity-placement fast path:** 0–4%, not worth the restructuring.

## 6. Not verified yet

- The full CMake test suite and the Python bindings were not run: all tests were built header-only, because the installed `pin` wheel has a different ABI. Run them in a normal Pinocchio build before relying on this.
- CasADi scalars also take the symmetric-inertia path, untested (CasADi isn't installed here).
- Float and 8-lane (AVX-512) limb lanes are generated and the 8-lane code passes its test, but neither was timed.
- The totals in section 1 combine measurements from several sessions; per-stage factors are reliable, totals are ±15% where marked ≈.

## 7. Detailed reports

In `/home/mgeisert/pinocchio-perf-lab/`:
- `REPORT-lean-kernels.md`: online kernels, link fix, compile options, direct call.
- `REPORT-scalar-codegen.md`: hoisted trigonometry, clang, `roundModelConstants`.
- `REPORT-aba-codegen.md`: local convention, symmetric inertias, hoisting analysis, upstream comparison.
- `REPORT-limb-lanes.md`: limb lanes.
- `fd-cholesky/` and `doc/perf/codegen-fd-cholesky.md` in the repository: CRBA + Cholesky.
- The batched SIMD results were only reported in chat; their numbers are in sections 1 and 2.
