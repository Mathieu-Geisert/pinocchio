# Pinocchio code-generation performance lab

Experiment code and raw results behind the two reports in this folder. It was copied out of the Claude Code scratchpad, which lives under `/tmp`, so it survives reboots.

These are quick experiment tools, not polished code: hard-coded paths, environment variables as switches.

## Reports

- `SUMMARY.md`: everything added, the gain of each part, and the total gain against default Pinocchio. Start here.
- `REPORT-lean-kernels.md`: online kernels, libm/libmvec link fix, compile options, direct call.
- `REPORT-scalar-codegen.md`: items 1–3. Batched SIMD function, float, hoisted trigonometry, Clang, `roundModelConstants`.
- `REPORT-aba-codegen.md`: item 4. Local convention in CodeGenABA/CRBA, symmetric articulated inertias, hoisting analysis, upstream comparison.
- `REPORT-limb-lanes.md`: topic 5. Limbs in SIMD lanes (`setLimbLanes`) for RNEA, ABA and CRBA.
- `REPORT-aba-derivatives.md`: the two products by Minv of the ABA derivatives (generated code and online). Tools in `aba-deriv-products/`.

## Dependencies (copied here too)

- `venv/`: Python venv whose `cmeel.prefix` provides Eigen, Boost, CppAD and CppADCodeGen headers and libraries. Every build script uses it.
- `gen/`: Pinocchio's CMake-generated config headers (`pinocchio/config.hpp`, …).
- Pinocchio sources: the scripts take the include dir as an argument, or default to a local Pinocchio worktree. `/home/mgeisert/pinocchio/include` (devel) works too.

## Main tools

- `aba/cglab.cpp`: builds one generated function (ABA, CRBA, Minv or ABA derivatives) through the Pinocchio CodeGen classes, times it, and checks it against online Pinocchio.
  - Build: `cd aba && SRC=cglab bash build.sh <pinocchio include dir> <binary>`
  - Run: `CC=/usr/bin/clang [HOIST=1] taskset -c 2 <binary> ../size/models/g1_fixed.txt g1_fixed aba 5`
  - Run it from an empty directory, since it writes the generated sources and library there.
- `aba/cgmatrix.sh`: the full matrix of variants × algorithms × compilers × models. Build on E-cores, time on core 2.
- `aba/counters.sh`: `perf` hardware counters (IPC, instruction-cache stalls).
- `aba/opsplit.cpp`: operation counts per part of the algorithm.
- `aba/online.cpp`: online `double` timings and checksums.
- `aba/sc/live.py`: live-value profile of a generated source.
- `aba/hx/`: the empty-call experiment on hoisted code.
- `aba/mat_*.txt`: raw timings used in the ABA report.
- `up/uplab.cpp`: the same measurements against upstream `origin/devel`'s API. Raw results are in `times.txt` and `times_default.txt`.
- `lab/`, `opt/`, `size/`, `deriv/`, `cc/`: tools and results of the first report.
  - `size/models/` holds the serialized Panda, Panda ×4 and G1 models used everywhere.
- `ut/ut_run.sh`: builds and runs one Pinocchio unit test outside CMake (`W=<worktree> O=<out dir>`).
- `fd-cholesky/`: forward dynamics as CRBA + Cholesky in generated code, against ABA: op counts, timings, tools (topic #6, items 1–2; not kept, see `doc/perf/codegen-fd-cholesky.md` on local Pinocchio `devel`).
- `ext/`: cloned third-party benchmark repos (GRiDBenchmarks, rbd-benchmarks, pinocchio-benchmarks).

- `limb-lanes/`: topic 5 (limbs in SIMD lanes).
  - `build.sh <include dir> <source> <binary>`, e.g. `bash build.sh /home/mgeisert/pinocchio/include bench/bench.cpp bench/bench`.
  - `bench/bench.cpp`: hoisted scalar against limb lanes, RNEA/ABA/CRBA, checked against online. Run from an empty directory: `taskset -c 2 bench/bench bench/models/g1_ff.txt 41 2000 [rac] [max_width]`.
  - `bench/dump.cpp` (writes the generated C), `bench/export.py` (URDF from example-robot-data to the text model format), `bench/models/` (15 robots).
  - `bench/run/`: raw results (`results1.txt` all algorithms, `crba4.txt` final CRBA) and `count.sh` (perf instruction and cycle counts).
  - `cal/`: CRBA cost model calibration (layout sweep, least-squares fit).
  - `prototype/`: the hand-tuned prototype generators (`gen2.cpp` RNEA, `gen3.cpp` ABA and 2x2) and their bench and run scripts; generated sources are not kept.

Machine conventions: builds on E-cores (`taskset -c 4-15`), timings on P-core 2 (`taskset -c 2`).
