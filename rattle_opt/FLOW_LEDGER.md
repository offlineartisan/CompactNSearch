# Flow Ledger: CompactNSearch (`rattle-opt`)

## Metadata & Policy Audit

- **Repository:** `InteractiveComputerGraphics/CompactNSearch`
- **Base commit:** `4d07da2ed7c3f7fe084c9b7f22273d045d7ead51` (`upstream/master`)
- **Effective license:** MIT (root `LICENSE` and all target files; `extern/libmorton` also MIT). Zero copyleft boundaries.
- **AI policy:** None stated.
- **Issue-first rule:** None stated.
- **Base branch & template:** `master`; no PR template.
- **Tests / hardware requirements:** No formal unit test suite in upstream (`demo/Demo` runs 50 Enright steps). Linux & Windows CMake Release builds in CI.
- **Overlapping PRs:** None (0 open PRs; recent merged/direct commit `1ed9aac` added `CNS_AVX2_FLOAT` for float only, `4d07da2` added macOS guard in `CMakeLists.txt`).
- **Host:** Linux x86-64, AMD Ryzen 9 7900X3D 12-Core Processor (AVX2, POPCNT, FMA, AVX-512), GCC 16.2.1 (`20260810`), Clang 23.1.5, Zig 0.17.1, `qemu-aarch64-static`, Bazel 8.4.2.
- **Numerical contract:** Regime B — exact non-FMA binary64 squared distance `((xa0 - xb0)^2 + (xa1 - xb1)^2) + (xa2 - xb2)^2 < r2` (`0 ULP` without FP contraction), matching upstream's `CNS_AVX2_FLOAT` contract (`src/CompactNSearch.cpp:643-644`).

## Stage 1: Oracle & Shipped Baseline

- *In progress — will be populated with golden SHA-256 digests and pinned CPU-0 baseline timings.*

## Stage 2 & 3: Proved Rattle Kernels (`rattle_opt/base/`, `rattle_opt/opt/`, Bridge & FFI)

- **Jev match:** Scout dossier matched `cellhash_grid` (`cov=1.16`, `head=2.59`), `@rattle_dsp_proofs//dsp_core::{load_f64x4, dot3_fma_f64x4, ...}`. Direct CLI `jev_proof_match.py` errored with `failed to locate body for pub fn load_f64x4`, so `dsp_core` was inspected directly per workflow rules: reusing `dsp_core::{sub64, mul64, add64, load_f64x4, store_f64x4}` and `Rattle.dsp_core.specs.Lemmas.{SimdLanes64, Canon}`.
- *Proofs, axiom checks, dup_scan, planted-bug check, and FFI parity/timings will be appended below.*

## Stage 4: Native C++ Backport & Multi-Target Verification

- *To be populated after implementing `perf/query-double-soa-simd`.*
