# Target Sheet: InteractiveComputerGraphics/CompactNSearch

## 1. Repository & Upstream Policy

- **Upstream URL:** `https://github.com/InteractiveComputerGraphics/CompactNSearch`
- **Fork URL:** `https://github.com/offlineartisan/CompactNSearch`
- **Base commit:** `4d07da2ed7c3f7fe084c9b7f22273d045d7ead51` (`upstream/master`)
- **PR base branch:** `master`
- **Root license:** MIT (`LICENSE`, Copyright (c) 2016-present, CompactNSearch contributors)
- **Target file licenses:**
  - `src/CompactNSearch.cpp`: MIT (root license, no separate header)
  - `include/CompactNSearch.h`, `include/Config.h`, `include/DataStructures.h`, `include/PointSet.h`: MIT (root license)
  - `CMakeLists.txt`, `demo/CMakeLists.txt`, `demo/main.cpp`: MIT
  - `extern/libmorton`: MIT (untouched)
  - **Copyleft boundary:** None — pure MIT repository. `rattle-opt` may remain local or be pushed if the user asks.
- **AI policy:** None stated (`CONTRIBUTING.md` does not exist; no issue/PR templates in `.github/`).
- **Issue-first rule:** None stated.
- **Language standard:** C++11 (`set(CMAKE_CXX_STANDARD 11)`, `set(CMAKE_CXX_STANDARD_REQUIRED ON)` in `CMakeLists.txt`).
- **Formatter / warning gates:** No `.clang-format` in repo. Tab indentation, Allman braces (`{` on new line for functions/loops/blocks), `Type const&` / `Type const*` east-const style, `m_` member prefix.
- **CI workflows:** `.github/workflows/build-linux.yml` (`cmake -DCMAKE_BUILD_TYPE=Release .. && cmake --build build-release`), `.github/workflows/build-windows.yml` (MSVC Release).
- **Unit test suite:** None in upstream repo (only `demo/Demo`, which runs 50 Enright advection steps and has commented-out brute-force comparison helpers).
- **Work in flight:** Zero open PRs (`gh pr list --repo InteractiveComputerGraphics/CompactNSearch --state all`). Most recent commits:
  - `4d07da2` (`- Mac fix`, guards `USE_AVX2` on `APPLE`)
  - `1ed9aac` (rewrote neighborhood search to lock-free gather + added `CNS_AVX2_FLOAT` SoA+AVX2 path for single precision only, ~1.45x faster in float).

## 2. Intended Execution Environments & Build Matrix

| Target / Preset | Hot-Path Backend | Compiler / Arch | Default FP Contraction | Stack Constraints | Verification Method |
|---|---|---|---|---|---|
| **Linux x86-64 default** (`USE_DOUBLE_PRECISION=ON`, `USE_AVX2=OFF`) | `NeighborhoodSearch::query()` double SoA + runtime AVX2 dispatch (fallback: scalar SoA) | GCC 16.2.1 & Clang 23.1.5, x86-64 (`-O3`) | GCC: `-ffp-contract=fast` (no FMA without `-mfma`); Clang: `-ffp-contract=on` (no FMA without `-mfma`) | OpenMP worker thread stacks (typical 2–8 MB; target frames < 4 KB) | **run** (native x86-64, GCC & Clang, ASan+UBSan, `-fstack-usage`, pinned CPU-0 bench) |
| Linux x86-64 `USE_DOUBLE_PRECISION=ON`, `USE_AVX2=ON` | `NeighborhoodSearch::query()` double SoA + compile-time AVX2 (`-mavx2 -mpopcnt`) | GCC 16.2.1 & Clang 23.1.5, x86-64 (`-O3 -mavx2 -mpopcnt`) | No FMA (`-mfma` not set; intrinsics non-FMA) | Same | **run** (native x86-64, GCC & Clang) |
| Linux x86-64 `USE_DOUBLE_PRECISION=OFF`, `USE_AVX2=OFF` | Unmodified scalar float AoS path | GCC 16.2.1 & Clang 23.1.5, x86-64 | No FMA | Same | **run** (native x86-64 regression parity) |
| Linux x86-64 `USE_DOUBLE_PRECISION=OFF`, `USE_AVX2=ON` | Unmodified upstream `CNS_AVX2_FLOAT` | GCC 16.2.1 & Clang 23.1.5, x86-64 (`-O3 -mavx2 -mpopcnt`) | No FMA | Same | **run** (native x86-64 regression parity) |
| Linux ARM64 (`aarch64-linux-musl`) | Portable double SoA scalar/auto-vectorized fallback (`USE_DOUBLE_PRECISION=ON`, `USE_AVX2=OFF`) | `zig c++` (Clang/LLVM) `-target aarch64-linux-musl -O3` (default FP contraction & `-ffp-contract=off`) | Default ON (`fmadd`), strict OFF | Standard Linux/OpenMP thread stack | **run** (emulated via `qemu-aarch64-static`, correctness & FP-contraction check only — no timing claims) |
| Windows x86-64 (MSVC) | Scalar SoA (default) or compile-time `/arch:AVX2` (`USE_AVX2=ON`) | MSVC (`_MSC_VER`) | `/fp:precise` (no FMA) | Default 1 MB main thread stack | **not tested** (guarded cleanly by `#if`) |
| macOS (Apple Silicon / x86-64) | Portable double SoA fallback (`USE_AVX2` ignored on `APPLE`) | Apple Clang | `-ffp-contract=on` on arm64 | Standard pthread stack | **not tested** (ARM64 contraction audited via `zig c++` + QEMU) |

## 3. Configuration Options

| Option | Default | Effect on Output | Effect on Speed or Memory | Upstream Tests |
|---|---|---|---|---|
| `USE_DOUBLE_PRECISION` (`-DUSE_DOUBLE`) | **ON** | `Real = double` (ON) vs `Real = float` (OFF); changes distance rounding and cell boundaries | 2× position memory vs float; default build previously had no AVX2 path | Linux/Windows CI builds default (`ON`) |
| `USE_AVX2` (`-DUSE_AVX2`) | **OFF** | Bit-identical neighbor lists (non-FMA mul+add) | Upstream: float-only (~1.45× speedup in float), warned and ignored in double. With patch: enables compile-time AVX2 in both float and double; default double build also gains runtime AVX2 dispatch on x86-64 GCC/Clang | Not enabled in default CI |
| `BUILD_AS_SHARED_LIBS` | OFF | Shared vs static library linkage | None on hot loop | Not enabled in default CI |
| `BUILD_DEMO` | ON | Builds `demo/Demo` executable | None | Built in Linux/Windows CI |

## 4. Shipped-Build Impact Truth Table

| Target / Build Configuration | Executes `NeighborhoodSearch::query()` double SoA + AVX2? | Notes |
|---|---|---|
| **Default Linux x86-64 (`USE_DOUBLE_PRECISION=ON`, `USE_AVX2=OFF`)** | **Yes** (runtime-dispatched AVX2 on AVX2 CPUs; SoA scalar fallback on pre-AVX2 x86-64) | Headline shipped configuration |
| Linux x86-64 (`USE_DOUBLE_PRECISION=ON`, `USE_AVX2=ON`) | **Yes** (compile-time AVX2 double, zero dispatch overhead) | Previously emitted a warning and fell back to scalar AoS |
| Linux x86-64 (`USE_DOUBLE_PRECISION=OFF`, `USE_AVX2=OFF`) | No (preserves unmodified upstream scalar float path) | Regression-tested for 0-diff parity |
| Linux x86-64 (`USE_DOUBLE_PRECISION=OFF`, `USE_AVX2=ON`) | No (preserves unmodified upstream `CNS_AVX2_FLOAT` path) | Regression-tested for 0-diff parity |
| Linux ARM64 (`USE_DOUBLE_PRECISION=ON`, `USE_AVX2=OFF`) | Runs portable double SoA fallback (not AVX2) | Correctness & FP-contraction verified via QEMU |
| Single-point queries `query(set, idx, neighbors)` and `query(x, neighbors)` | No (do not use `m_cell_x` cell buffer) | Unchanged; regression-tested |

## 5. Numerical & Cross-Backend API Contract

- **Regime B (Bit-exact IEEE-754 binary64, `0 ULP` without FP contraction):**
  - Upstream scalar distance computation in `NeighborhoodSearch::query()` (`src/CompactNSearch.cpp:673-681`):
    ```cpp
    double dx = xa0 - xb0;
    double l2 = dx * dx;
    double dy = xa1 - xb1;
    l2 += dy * dy;
    double dz = xa2 - xb2;
    l2 += dz * dz;
    bool hit = (l2 < r2);
    ```
  - Exact evaluation order (5 IEEE-754 binary64 roundings, NO FMA):
    `l2 = add(add(mul(sub(xa0, xb0), sub(xa0, xb0)), mul(sub(xa1, xb1), sub(xa1, xb1))), mul(sub(xa2, xb2), sub(xa2, xb2)))`, compared strictly via IEEE-754 ordered less-than `l2 < r2` (`_CMP_LT_OQ`, false on NaN).
  - Matching upstream's explicit contract at `src/CompactNSearch.cpp:643-644`: *"The products and sums are computed as in the scalar loop (no FMA), so both versions find exactly the same neighbors."*
- **Two References:**
  1. **Previous implementation (compatibility):** Unmodified upstream `4d07da2` compiled with identical flags (`-O3`, default and `-ffp-contract=off`). Output neighbor lists must match **element-for-element in exact order** (0 differences across all points, point sets, and steps).
  2. **Independent reference (accuracy):** Independent brute-force $O(N^2)$ exact-order binary64 distance check (`l2 < r2`, matching `CompactNSearch::query` strict `<` predicate, plus high-precision `long double` / exact rational check on boundary cases to confirm zero unintended boundary drift). Note: `demo/main.cpp:75` uses `<=` while `CompactNSearch.cpp:681` uses `<`; our independent reference tests strict `<` and explicitly tests boundary points at `l2 == r2`, `nextafter(r2, 0)`, and `nextafter(r2, +inf)`.
- **FP contraction note:** On x86-64 without `-mfma` (default GCC/Clang `-O3` and `-mavx2 -mpopcnt`), no FMA instructions exist, so default flags and `-ffp-contract=off` are identical (`0 ULP`). On ARM64 (`zig c++ -target aarch64-linux-musl -O3`), default `-ffp-contract=on` may fuse `l2 += tmp * tmp` into `fmadd` in both baseline and candidate; we audit both default contraction and `-ffp-contract=off` under `qemu-aarch64-static`.

## 6. Stack Frame Budget

- Baseline (`g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -fstack-usage`):
  - `NeighborhoodSearch::query()`: `336` bytes static
  - `NeighborhoodSearch::query()._omp_fn.2` (Phase 4 search body): `400` bytes static
  - `NeighborhoodSearch::query()._omp_fn.1` (Phase 3b copy): `48` bytes static
  - `NeighborhoodSearch::query()._omp_fn.0` (Phase 2 clear): `64` bytes static
  - `NeighborhoodSearch::resize_point_set()`: `192` bytes static
- Budget:
  - Hard fail: any frame growth `> 32 KB`, or `query()` / `_omp_fn` exceeding `4 KB`.
  - Warn threshold: any frame growth `> 8 KB`.
  - Target: keep `query()` and any AVX2 helper well under `1 KB` static stack.

## 7. Role of Rattle on Each Target

- **x86-64 Linux (`rattle_opt/` on branch `rattle-opt`):** Proved `#![total]`, `0`-axiom Rattle crates (`compactnsearch_base` scalar binary64 3D squared-distance filter using `@rattle_dsp_proofs//dsp_core::{sub64, mul64, add64}` and `compactnsearch_opt` 4-lane `f64x4` AVX2 filter using `@rattle_dsp_proofs//dsp_core::{load_f64x4, store_f64x4}`), proved bit-exact (`0 ULP`) equivalent to scalar for all finite/infinite/NaN IEEE-754 inputs, compiled to `libcompactnsearch_rattle.so` and verified via direct C++ FFI parity & benchmark harness.
- **Native C++ backport (`perf/query-double-soa-simd`):** Zero-Rattle, idiomatic C++11 optimization shipped in `src/CompactNSearch.cpp` and `CMakeLists.txt` plus standalone parity test. Rattle proofs cover the Rattle kernels in `rattle_opt/` only — never the C++ backport.
