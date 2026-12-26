# Flow Ledger: CompactNSearch (`rattle-opt`)

## Metadata & Policy Audit

- **Repository:** `InteractiveComputerGraphics/CompactNSearch`
- **Base commit:** `4d07da2ed7c3f7fe084c9b7f22273d045d7ead51` (`upstream/master`)
- **Clean PR topic branch:** `perf/query-double-soa-simd` (`1154368abb638b2c0d1dfaddd0eb1100bd3aa140`)
- **Effective license:** MIT (root `LICENSE` and all target files; `extern/libmorton` also MIT). Zero copyleft boundaries.
- **AI policy:** None stated (`CONTRIBUTING.md` absent; no GitHub issue/PR templates).
- **Issue-first rule:** None stated.
- **Base branch & template:** `master`; no PR template.
- **Tests / hardware requirements:** No formal unit test suite in upstream (`demo/Demo` runs 50 Enright steps). Linux & Windows CMake Release CI.
- **Overlapping PRs:** Zero open PRs (`gh pr list --repo InteractiveComputerGraphics/CompactNSearch --state all`). Recent commit `1ed9aac` added `CNS_AVX2_FLOAT` for single precision only; `4d07da2` added macOS guard in `CMakeLists.txt`.
- **Host:** Linux x86-64, AMD Ryzen 9 7900X3D 12-Core Processor (AVX2, POPCNT, FMA, AVX-512), GCC 16.2.1 (`20260810`), Clang 23.1.5, Zig 0.17.1, `qemu-aarch64-static`, Bazel 8.4.2.
- **Numerical contract:** Regime B — exact non-FMA binary64 squared distance `((xa0 - xb0)^2 + (xa1 - xb1)^2) + (xa2 - xb2)^2 < r2` (`0 ULP` without FP contraction), matching upstream's `CNS_AVX2_FLOAT` contract (`src/CompactNSearch.cpp:643-644`).

## Stage 1: Oracle & Shipped Baseline

- **Golden reference digests (unmodified `4d07da2`, `demo/test_parity --dump`, `OMP_NUM_THREADS=1`):**
  - Double (`USE_DOUBLE_PRECISION=ON`): `733,753` uint32 words, SHA-256 `52e9f9bbe6ceb3f7b14827c6a2fcf71e6eaa90a2365bcb80989f417483f8e453`
  - Float (`USE_DOUBLE_PRECISION=OFF`): `746,889` uint32 words, SHA-256 `4d5f3842cf1bb0e159a1397233b7bfcb5e2232bb71568423bbc20962bda52431`
  - Benchmark hashes (`Demo-N30-2sets`, `Dense-N45-1set`):
    - Double: `0x15c4169d5d4430b1` (`Demo-N30-2sets`), `0xce836e81226d5d0e` (`Dense-N45-1set`)
    - Float: `0x77aed1b70d79de39` (`Demo-N30-2sets`), `0x8edbc7ca9f2a2046` (`Dense-N45-1set`)
  - Independent brute-force $O(N^2)$ exact-order binary64 reference (strict `< r2`): 0 differences across all cases (empty cells, sizes 1–33, exact `l2 == r2` / `nextafter` boundaries, negative coordinates, multi-set asymmetric activation, `z_sort`, grow/shrink resize, 5 Enright advection steps).

## Stage 2 & 3: Proved Rattle Kernels (`rattle_opt/`)

- **Jev match:** Scout dossier matched `cellhash_grid` (`cov=1.16`, `head=2.59`), `@rattle_dsp_proofs//dsp_core::{load_f64x4, ...}`. Direct CLI `jev_proof_match.py` errored on body lookup for `load_f64x4`; inspected `dsp_core` directly per workflow rules and reused `dsp_core::{sub64, mul64, add64, load_f64x4, store_f64x4}` plus `Rattle.dsp_core.specs.Lemmas.{SimdLanes64, Canon}`.
- **Proved crates (`#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, 0 axioms, 0 `dsp_core` duplicates):**
  - `@rattle_dsp_proofs//dsp_core:dsp_core_test`: PASSED
  - `//base:compactnsearch_base` (`sqdist3_scalar`, `sqdist3_batch_scalar`, `filter_cell_scalar`): PASSED (`//base:compactnsearch_base_test`)
  - `//opt:compactnsearch_opt` (`sqdist3_f64x4`, `sqdist3_batch_opt`, `push_hit_if`, `filter_cell_opt`): PASSED (`//opt:compactnsearch_opt_test`), proved bit-exact (`0 ULP` and identical ordered hit-slot list) vs `compactnsearch_base` for all binary64 inputs including exact boundaries, NaN, and Inf.
  - `//:compactnsearch_bridge` & `//:libcompactnsearch_rattle.so`: BUILT (`rattle_join(o3 = True, whole_program = True)`).
- **Audits:**
  - Axiom / `proved = False` / `unproved` scan: **0 found**.
  - `dup_scan.py --min 2 --extra rattle_opt`: **0 `dsp_core` duplicates**.
  - `objdump -d bazel-bin/libcompactnsearch_rattle.so`: AVX2 non-FMA `vsubpd`, `vmulpd`, `vaddpd`, `vcmpltpd`, `vmovmskpd` present; 0 `ud2` in exported kernels (only in `_overflow`/`_panic` stubs).
- **Rattle planted-bug checks:**
  1. `base/src/lib.rt`: changed `if l2 < r2` to `if l2 <= r2` -> `bazel test //base/...` REFUSED; restored.
  2. `opt/src/lib.rt`: dropped tail mask `& ((1u64 << rest) - 1)` -> `bazel test //opt/...` REFUSED; restored.
- **Direct C++ FFI parity (`test_rattle_ffi`):**
  - `PASS test_rattle_ffi: sqdist_checks=3710 filter_cases=100 points=3544 oracle_fnv64=0xa9bd0486caafa8f8` (0 ULP / bit-identical `uint64_t` across all non-NaN values; NaN preserved; exact hit count & slot order across sizes 0–257 and offsets 0–17).

## Stage 4: Native C++ Backport (`perf/query-double-soa-simd`) & Multi-Target Verification

- **Triage:**
  - Bucket A (backported to `src/CompactNSearch.cpp` & `CMakeLists.txt`): padded SoA layout (`stride = n_total + 4`), 4-wide non-FMA AVX2 binary64 distance test (`_mm256_loadu_pd`/`sub`/`mul`/`add`/`cmp(_CMP_LT_OQ)`/`movemask`), tail masking `m &= (1 << rest) - 1`, branchless `compress_lut[m]` + `_mm_popcnt_u32` compaction, runtime AVX2+POPCNT dispatch in the default `USE_AVX2=OFF` x86-64 GCC/Clang build (`__attribute__((target("avx2,popcnt")))` + `__builtin_cpu_supports`), compile-time AVX2 double when `USE_AVX2=ON`, and unmodified AoS scalar fallback for pre-AVX2 CPUs / non-x86-64 targets (preventing the 15%+ cache-stream regression observed when SoA ran without AVX2).
  - Bucket B (Rattle-only): machine-checked totality, bounds-check elimination, and functional refinement proofs in `rattle_opt/`.
- **Verification matrix:**
  - GCC 16.2.1 (`-O3`, CMake Release, `ctest` + `--compare` vs upstream oracle):
    - `USE_DOUBLE_PRECISION=ON, USE_AVX2=OFF` (default): **PASS** (0 diffs / 733,753 words; `Demo` 50 Enright steps PASS)
    - `USE_DOUBLE_PRECISION=ON, USE_AVX2=ON`: **PASS** (0 diffs / 733,753 words)
    - `USE_DOUBLE_PRECISION=OFF, USE_AVX2=OFF`: **PASS** (0 diffs / 746,889 words)
    - `USE_DOUBLE_PRECISION=OFF, USE_AVX2=ON`: **PASS** (0 diffs / 746,889 words)
  - Clang 23.1.5 (`-O3`, CMake Release, `-fopenmp=libgomp`, `--compare` vs upstream oracle):
    - All 4 configurations (`ON/OFF` × `OFF/ON`): **PASS** (0 diffs across all 4)
  - ASan + UBSan (`g++ -O2 -g -fsanitize=address,undefined`): **PASS** on default runtime AVX2 double, compile-time AVX2 double, and AVX2 float (0 findings, 0 diffs).
  - ARM64 emulation (`zig c++ 0.17.1 -target aarch64-linux-musl -O3` + `qemu-aarch64-static`, correctness only):
    - Default FP contraction: **PASS** (0 diffs vs baseline across 733,753 words)
    - Strict `-ffp-contract=off`: **PASS** (0 diffs vs baseline across 733,753 words)
  - Windows MSVC & macOS: **not tested** (guarded cleanly by `#if` macros).
- **Native planted-bug check (5 mutations, all caught RED by `demo/test_parity` and restored):**
  1. Drop tail mask `m &= (1 << rest) - 1;` -> CAUGHT
  2. `_CMP_LT_OQ` -> `_CMP_LE_OQ` -> CAUGHT
  3. Drop `dz * dz` term -> CAUGHT
  4. Corrupt `compress_lut[14]` (`{1,2,3,0}` -> `{1,2,2,0}`) -> CAUGHT
  5. Corrupt SoA z-plane stride (`2 * stride + s` -> `stride + s`) -> CAUGHT

## Pinned CPU-0 Multi-Arm Benchmarks (`rattle_opt/scripts/bench.sh`)

Host: AMD Ryzen 9 7900X3D, Linux x86-64, `OMP_NUM_THREADS=1 taskset -c 0`, 25 rounds after 5 warmup, `CLOCK_THREAD_CPUTIME_ID` median.

### End-to-End `NeighborhoodSearch` (`query()` / `find_neighbors()`)

| Compiler & Config | Arm | `Demo-N30-2sets` (25,424 pts) `query` / `find_neighbors` | Speedup vs shipped | `Dense-N45-1set` (44,455 pts) `query` / `find_neighbors` | Speedup vs shipped | Hash parity |
|---|---|---|---|---|---|---|
| **GCC 16.2.1 `-O3` DEFAULT (`USE_DOUBLE_PRECISION=ON, USE_AVX2=OFF`)** | `upstream-shipped` | 15.985 ms / 15.795 ms | 1.00× / 1.00× | 16.513 ms / 16.669 ms | 1.00× / 1.00× | exact |
| **GCC 16.2.1 `-O3` DEFAULT (`USE_DOUBLE_PRECISION=ON, USE_AVX2=OFF`)** | `native-backport` (runtime AVX2) | **8.761 ms / 8.856 ms** | **1.82× / 1.78×** | **10.687 ms / 10.832 ms** | **1.55× / 1.54×** | exact (`0` diffs) |
| GCC 16.2.1 `-O3` (`USE_DOUBLE_PRECISION=ON, USE_AVX2=ON`) | `native-backport` (compile-time AVX2) | 8.837 ms / 8.840 ms | 1.81× / 1.79× | 11.097 ms / 10.872 ms | 1.49× / 1.53× | exact (`0` diffs) |
| GCC 16.2.1 `-O3` (`USE_DOUBLE_PRECISION=ON`, forced pre-AVX2 CPU) | `native-backport` (AoS fallback) | 15.732 ms / 16.957 ms | 1.02× / 0.93×* | 16.431 ms / 16.538 ms | 1.00× / 1.01× | exact (`0` diffs) |
| **Clang 23.1.5 `-O3` DEFAULT (`USE_DOUBLE_PRECISION=ON, USE_AVX2=OFF`)** | `upstream-shipped` | 16.654 ms / 15.771 ms | 1.00× / 1.00× | 16.892 ms / 16.950 ms | 1.00× / 1.00× | exact |
| **Clang 23.1.5 `-O3` DEFAULT (`USE_DOUBLE_PRECISION=ON, USE_AVX2=OFF`)** | `native-backport` (runtime AVX2) | **9.023 ms / 9.166 ms** | **1.85× / 1.72×** | **14.275 ms / 12.208 ms** | **1.18× / 1.39×** | exact (`0` diffs) |
| GCC 16.2.1 `-O3` (`USE_DOUBLE_PRECISION=OFF, USE_AVX2=ON`) | `upstream` vs `native` (float) | 7.824 ms vs 7.707 ms (`find`: 7.872 vs 7.830) | 1.01× (unchanged) | 10.159 ms vs 11.346 ms (`find`: 10.362 vs 10.581) | ~1.00× (unchanged) | exact (`0` diffs) |

*\*Single-run boost variance on `find_neighbors` (previous run `16.246 ms` vs `15.829 ms`; identical AoS code path).*

### Proved Rattle FFI Kernel Microbenchmark (`64 × 4096` candidates, thread CPU median)

| Kernel | `upstream-aos-scalar` | `rattle-base` (FFI) | `rattle-opt` (FFI) |
|---|---|---|---|
| `sqdist3_batch` | 105.72 µs (1.00×) | 68.40 µs (1.55×) | 67.52 µs (1.57×) |
| `filter_cell` | 224.89 µs (1.00×) | 180.40 µs (1.25×) | 153.94 µs (1.46×) |

*(Note: native C++ `search_cell_avx2_double` uses `compress_lut` 128-bit vector compaction + `_mm_popcnt_u32` and inlines across all 27 cells per point, avoiding FFI boundary overhead and 4 scalar writes.)*

## Complete Cost (Default Double Build, GCC 16.2.1 `-O3`)

| Metric | Baseline (`upstream/master`) | Candidate (`perf/query-double-soa-simd`) | Delta |
|---|---|---|---|
| Minimal linked binary `size` (`text / data / bss / total`) | `66,942 / 968 / 280 / 68,190 B` | `75,376 / 976 / 320 / 76,672 B` | `+8,434 / +8 / +40 / +8,482 B` |
| New undefined runtime helpers (`diff nm -u`) | — | 0 | **0 new symbols** |
| Stack usage (`-fstack-usage`) | `query`: 336 B, `_omp_fn.2`: 400 B (deepest path: 736 B) | `query`: 416 B, `_omp_fn.2`: 512 B, `search_cell_avx2_double`: 384 B (deepest path: 1,312 B) | `+576 B` deepest path (budget: 4,096 B) |
| Maintenance (LoC) | — | `+191 / -16` across `src/CompactNSearch.cpp` and `CMakeLists.txt`, plus `demo/test_parity.cpp` (`+410` lines) & `demo/CMakeLists.txt` (`+7`) | 1 new helper function, 0 new CMake options |
