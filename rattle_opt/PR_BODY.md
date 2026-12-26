> **AI disclosure:** AI agents wrote this patch, its tests and this description, working under my direction.

In the default double-precision build (`USE_DOUBLE_PRECISION=ON`), `find_neighbors()` runs 1.54x to 1.78x faster on AVX2 x86-64 Linux CPUs. No build flag changes are needed, and `USE_AVX2=ON` now supports double precision as well.

## What users get

Measurements ran on an AMD Ryzen 9 7900X3D (Linux x86-64) pinned to CPU 0 (`OMP_NUM_THREADS=1 taskset -c 0`). Each number is the median thread CPU time over 25 rounds after 5 warm-up rounds, built in CMake Release (`-O3`) with default `USE_DOUBLE_PRECISION=ON`.

| Config | Workload | Upstream (`query` / `find`) | Patched (`query` / `find`) | Speedup |
|---|---|---|---|---|
| GCC 16.2.1 default | Demo, 25k pts | 15.985 / 15.795 ms | 8.761 / 8.856 ms | 1.82x / 1.78x |
| GCC 16.2.1 default | Dense, 44k pts | 16.513 / 16.669 ms | 10.687 / 10.832 ms | 1.55x / 1.54x |
| GCC 16.2.1 `USE_AVX2=ON` | Demo, 25k pts | 15.985 / 15.795 ms | 8.837 / 8.840 ms | 1.81x / 1.79x |
| GCC 16.2.1 `USE_AVX2=ON` | Dense, 44k pts | 16.513 / 16.669 ms | 11.097 / 10.872 ms | 1.49x / 1.53x |
| Clang 23.1.5 default | Demo, 25k pts | 16.654 / 15.771 ms | 9.023 / 9.166 ms | 1.85x / 1.72x |
| Clang 23.1.5 default | Dense, 44k pts | 16.892 / 16.950 ms | 14.275 / 12.208 ms | 1.18x / 1.39x |

Workloads: `Demo` is 2 point sets of 12,712 points (`N=30`, 25,424 total). `Dense` is 1 point set of 44,455 points (`N=45`). Baseline is upstream `4d07da2`.

Who sees no change:
- Single-precision builds (`USE_DOUBLE_PRECISION=OFF`, with `USE_AVX2=OFF` or `ON`).
- Single-point queries `find_neighbors(point_set_id, point_index, neighbors)` and `find_neighbors(x, neighbors)`.
- Non-x86-64 targets (ARM64, macOS) and MSVC builds with `USE_AVX2=OFF`.
- Pre-AVX2 x86-64 CPUs. The runtime check falls back to the original AoS layout and scalar loop (`15.732` / `16.431 ms` vs `15.985` / `16.513 ms`, ~1.00x).

Complete cost (default double GCC 16.2.1 `-O3` on a minimal linked caller):
- Linked size (`size`): `.text` `66,942` -> `75,376` B (+8,434 B), `.data` `968` -> `976` B (+8 B), `.bss` `280` -> `320` B (+40 B), total `68,190` -> `76,672` B (+8,482 B).
- Runtime helpers (`nm -u` diff): 0 new undefined symbols.
- Stack frames (`gcc -O3 -fstack-usage`): `query()` `336` -> `416` B (+80 B), `_omp_fn.2` `400` -> `512` B (+112 B), `search_cell_avx2_double` `384` B. Deepest call path grows from `736` to `1,312` B.
- Added code: +191 / -16 lines in `src/CompactNSearch.cpp` and `CMakeLists.txt`, plus `demo/test_parity.cpp` (+410 lines) and `demo/CMakeLists.txt` (+7 lines). No new CMake options and no public header changes.

## What changed

- `src/CompactNSearch.cpp`:
  - Extended the existing `CNS_AVX2_FLOAT` padded SoA layout and `compress_lut` hit compaction to double precision (`CNS_AVX2_DOUBLE` and `CNS_AVX2_DOUBLE_RUNTIME`).
  - Added `search_cell_avx2_double()`, marked `__attribute__((target("avx2,popcnt")))` in runtime-dispatch mode. It tests 4 `double` candidates per iteration with non-FMA `_mm256_sub_pd`, `_mm256_mul_pd`, and `_mm256_add_pd` to match scalar rounding order.
  - Tail lanes are masked with `m &= (1 << rest) - 1` and compacted via `compress_lut[m]` and `_mm_popcnt_u32`.
  - `NeighborhoodSearch::query()` checks `__builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt")` once per call. When AVX2 is absent, it uses the original AoS layout and scalar loop.
  - Reached by `NeighborhoodSearch::find_neighbors(bool)`.
- `CMakeLists.txt`:
  - Allowed `USE_AVX2=ON` for both single and double precision while keeping the `APPLE` guard. Enabled CTest when `BUILD_DEMO=ON`.
- `demo/test_parity.cpp` and `demo/CMakeLists.txt`:
  - Added standalone parity test `test_parity` (registered with CTest). It compares neighbor lists against a brute-force reference across empty sets, sizes 1 to 33, exact `l2 == r2` and `nextafter` boundaries, negative coordinates, multi-set activation tables, `z_sort`, `resize_point_set`, single-point queries, and Enright advection.

## Testing

> **Parity scope:** "bit-exact", "0 ULP", "0 LSB" and similar wording here means our tests found no differences on AMD Ryzen 9 7900X3D Linux x86-64 and emulated aarch64-linux-musl (`qemu-aarch64-static`), with GCC 16.2.1, Clang 23.1.5, and Zig C++ 0.17.1 under `-O3` (and `-ffp-contract=off` on ARM64). We have not tested other architectures.

- **Linux x86-64 (run):**
  - GCC 16.2.1 and Clang 23.1.5 Release across all 4 combinations (`USE_DOUBLE_PRECISION=ON/OFF` and `USE_AVX2=OFF/ON`): `test_parity` passed with 0 differences against upstream `4d07da2` dumps (733,753 double words, 746,889 float words) and 0 differences against brute force.
  - `Demo` (50 Enright steps, default GCC Release): passed.
  - ASan + UBSan (`g++ -O2 -g -fsanitize=address,undefined` on default runtime AVX2 double, `USE_AVX2=ON` double, and `USE_AVX2=ON` float): passed with 0 findings.
- **Linux ARM64 (run under `qemu-aarch64-static`, correctness only):**
  - `zig c++ -target aarch64-linux-musl -O3 -fno-fast-math` with default FP contraction and `-ffp-contract=off`: `test_parity` passed with 0 differences against upstream `4d07da2`.
- **Windows MSVC and macOS:** not tested.

Commands to rerun:
```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
./build/demo/Demo
```

## Proof

> **Proof scope:** the proofs cover our separate Rattle kernels, not this patch.

Our separate Rattle kernels (`compactnsearch_base` scalar binary64 3D squared-distance filter and `compactnsearch_opt` 4-lane `f64x4` AVX2 filter with tail masking) were proved total with 0 axioms. For every binary64 input (including boundaries, NaN, and Inf), each lane matches exact non-FMA scalar squared distance (0 ULP) and emits the identical ordered hit list. Checked locally with `bazel test @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...` (the local `rattle-opt` branch is not pushed to a public URL).
