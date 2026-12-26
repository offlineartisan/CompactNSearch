#!/usr/bin/env bash
set -euo pipefail

# Reproducible end-to-end verification script for CompactNSearch rattle-opt
# and the clean native topic branch perf/query-double-soa-simd.

REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
RATTLE_OPT="$REPO_ROOT/rattle_opt"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
WORK="$HOME/scratch/compactnsearch-check-$$"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

cd "$REPO_ROOT"

echo "=== 1. Rattle proof tests & shared bridge build ==="
(
    cd "$RATTLE_OPT"
    bazel test --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --disk_cache="$CACHE" --nocache_test_results \
        @rattle_dsp_proofs//dsp_core:dsp_core_test //base/... //opt/...
    bazel build --override_module=rattle="${RATTLE_DSP:-$HOME/rattle}/rattle" --override_module=rattle_dsp_proofs="${RATTLE_DSP:-$HOME/rattle}/proofs" --disk_cache="$CACHE" //:compactnsearch_bridge //:libcompactnsearch_rattle.so
)
cp -f "$RATTLE_OPT/bazel-bin/libcompactnsearch_rattle.so" "$WORK/"

echo "=== 2. Zero-axiom, dup_scan, and objdump audit ==="
if grep -rnE '(^|\s)(axiom\b|proved\s*=\s*False|unproved\b|assume\b)' \
    "$RATTLE_OPT/base" "$RATTLE_OPT/opt" "$RATTLE_OPT/src" "$RATTLE_OPT/proofs" "$RATTLE_OPT/BUILD.bazel"; then
    echo "FAIL: axiom/unproved found in rattle_opt"
    exit 1
fi
echo "OK: 0 axioms / 0 unproved"

DUP_OUT="$(python3 ${RATTLE_DSP:-$HOME/rattle}/docs/dsp/tools/dup_scan.py --min 2 --extra "$RATTLE_OPT")"
if echo "$DUP_OUT" | grep -q "DUPLICATE OF dsp_core"; then
    echo "$DUP_OUT"
    echo "FAIL: dsp_core duplicate detected"
    exit 1
fi
echo "OK: 0 dsp_core duplicates"

objdump -d "$WORK/libcompactnsearch_rattle.so" > "$WORK/rattle.asm"
grep -q 'vsubpd' "$WORK/rattle.asm"
grep -q 'vcmpltpd' "$WORK/rattle.asm"
grep -q 'vmovmskpd' "$WORK/rattle.asm"
echo "OK: AVX2 binary64 instructions present in libcompactnsearch_rattle.so"

echo "=== 3. Direct C++ FFI parity check ==="
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -fno-fast-math -ffp-contract=off \
    -Iinclude -Irattle_opt/include \
    rattle_opt/harness/test_rattle_ffi.cpp src/CompactNSearch.cpp \
    -L"$WORK" -Wl,-rpath,"$WORK" -lcompactnsearch_rattle \
    -o "$WORK/test_rattle_ffi"
OMP_NUM_THREADS=1 "$WORK/test_rattle_ffi"

echo "=== 4. Clean native branch leakage & multi-target verification ==="
if git ls-tree -r --name-only perf/query-double-soa-simd | grep -qE 'rattle|\.rt$|\.antt$|BUILD\.bazel|MODULE\.bazel'; then
    echo "FAIL: Rattle/Bazel artifact leaked onto perf/query-double-soa-simd!"
    exit 1
fi
echo "OK: zero Rattle/Bazel leakage on perf/query-double-soa-simd"

git archive perf/query-double-soa-simd | tar -x -C "$WORK"
git show upstream/master:src/CompactNSearch.cpp > "$WORK/upstream_CompactNSearch.cpp"

g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/base_f64"
g++ -O3 -std=c++11 -fopenmp -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/base_f32"
OMP_NUM_THREADS=1 "$WORK/base_f64" --dump "$WORK/ref_f64.bin" >/dev/null
OMP_NUM_THREADS=1 "$WORK/base_f32" --dump "$WORK/ref_f32.bin" >/dev/null

LIBGOMP="$(g++ -print-file-name=libgomp.so)"
OMP_INC="$(dirname "$(g++ -print-file-name=include/omp.h)")"

for dbl in ON OFF; do
    for avx in OFF ON; do
        REF=$([ "$dbl" = "ON" ] && echo "$WORK/ref_f64.bin" || echo "$WORK/ref_f32.bin")
        BDIR="$WORK/gcc-dbl${dbl}-avx${avx}"
        cmake -S "$WORK" -B "$BDIR" -DCMAKE_BUILD_TYPE=Release -DUSE_DOUBLE_PRECISION=$dbl -DUSE_AVX2=$avx >/dev/null
        cmake --build "$BDIR" -j"$(nproc)" >/dev/null
        OMP_NUM_THREADS=1 "$BDIR/demo/test_parity" --compare "$REF"
        ctest --test-dir "$BDIR" --output-on-failure >/dev/null

        CDIR="$WORK/clang-dbl${dbl}-avx${avx}"
        cmake -S "$WORK" -B "$CDIR" -DCMAKE_BUILD_TYPE=Release \
            -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
            -DCMAKE_CXX_FLAGS="-idirafter $OMP_INC" \
            -DOpenMP_C_FLAGS="-fopenmp=libgomp" -DOpenMP_C_LIB_NAMES="gomp" \
            -DOpenMP_CXX_FLAGS="-fopenmp=libgomp" -DOpenMP_CXX_LIB_NAMES="gomp" \
            -DOpenMP_gomp_LIBRARY="$LIBGOMP" \
            -DUSE_DOUBLE_PRECISION=$dbl -DUSE_AVX2=$avx >/dev/null
        cmake --build "$CDIR" -j"$(nproc)" >/dev/null
        OMP_NUM_THREADS=1 "$CDIR/demo/test_parity" --compare "$REF"
    done
done

echo "=== 5. ASan + UBSan ==="
g++ -O2 -g -std=c++11 -fopenmp -DUSE_DOUBLE -fsanitize=address,undefined -fno-omit-frame-pointer \
    -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/src/CompactNSearch.cpp" -o "$WORK/asan_rt"
OMP_NUM_THREADS=1 "$WORK/asan_rt" --compare "$WORK/ref_f64.bin"

echo "=== 6. Stack usage audit (-fstack-usage) ==="
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -I"$WORK/include" -fstack-usage -c "$WORK/src/CompactNSearch.cpp" -o "$WORK/cns.o"
MAX_FRAME="$(awk -F'\t' '{if ($2+0 > m) m = $2+0} END {print m+0}' "$WORK/cns.su")"
echo "Max stack frame in CompactNSearch.cpp: ${MAX_FRAME} bytes"
if [ "$MAX_FRAME" -gt 4096 ]; then
    echo "FAIL: stack frame exceeded 4096 bytes ($MAX_FRAME)"
    exit 1
fi

echo "=== 7. ARM64 cross-compile + QEMU parity ==="
zig c++ -target aarch64-linux-musl -O3 -std=c++11 -fno-fast-math -DUSE_DOUBLE \
    -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/arm64_base_def"
zig c++ -target aarch64-linux-musl -O3 -std=c++11 -fno-fast-math -DUSE_DOUBLE \
    -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/src/CompactNSearch.cpp" -o "$WORK/arm64_cand_def"
zig c++ -target aarch64-linux-musl -O3 -std=c++11 -fno-fast-math -ffp-contract=off -DUSE_DOUBLE \
    -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/arm64_base_nc"
zig c++ -target aarch64-linux-musl -O3 -std=c++11 -fno-fast-math -ffp-contract=off -DUSE_DOUBLE \
    -I"$WORK/include" "$WORK/demo/test_parity.cpp" "$WORK/src/CompactNSearch.cpp" -o "$WORK/arm64_cand_nc"

qemu-aarch64-static "$WORK/arm64_base_def" --dump "$WORK/arm64_ref_def.bin" >/dev/null
qemu-aarch64-static "$WORK/arm64_cand_def" --compare "$WORK/arm64_ref_def.bin"
qemu-aarch64-static "$WORK/arm64_base_nc" --dump "$WORK/arm64_ref_nc.bin" >/dev/null
qemu-aarch64-static "$WORK/arm64_cand_nc" --compare "$WORK/arm64_ref_nc.bin"

echo "=== 8. Shutdown Bazel ==="
(cd "$RATTLE_OPT" && bazel shutdown)

echo "ALL CHECKS PASSED!"
