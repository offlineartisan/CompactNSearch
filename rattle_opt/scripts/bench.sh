#!/usr/bin/env bash
set -euo pipefail

# Pinned CPU-0 multi-arm benchmark comparing unmodified upstream/master against
# perf/query-double-soa-simd (default double build, USE_AVX2=ON, pre-AVX2 fallback,
# Clang, and float regression check) plus proved Rattle FFI kernels.

REPO_ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
WORK="$HOME/scratch/compactnsearch-bench-$$"
mkdir -p "$WORK"
trap 'rm -rf "$WORK"' EXIT

cd "$REPO_ROOT"

git show upstream/master:src/CompactNSearch.cpp > "$WORK/upstream_CompactNSearch.cpp"
git show perf/query-double-soa-simd:src/CompactNSearch.cpp > "$WORK/native_CompactNSearch.cpp"
sed 's/return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt");/return false;/' \
    "$WORK/native_CompactNSearch.cpp" > "$WORK/fallback_CompactNSearch.cpp"

cat > "$WORK/bench_driver.cpp" << 'EOF'
#include <CompactNSearch>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace CompactNSearch;

static double thread_cpu_ms()
{
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec * 1e3 + ts.tv_nsec * 1e-6;
}

static double median_ms(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    std::size_t n = v.size();
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

static std::vector<std::array<Real, 3>> make_sphere(std::size_t N, Real& radius_out)
{
    Real const r_omega = static_cast<Real>(0.15);
    Real const r_omega2 = r_omega * r_omega;
    radius_out = static_cast<Real>(2.0) * (static_cast<Real>(2.0) * r_omega / static_cast<Real>(N - 1));
    std::vector<std::array<Real, 3>> pts;
    pts.reserve(N * N * N);
    for (unsigned int i = 0; i < N; ++i)
        for (unsigned int j = 0; j < N; ++j)
            for (unsigned int k = 0; k < N; ++k)
            {
                std::array<Real, 3> x = {{
                    r_omega * (static_cast<Real>(2.0) * static_cast<Real>(i) / static_cast<Real>(N - 1) - static_cast<Real>(1.0)),
                    r_omega * (static_cast<Real>(2.0) * static_cast<Real>(j) / static_cast<Real>(N - 1) - static_cast<Real>(1.0)),
                    r_omega * (static_cast<Real>(2.0) * static_cast<Real>(k) / static_cast<Real>(N - 1) - static_cast<Real>(1.0))
                }};
                if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < r_omega2)
                {
                    x[0] += static_cast<Real>(0.35);
                    x[1] += static_cast<Real>(0.35);
                    x[2] += static_cast<Real>(0.35);
                    pts.push_back(x);
                }
            }
    return pts;
}

static uint64_t hash_all(NeighborhoodSearch const& ns)
{
    uint64_t h = 14695981039346656037ULL;
    auto mix = [&](uint64_t v) { h ^= v; h *= 1099511628211ULL; };
    for (unsigned int s = 0; s < ns.n_point_sets(); ++s)
    {
        auto const& ps = ns.point_set(s);
        for (unsigned int p = 0; p < ps.n_points(); ++p)
            for (unsigned int q = 0; q < ns.n_point_sets(); ++q)
            {
                auto const& nb = ps.neighbor_list(q, p);
                mix(nb.size());
                for (unsigned int id : nb) mix(id);
            }
    }
    return h;
}

static void run_case(char const* label, std::size_t N, int n_sets, int rounds)
{
    Real radius = 0;
    auto pts = make_sphere(N, radius);
    NeighborhoodSearch ns(radius, true);
    for (int s = 0; s < n_sets; ++s)
        ns.add_point_set(pts.front().data(), pts.size(), true, true);
    ns.find_neighbors(true);
    ns.z_sort();
    ns.point_set(0).sort_field(pts.data());
    ns.find_neighbors(true);

    for (int w = 0; w < 5; ++w)
        ns.find_neighbors(false);

    std::vector<double> q_ms, full_ms;
    q_ms.reserve(rounds);
    full_ms.reserve(rounds);
    for (int r = 0; r < rounds; ++r)
    {
        double t0 = thread_cpu_ms();
        ns.find_neighbors(false);
        double t1 = thread_cpu_ms();
        q_ms.push_back(t1 - t0);
    }
    for (int r = 0; r < rounds; ++r)
    {
        double t0 = thread_cpu_ms();
        ns.find_neighbors(true);
        double t1 = thread_cpu_ms();
        full_ms.push_back(t1 - t0);
    }
    uint64_t h = hash_all(ns);
    std::cout << std::fixed << std::setprecision(3)
              << "  " << label << " (pts=" << pts.size() * n_sets << "): "
              << "query=" << median_ms(q_ms) << " ms, "
              << "find_neighbors=" << median_ms(full_ms) << " ms, "
              << "hash=0x" << std::hex << h << std::dec << "\n";
}

int main()
{
    run_case("Demo-N30-2sets", 30, 2, 25);
    run_case("Dense-N45-1set", 45, 1, 25);
    return 0;
}
EOF

echo "Host CPU: $(lscpu | awk -F: '/Model name/{gsub(/^[ \t]+/, "", $2); print $2; exit}')"
echo "GCC     : $(g++ --version | head -n 1)"
echo "Clang   : $(clang++ --version | head -n 1)"
echo "Pinning : OMP_NUM_THREADS=1 taskset -c 0 (25 rounds after 5 warmup, thread CPU median)"
echo

# Compile all arms
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -Iinclude "$WORK/bench_driver.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/gcc_base_f64"
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -Iinclude "$WORK/bench_driver.cpp" "$WORK/native_CompactNSearch.cpp" -o "$WORK/gcc_cand_f64_rt"
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -DUSE_AVX2 -mavx2 -mpopcnt -Iinclude "$WORK/bench_driver.cpp" "$WORK/native_CompactNSearch.cpp" -o "$WORK/gcc_cand_f64_avx2"
g++ -O3 -std=c++11 -fopenmp -DUSE_DOUBLE -Iinclude "$WORK/bench_driver.cpp" "$WORK/fallback_CompactNSearch.cpp" -o "$WORK/gcc_cand_f64_fallback"

clang++ -O3 -std=c++11 -fopenmp=libgomp -DUSE_DOUBLE -Iinclude "$WORK/bench_driver.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/clang_base_f64"
clang++ -O3 -std=c++11 -fopenmp=libgomp -DUSE_DOUBLE -Iinclude "$WORK/bench_driver.cpp" "$WORK/native_CompactNSearch.cpp" -o "$WORK/clang_cand_f64_rt"

g++ -O3 -std=c++11 -fopenmp -DUSE_AVX2 -mavx2 -mpopcnt -Iinclude "$WORK/bench_driver.cpp" "$WORK/upstream_CompactNSearch.cpp" -o "$WORK/gcc_base_f32_avx2"
g++ -O3 -std=c++11 -fopenmp -DUSE_AVX2 -mavx2 -mpopcnt -Iinclude "$WORK/bench_driver.cpp" "$WORK/native_CompactNSearch.cpp" -o "$WORK/gcc_cand_f32_avx2"

echo "=== GCC 16.2.1 (double, DEFAULT USE_DOUBLE_PRECISION=ON) ==="
echo "[upstream-shipped default (USE_AVX2=OFF)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_base_f64"
echo "[native-backport default (USE_AVX2=OFF, runtime AVX2)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_cand_f64_rt"
echo "[native-backport (USE_AVX2=ON, compile-time AVX2)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_cand_f64_avx2"
echo "[native-backport (pre-AVX2 AoS fallback)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_cand_f64_fallback"

echo
echo "=== Clang 23.1.5 (double, DEFAULT USE_DOUBLE_PRECISION=ON) ==="
echo "[upstream-shipped default Clang (USE_AVX2=OFF)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/clang_base_f64"
echo "[native-backport default Clang (USE_AVX2=OFF, runtime AVX2)]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/clang_cand_f64_rt"

echo
echo "=== GCC 16.2.1 (float, USE_DOUBLE_PRECISION=OFF, USE_AVX2=ON regression check) ==="
echo "[upstream f32 USE_AVX2=ON]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_base_f32_avx2"
echo "[native f32 USE_AVX2=ON]"
OMP_NUM_THREADS=1 taskset -c 0 "$WORK/gcc_cand_f32_avx2"

if [ -f "$REPO_ROOT/rattle_opt/bazel-bin/libcompactnsearch_rattle.so" ]; then
    cp -f "$REPO_ROOT/rattle_opt/bazel-bin/libcompactnsearch_rattle.so" "$WORK/"
elif [ -f "$HOME/scratch/compactnsearch-work/libcompactnsearch_rattle.so" ]; then
    cp -f "$HOME/scratch/compactnsearch-work/libcompactnsearch_rattle.so" "$WORK/"
fi

if [ -f "$WORK/libcompactnsearch_rattle.so" ]; then
    echo
    echo "=== Proved Rattle FFI kernel microbenchmark ==="
    g++ -O3 -std=c++14 -fopenmp -DUSE_DOUBLE -fno-fast-math -ffp-contract=off \
        -Iinclude -Irattle_opt/include \
        rattle_opt/harness/bench_rattle_ffi.cpp "$WORK/upstream_CompactNSearch.cpp" \
        -L"$WORK" -Wl,-rpath,"$WORK" -lcompactnsearch_rattle \
        -o "$WORK/bench_rattle_ffi"
    OMP_NUM_THREADS=1 taskset -c 0 "$WORK/bench_rattle_ffi"
fi
