#include <CompactNSearch>
#include "compactnsearch_rattle.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

namespace
{
using Clock = std::chrono::steady_clock;

double median_us(std::vector<double> samples)
{
    std::sort(samples.begin(), samples.end());
    std::size_t n = samples.size();
    return (n % 2 == 1) ? samples[n / 2] : 0.5 * (samples[n / 2 - 1] + samples[n / 2]);
}

// Exact upstream scalar AoS candidate-filter loop (CompactNSearch.cpp:670-682).
__attribute__((noinline))
std::size_t upstream_filter_cell_aos(
    double ax, double ay, double az, double r2,
    double const* cell_x, std::size_t b_begin, std::size_t b_end,
    uint32_t* hits)
{
    std::size_t n_hits = 0;
    for (std::size_t b = b_begin; b < b_end; ++b)
    {
        double const* xb = &cell_x[3 * b];
        double tmp = ax - xb[0];
        double l2 = tmp * tmp;
        tmp = ay - xb[1];
        l2 += tmp * tmp;
        tmp = az - xb[2];
        l2 += tmp * tmp;
        hits[n_hits] = static_cast<uint32_t>(b);
        n_hits += static_cast<std::size_t>(l2 < r2);
    }
    return n_hits;
}
} // namespace

int main()
{
    // Build a realistic cell-candidate workload: 2048 cells x ~18 points/cell (~36,864 candidates),
    // 256 query points each testing 27 cells (~486 candidates/query), ~15% hit rate.
    std::mt19937_64 rng(0x123456789ABCDEF0ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    std::size_t const n_cells = 512;
    std::vector<std::size_t> cell_start(n_cells + 1, 0);
    std::uniform_int_distribution<std::size_t> csz(8, 28);
    for (std::size_t c = 0; c < n_cells; ++c)
        cell_start[c + 1] = cell_start[c] + csz(rng);
    std::size_t const n_total = cell_start[n_cells];
    std::size_t const stride = n_total + 4;

    std::vector<double> aos(3 * n_total);
    std::vector<double> cx(stride, 0.0), cy(stride, 0.0), cz(stride, 0.0);
    for (std::size_t i = 0; i < n_total; ++i)
    {
        double x = u01(rng), y = u01(rng), z = u01(rng);
        aos[3 * i + 0] = x; aos[3 * i + 1] = y; aos[3 * i + 2] = z;
        cx[i] = x; cy[i] = y; cz[i] = z;
    }

    double const r2 = 0.22; // ~15% hit rate in unit cube around (0.5, 0.5, 0.5)
    std::vector<uint32_t> hits(64);
    int const warmup = 5;
    int const rounds = 25;

    auto bench_arm = [&](auto&& fn) {
        std::vector<double> times;
        times.reserve(rounds);
        volatile std::size_t sink = 0;
        for (int r = -warmup; r < rounds; ++r)
        {
            auto t0 = Clock::now();
            std::size_t acc = 0;
            for (std::size_t q = 0; q < 128; ++q)
            {
                double ax = cx[q], ay = cy[q], az = cz[q];
                for (std::size_t c = 0; c < 27; ++c)
                {
                    std::size_t cid = (q * 13 + c) % n_cells;
                    acc += fn(ax, ay, az, cell_start[cid], cell_start[cid + 1]);
                }
            }
            auto t1 = Clock::now();
            sink += acc;
            if (r >= 0)
                times.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count());
        }
        return std::pair<double, std::size_t>{median_us(times), static_cast<std::size_t>(sink)};
    };

    auto res_cpp = bench_arm([&](double ax, double ay, double az, std::size_t b0, std::size_t b1) {
        return upstream_filter_cell_aos(ax, ay, az, r2, aos.data(), b0, b1, hits.data());
    });
    auto res_rbase = bench_arm([&](double ax, double ay, double az, std::size_t b0, std::size_t b1) {
        return compactnsearch_rattle_filter_cell_base(
            ax, ay, az, r2, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
            b0, b1, hits.data(), hits.size());
    });
    auto res_ropt = bench_arm([&](double ax, double ay, double az, std::size_t b0, std::size_t b1) {
        return compactnsearch_rattle_filter_cell_opt(
            ax, ay, az, r2, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
            b0, b1, hits.data(), hits.size());
    });

    if (res_cpp.second != res_rbase.second || res_cpp.second != res_ropt.second)
    {
        std::cerr << "MISMATCH in total hit count: cpp=" << res_cpp.second
                  << " rbase=" << res_rbase.second << " ropt=" << res_ropt.second << "\n";
        return 1;
    }

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Kernel microbenchmark (128 queries x 27 cells, median of " << rounds << " rounds, total_hits="
              << res_cpp.second << "):\n";
    std::cout << "  upstream-aos-scalar : " << res_cpp.first << " us (1.00x)\n";
    std::cout << "  rattle-base (FFI)   : " << res_rbase.first << " us (" << (res_cpp.first / res_rbase.first) << "x)\n";
    std::cout << "  rattle-opt  (FFI)   : " << res_ropt.first << " us (" << (res_cpp.first / res_ropt.first) << "x)\n";
    return 0;
}
