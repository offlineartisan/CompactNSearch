#include <CompactNSearch>
#include "compactnsearch_rattle.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

namespace
{
double thread_cpu_us()
{
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec * 1e6 + ts.tv_nsec * 1e-3;
}

double median_us(std::vector<double> samples)
{
    std::sort(samples.begin(), samples.end());
    std::size_t n = samples.size();
    return (n % 2 == 1) ? samples[n / 2] : 0.5 * (samples[n / 2 - 1] + samples[n / 2]);
}

__attribute__((noinline))
void upstream_sqdist3_batch_aos(
    double ax, double ay, double az,
    double const* aos, std::size_t n, double* out)
{
    for (std::size_t b = 0; b < n; ++b)
    {
        double const* xb = &aos[3 * b];
        double tmp = ax - xb[0];
        double l2 = tmp * tmp;
        tmp = ay - xb[1];
        l2 += tmp * tmp;
        tmp = az - xb[2];
        l2 += tmp * tmp;
        out[b] = l2;
    }
}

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
    std::mt19937_64 rng(0x123456789ABCDEF0ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Part A: Amortized batch kernel (n = 4096 candidates) comparing scalar AoS vs rattle-base vs rattle-opt
    std::size_t const N_BATCH = 4096;
    std::vector<double> b_aos(3 * N_BATCH);
    std::vector<double> b_cx(N_BATCH + 4, 0.0), b_cy(N_BATCH + 4, 0.0), b_cz(N_BATCH + 4, 0.0);
    std::vector<double> b_out(N_BATCH, 0.0);
    std::vector<uint32_t> b_hits(N_BATCH + 4, 0);
    for (std::size_t i = 0; i < N_BATCH; ++i)
    {
        double x = u01(rng), y = u01(rng), z = u01(rng);
        b_aos[3 * i + 0] = x; b_aos[3 * i + 1] = y; b_aos[3 * i + 2] = z;
        b_cx[i] = x; b_cy[i] = y; b_cz[i] = z;
    }

    int const warmup = 5;
    int const rounds = 25;
    double const r2 = 0.22;

    auto bench_fn = [&](auto&& fn) {
        std::vector<double> times;
        times.reserve(rounds);
        volatile double sink = 0.0;
        for (int r = -warmup; r < rounds; ++r)
        {
            double t0 = thread_cpu_us();
            double v = fn();
            double t1 = thread_cpu_us();
            sink += v;
            if (r >= 0) times.push_back(t1 - t0);
        }
        return median_us(times);
    };

    double sq_cpp = bench_fn([&]() {
        double acc = 0.0;
        for (int k = 0; k < 64; ++k) {
            upstream_sqdist3_batch_aos(0.5, 0.5, 0.5, b_aos.data(), N_BATCH, b_out.data());
            acc += b_out[k];
        }
        return acc;
    });
    double sq_rbase = bench_fn([&]() {
        double acc = 0.0;
        for (int k = 0; k < 64; ++k) {
            compactnsearch_rattle_sqdist3_batch_base(
                0.5, 0.5, 0.5, b_cx.data(), b_cx.size(), b_cy.data(), b_cy.size(), b_cz.data(), b_cz.size(),
                N_BATCH, b_out.data(), b_out.size());
            acc += b_out[k];
        }
        return acc;
    });
    double sq_ropt = bench_fn([&]() {
        double acc = 0.0;
        for (int k = 0; k < 64; ++k) {
            compactnsearch_rattle_sqdist3_batch_opt(
                0.5, 0.5, 0.5, b_cx.data(), b_cx.size(), b_cy.data(), b_cy.size(), b_cz.data(), b_cz.size(),
                N_BATCH, b_out.data(), b_out.size());
            acc += b_out[k];
        }
        return acc;
    });

    double flt_cpp = bench_fn([&]() {
        std::size_t acc = 0;
        for (int k = 0; k < 64; ++k)
            acc += upstream_filter_cell_aos(0.5, 0.5, 0.5, r2, b_aos.data(), 0, N_BATCH, b_hits.data());
        return static_cast<double>(acc);
    });
    double flt_rbase = bench_fn([&]() {
        std::size_t acc = 0;
        for (int k = 0; k < 64; ++k)
            acc += compactnsearch_rattle_filter_cell_base(
                0.5, 0.5, 0.5, r2, b_cx.data(), b_cx.size(), b_cy.data(), b_cy.size(), b_cz.data(), b_cz.size(),
                0, N_BATCH, b_hits.data(), b_hits.size());
        return static_cast<double>(acc);
    });
    double flt_ropt = bench_fn([&]() {
        std::size_t acc = 0;
        for (int k = 0; k < 64; ++k)
            acc += compactnsearch_rattle_filter_cell_opt(
                0.5, 0.5, 0.5, r2, b_cx.data(), b_cx.size(), b_cy.data(), b_cy.size(), b_cz.data(), b_cz.size(),
                0, N_BATCH, b_hits.data(), b_hits.size());
        return static_cast<double>(acc);
    });

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Rattle FFI kernel microbenchmark (64 x 4096 candidates, thread CPU median of " << rounds << " rounds):\n";
    std::cout << "  sqdist3_batch:\n";
    std::cout << "    upstream-aos-scalar : " << sq_cpp << " us (1.00x)\n";
    std::cout << "    rattle-base (FFI)   : " << sq_rbase << " us (" << (sq_cpp / sq_rbase) << "x)\n";
    std::cout << "    rattle-opt  (FFI)   : " << sq_ropt << " us (" << (sq_cpp / sq_ropt) << "x)\n";
    std::cout << "  filter_cell:\n";
    std::cout << "    upstream-aos-scalar : " << flt_cpp << " us (1.00x)\n";
    std::cout << "    rattle-base (FFI)   : " << flt_rbase << " us (" << (flt_cpp / flt_rbase) << "x)\n";
    std::cout << "    rattle-opt  (FFI)   : " << flt_ropt << " us (" << (flt_cpp / flt_ropt) << "x)\n";
    return 0;
}
