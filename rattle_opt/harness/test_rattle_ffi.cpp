#include <CompactNSearch>
#include "compactnsearch_rattle.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace
{
inline uint64_t f64_bits(double x)
{
    uint64_t u = 0;
    std::memcpy(&u, &x, sizeof(u));
    return u;
}

inline double cpp_sqdist3(double ax, double ay, double az, double bx, double by, double bz)
{
    double tmp = ax - bx;
    double l2 = tmp * tmp;
    tmp = ay - by;
    l2 += tmp * tmp;
    tmp = az - bz;
    l2 += tmp * tmp;
    return l2;
}

std::size_t cpp_filter_cell_aos(
    double ax, double ay, double az, double r2,
    double const* cell_x, std::size_t b_begin, std::size_t b_end,
    uint32_t* hits)
{
    std::size_t n_hits = 0;
    for (std::size_t b = b_begin; b < b_end; ++b)
    {
        double const* xb = &cell_x[3 * b];
        double l2 = cpp_sqdist3(ax, ay, az, xb[0], xb[1], xb[2]);
        hits[n_hits] = static_cast<uint32_t>(b);
        n_hits += static_cast<std::size_t>(l2 < r2);
    }
    return n_hits;
}

// FNV-1a 64-bit digest over complete neighbor lists for quick deterministic oracle check.
uint64_t hash_neighbors(CompactNSearch::NeighborhoodSearch const& nsearch)
{
    uint64_t h = 14695981039346656037ULL;
    auto mix = [&](uint64_t v) {
        h ^= v;
        h *= 1099511628211ULL;
    };
    std::size_t const n_sets = nsearch.n_point_sets();
    mix(n_sets);
    for (unsigned int s = 0; s < n_sets; ++s)
    {
        auto const& ps = nsearch.point_set(s);
        mix(ps.n_points());
        for (unsigned int p = 0; p < ps.n_points(); ++p)
        {
            for (unsigned int q = 0; q < n_sets; ++q)
            {
                auto const& lst = ps.neighbor_list(q, p);
                mix(lst.size());
                for (unsigned int nb : lst)
                    mix(nb);
            }
        }
    }
    return h;
}
} // namespace

int main()
{
    std::mt19937_64 rng(0xC0FAC75E42C4ULL);
    std::uniform_real_distribution<double> dist(-1.5, 1.5);

    // 1. Exhaustive kernel parity across sizes, non-zero b_begin offsets, and boundary radii.
    std::vector<std::size_t> const sizes = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 257};
    std::vector<std::size_t> const offsets = {0, 1, 3, 5, 17};

    std::size_t total_sqdist_checks = 0;
    std::size_t total_filter_checks = 0;

    for (std::size_t off : offsets)
    {
        for (std::size_t n : sizes)
        {
            std::size_t const b_begin = off;
            std::size_t const b_end = off + n;
            std::size_t const padded = b_end + 4;

            std::vector<double> cx(padded, 0.0), cy(padded, 0.0), cz(padded, 0.0);
            std::vector<double> aos(3 * padded, 0.0);

            double const ax = 0.25, ay = -0.35, az = 0.5;
            double const r = 0.75;
            double const r2 = r * r;

            for (std::size_t i = 0; i < b_end; ++i)
            {
                double x = dist(rng), y = dist(rng), z = dist(rng);
                // Inject exact boundary & edge cases into the active range
                if (i >= b_begin)
                {
                    std::size_t rel = i - b_begin;
                    if (rel == 0) { x = ax + r; y = ay; z = az; } // exact l2 == r2 (must be excluded)
                    else if (rel == 1) { x = ax + std::nextafter(r, 0.0); y = ay; z = az; } // just inside
                    else if (rel == 2) { x = ax + std::nextafter(r, 1e9); y = ay; z = az; } // just outside
                    else if (rel == 3) { x = ax; y = ay; z = az; } // zero distance
                    else if (rel == 4) { x = std::numeric_limits<double>::quiet_NaN(); y = ay; z = az; } // NaN
                    else if (rel == 5) { x = std::numeric_limits<double>::infinity(); y = ay; z = az; } // Inf
                }
                cx[i] = x; cy[i] = y; cz[i] = z;
                aos[3 * i + 0] = x; aos[3 * i + 1] = y; aos[3 * i + 2] = z;
            }
            // Put tempting values inside padding slots (distance 0) to catch any tail-mask bug!
            for (std::size_t i = b_end; i < padded; ++i)
            {
                cx[i] = ax; cy[i] = ay; cz[i] = az;
            }

            // 1a. sqdist3_batch parity (0 ULP, bit-identical for all non-NaN; NaN must stay NaN)
            if (b_end > 0)
            {
                std::vector<double> out_base(b_end, -1.0), out_opt(b_end, -1.0);
                compactnsearch_rattle_sqdist3_batch_base(
                    ax, ay, az, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
                    b_end, out_base.data(), out_base.size());
                compactnsearch_rattle_sqdist3_batch_opt(
                    ax, ay, az, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
                    b_end, out_opt.data(), out_opt.size());
                for (std::size_t i = 0; i < b_end; ++i)
                {
                    double ref = cpp_sqdist3(ax, ay, az, cx[i], cy[i], cz[i]);
                    bool ref_nan = std::isnan(ref);
                    if (ref_nan)
                    {
                        if (!std::isnan(out_base[i]) || !std::isnan(out_opt[i]))
                        {
                            std::cerr << "FAIL: NaN mismatch at i=" << i << "\n";
                            return 1;
                        }
                    }
                    else if (f64_bits(ref) != f64_bits(out_base[i]) || f64_bits(ref) != f64_bits(out_opt[i]))
                    {
                        std::cerr << "FAIL: sqdist3 bit mismatch at i=" << i
                                  << " ref=" << ref << " base=" << out_base[i] << " opt=" << out_opt[i] << "\n";
                        return 1;
                    }
                    ++total_sqdist_checks;
                }
            }

            // 1b. filter_cell parity (exact hit count and exact hit slot order)
            std::vector<uint32_t> hits_cpp(n + 4, 0xDEADBEEFu);
            std::vector<uint32_t> hits_base(n + 4, 0xDEADBEEFu);
            std::vector<uint32_t> hits_opt(n + 4, 0xDEADBEEFu);

            std::size_t n_cpp = cpp_filter_cell_aos(ax, ay, az, r2, aos.data(), b_begin, b_end, hits_cpp.data());
            std::size_t n_base = compactnsearch_rattle_filter_cell_base(
                ax, ay, az, r2, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
                b_begin, b_end, hits_base.data(), hits_base.size());
            std::size_t n_opt = compactnsearch_rattle_filter_cell_opt(
                ax, ay, az, r2, cx.data(), cx.size(), cy.data(), cy.size(), cz.data(), cz.size(),
                b_begin, b_end, hits_opt.data(), hits_opt.size());

            if (n_cpp != n_base || n_cpp != n_opt)
            {
                std::cerr << "FAIL: filter count mismatch off=" << off << " n=" << n
                          << " cpp=" << n_cpp << " base=" << n_base << " opt=" << n_opt << "\n";
                return 1;
            }
            for (std::size_t h = 0; h < n_cpp; ++h)
            {
                if (hits_cpp[h] != hits_base[h] || hits_cpp[h] != hits_opt[h])
                {
                    std::cerr << "FAIL: filter slot mismatch off=" << off << " n=" << n
                              << " h=" << h << " cpp=" << hits_cpp[h]
                              << " base=" << hits_base[h] << " opt=" << hits_opt[h] << "\n";
                    return 1;
                }
            }
            ++total_filter_checks;
        }
    }

    // 2. End-to-end deterministic CompactNSearch oracle digest (Enright sphere N=20, 2 point sets)
    std::size_t const N = 20;
    double const r_omega = 0.15;
    double const r_omega2 = r_omega * r_omega;
    double const radius = 2.0 * (2.0 * r_omega / static_cast<double>(N - 1));
    std::vector<std::array<double, 3>> pts;
    for (unsigned int i = 0; i < N; ++i)
        for (unsigned int j = 0; j < N; ++j)
            for (unsigned int k = 0; k < N; ++k)
            {
                std::array<double, 3> x = {{
                    r_omega * (2.0 * static_cast<double>(i) / static_cast<double>(N - 1) - 1.0),
                    r_omega * (2.0 * static_cast<double>(j) / static_cast<double>(N - 1) - 1.0),
                    r_omega * (2.0 * static_cast<double>(k) / static_cast<double>(N - 1) - 1.0)
                }};
                if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < r_omega2)
                {
                    x[0] += 0.35; x[1] += 0.35; x[2] += 0.35;
                    pts.push_back(x);
                }
            }

    CompactNSearch::NeighborhoodSearch nsearch(radius, true);
    nsearch.add_point_set(pts.front().data(), pts.size(), true, true);
    nsearch.find_neighbors();

    // Independent brute-force exact-order binary64 check (strict < r2)
    double const r2 = radius * radius;
    auto const& ps0 = nsearch.point_set(0);
    for (std::size_t i = 0; i < pts.size(); ++i)
    {
        std::vector<unsigned int> ref_nb;
        for (std::size_t j = 0; j < pts.size(); ++j)
        {
            if (i == j) continue;
            if (cpp_sqdist3(pts[i][0], pts[i][1], pts[i][2], pts[j][0], pts[j][1], pts[j][2]) < r2)
                ref_nb.push_back(static_cast<unsigned int>(j));
        }
        auto got_nb = ps0.neighbor_list(0, static_cast<unsigned int>(i));
        std::sort(got_nb.begin(), got_nb.end());
        if (got_nb != ref_nb)
        {
            std::cerr << "FAIL: brute-force mismatch at point " << i << "\n";
            return 1;
        }
    }

    uint64_t digest = hash_neighbors(nsearch);
    std::cout << "PASS test_rattle_ffi: sqdist_checks=" << total_sqdist_checks
              << " filter_cases=" << total_filter_checks
              << " points=" << pts.size()
              << " oracle_fnv64=0x" << std::hex << digest << std::dec << "\n";
    return 0;
}
