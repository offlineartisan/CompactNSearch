#include <CompactNSearch>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace CompactNSearch;

namespace
{
// Exact non-FMA scalar squared distance matching NeighborhoodSearch::query().
Real exact_sqdist3(Real const* a, Real const* b)
{
	Real tmp = a[0] - b[0];
	Real l2 = tmp * tmp;
	tmp = a[1] - b[1];
	l2 += tmp * tmp;
	tmp = a[2] - b[2];
	l2 += tmp * tmp;
	return l2;
}

bool check_against_bruteforce(
	char const* label,
	NeighborhoodSearch const& nsearch,
	std::vector<std::vector<std::array<Real, 3>>> const& sets,
	Real radius)
{
	Real const r2 = radius * radius;
	unsigned int const n_sets = static_cast<unsigned int>(sets.size());

	for (unsigned int si = 0; si < n_sets; ++si)
	{
		PointSet const& psi = nsearch.point_set(si);
		if (psi.n_points() != sets[si].size())
		{
			std::cerr << "FAIL [" << label << "]: point count mismatch in set " << si << "\n";
			return false;
		}
		for (unsigned int sj = 0; sj < n_sets; ++sj)
		{
			bool const act = nsearch.is_active(si, sj);
			for (unsigned int i = 0; i < psi.n_points(); ++i)
			{
				std::vector<unsigned int> expected;
				if (act)
				{
					for (unsigned int j = 0; j < sets[sj].size(); ++j)
					{
						if (si == sj && i == j)
							continue;
						if (exact_sqdist3(sets[si][i].data(), sets[sj][j].data()) < r2)
							expected.push_back(j);
					}
				}
				std::vector<unsigned int> got = psi.neighbor_list(sj, i);
				std::sort(got.begin(), got.end());
				if (got != expected)
				{
					std::cerr << "FAIL [" << label << "]: neighbor mismatch set ("
					          << si << "," << sj << ") point " << i
					          << " got=" << got.size() << " expected=" << expected.size() << "\n";
					return false;
				}
			}
		}
	}
	return true;
}

void serialize_neighbors(NeighborhoodSearch const& nsearch, std::vector<uint32_t>& out)
{
	unsigned int const n_sets = static_cast<unsigned int>(nsearch.n_point_sets());
	out.push_back(n_sets);
	for (unsigned int si = 0; si < n_sets; ++si)
	{
		PointSet const& psi = nsearch.point_set(si);
		unsigned int const np = static_cast<unsigned int>(psi.n_points());
		out.push_back(np);
		for (unsigned int sj = 0; sj < n_sets; ++sj)
		{
			for (unsigned int i = 0; i < np; ++i)
			{
				auto const& nb = psi.neighbor_list(sj, i);
				out.push_back(static_cast<uint32_t>(nb.size()));
				for (unsigned int id : nb)
					out.push_back(id);
			}
		}
	}
}

bool test_empty_and_small_counts(std::vector<uint32_t>& dump)
{
	// Empty point set
	{
		NeighborhoodSearch ns(static_cast<Real>(0.1), true);
		std::vector<std::array<Real, 3>> empty;
		ns.add_point_set(nullptr, 0, true, true);
		ns.find_neighbors();
		if (ns.point_set(0).n_points() != 0)
		{
			std::cerr << "FAIL [empty]: expected 0 points\n";
			return false;
		}
		serialize_neighbors(ns, dump);
	}

	// Cell sizes covering every remainder mod 4 and mod 8 (1..17) packed into one cell
	// and across adjacent cells, plus coincident points.
	std::mt19937_64 rng(0x5A17C0DEULL);
	std::uniform_real_distribution<double> u01(0.0, 0.25);
	Real const radius = static_cast<Real>(0.1);
	std::vector<std::size_t> const counts = {1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17, 33};

	for (std::size_t n : counts)
	{
		std::vector<std::array<Real, 3>> pts(n);
		for (std::size_t i = 0; i < n; ++i)
		{
			pts[i] = {{
				static_cast<Real>(u01(rng)),
				static_cast<Real>(u01(rng)),
				static_cast<Real>(u01(rng))
			}};
		}
		// Force a coincident duplicate when n >= 2
		if (n >= 2)
			pts[n - 1] = pts[0];

		NeighborhoodSearch ns(radius, true);
		ns.add_point_set(pts.front().data(), pts.size(), true, true);
		ns.find_neighbors();

		std::vector<std::vector<std::array<Real, 3>>> sets = {pts};
		if (!check_against_bruteforce("small_counts", ns, sets, radius))
			return false;
		serialize_neighbors(ns, dump);
	}
	return true;
}

bool test_boundary_radii_and_negatives(std::vector<uint32_t>& dump)
{
	Real const radius = static_cast<Real>(0.5);
	Real const inside = std::nextafter(radius, static_cast<Real>(0.0));
	Real const outside = std::nextafter(radius, static_cast<Real>(10.0));

	// Center at negative coordinates to exercise negative HashKey cell indices.
	std::array<Real, 3> const c = {{
		static_cast<Real>(-1.25),
		static_cast<Real>(-0.75),
		static_cast<Real>(-2.5)
	}};

	std::vector<std::array<Real, 3>> pts = {
		c,
		{{c[0] + radius,  c[1],          c[2]}},          // exact l2 == r2 (excluded)
		{{c[0] + inside,  c[1],          c[2]}},          // just inside (included)
		{{c[0] + outside, c[1],          c[2]}},          // just outside (excluded)
		{{c[0],           c[1] - radius, c[2]}},          // exact -y boundary (excluded)
		{{c[0],           c[1] - inside, c[2]}},          // just inside -y (included)
		{{c[0],           c[1],          c[2] + inside}}, // just inside +z (included)
		{{c[0],           c[1],          c[2] + radius}}, // exact +z boundary (excluded)
		{{c[0] + static_cast<Real>(0.3), c[1] + static_cast<Real>(0.4), c[2]}}, // 0.3^2 + 0.4^2 == 0.25 == r2
		{{c[0] - static_cast<Real>(0.2), c[1] + static_cast<Real>(0.2), c[2] - static_cast<Real>(0.2)}},
		{{c[0] + static_cast<Real>(2.0), c[1] - static_cast<Real>(2.0), c[2] + static_cast<Real>(2.0)}}, // isolated cell
	};

	NeighborhoodSearch ns(radius, true);
	ns.add_point_set(pts.front().data(), pts.size(), true, true);
	ns.find_neighbors();

	std::vector<std::vector<std::array<Real, 3>>> sets = {pts};
	if (!check_against_bruteforce("boundary_radii", ns, sets, radius))
		return false;

	// Verify single-point queries match full query
	for (unsigned int i = 0; i < pts.size(); ++i)
	{
		std::vector<std::vector<unsigned int>> single_nb;
		ns.find_neighbors(0, i, single_nb);
		auto got_full = ns.point_set(0).neighbor_list(0, i);
		auto got_single = single_nb[0];
		std::sort(got_full.begin(), got_full.end());
		std::sort(got_single.begin(), got_single.end());
		if (got_full != got_single)
		{
			std::cerr << "FAIL [boundary_single_query]: mismatch at point " << i << "\n";
			return false;
		}
	}

	serialize_neighbors(ns, dump);
	return true;
}

bool test_multi_point_sets_activation_resize_zsort(std::vector<uint32_t>& dump)
{
	std::mt19937_64 rng(0xBADC0FFEE1234ULL);
	std::uniform_real_distribution<double> u(-0.4, 0.4);
	Real const radius = static_cast<Real>(0.15);

	auto make_pts = [&](std::size_t n) {
		std::vector<std::array<Real, 3>> v(n);
		for (auto& p : v)
			p = {{static_cast<Real>(u(rng)), static_cast<Real>(u(rng)), static_cast<Real>(u(rng))}};
		return v;
	};

	auto s0 = make_pts(173);
	auto s1 = make_pts(97);
	auto s2 = make_pts(41);

	NeighborhoodSearch ns(radius, true);
	ns.add_point_set(s0.front().data(), s0.size(), true, true, true);
	ns.add_point_set(s1.front().data(), s1.size(), false, false, true); // static, found only
	ns.add_point_set(s2.front().data(), s2.size(), true, true, false);  // searches only

	// Asymmetric activation: disable (0, 2), enable (2, 0) and (2, 1)
	ns.set_active(0u, 2u, false);
	ns.set_active(2u, 0u, true);
	ns.set_active(2u, 1u, true);
	ns.find_neighbors();

	if (!check_against_bruteforce("multi_set_initial", ns, {s0, s1, s2}, radius))
		return false;
	serialize_neighbors(ns, dump);

	// z_sort and re-query
	ns.z_sort();
	ns.point_set(0).sort_field(s0.data());
	ns.point_set(1).sort_field(s1.data());
	ns.point_set(2).sort_field(s2.data());
	ns.find_neighbors();
	if (!check_against_bruteforce("multi_set_zsort", ns, {s0, s1, s2}, radius))
		return false;
	serialize_neighbors(ns, dump);

	// Shrink set 0 (exercises erase_empty_entries & padding after shrink)
	s0.resize(63);
	ns.resize_point_set(0, s0.front().data(), s0.size());
	ns.find_neighbors();
	if (!check_against_bruteforce("multi_set_shrink", ns, {s0, s1, s2}, radius))
		return false;
	serialize_neighbors(ns, dump);

	// Grow set 2
	auto extra = make_pts(55);
	s2.insert(s2.end(), extra.begin(), extra.end());
	ns.resize_point_set(2, s2.front().data(), s2.size());
	ns.find_neighbors();
	if (!check_against_bruteforce("multi_set_grow", ns, {s0, s1, s2}, radius))
		return false;
	serialize_neighbors(ns, dump);

	return true;
}

std::array<Real, 3> enright_velocity(std::array<Real, 3> const& x)
{
	Real const pi = static_cast<Real>(3.14159265358979323846);
	Real sx = std::sin(pi * x[0]);
	Real sy = std::sin(pi * x[1]);
	Real sz = std::sin(pi * x[2]);
	sx *= sx;
	sy *= sy;
	sz *= sz;
	Real s2x = std::sin(static_cast<Real>(2.0) * pi * x[0]);
	Real s2y = std::sin(static_cast<Real>(2.0) * pi * x[1]);
	Real s2z = std::sin(static_cast<Real>(2.0) * pi * x[2]);
	return {{
		static_cast<Real>(2.0) * sx * s2y * s2z,
		-s2x * sy * s2z,
		-s2x * s2y * sz
	}};
}

bool test_enright_advection(std::vector<uint32_t>& dump)
{
	std::size_t const N = 15;
	Real const r_omega = static_cast<Real>(0.15);
	Real const r_omega2 = r_omega * r_omega;
	Real const radius = static_cast<Real>(2.0) * (static_cast<Real>(2.0) * r_omega / static_cast<Real>(N - 1));

	std::vector<std::array<Real, 3>> pts;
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

	NeighborhoodSearch ns(radius, true);
	ns.add_point_set(pts.front().data(), pts.size(), true, true);
	ns.add_point_set(pts.front().data(), pts.size(), true, true);
	ns.find_neighbors();

	for (int step = 0; step < 5; ++step)
	{
		for (auto& x : pts)
		{
			auto v = enright_velocity(x);
			x[0] += static_cast<Real>(0.005) * v[0];
			x[1] += static_cast<Real>(0.005) * v[1];
			x[2] += static_cast<Real>(0.005) * v[2];
		}
		ns.find_neighbors();
		if (!check_against_bruteforce("enright_step", ns, {pts, pts}, radius))
			return false;
		serialize_neighbors(ns, dump);
	}
	return true;
}
} // namespace

int main(int argc, char* argv[])
{
	std::string mode;
	std::string path;
	if (argc == 3)
	{
		mode = argv[1];
		path = argv[2];
	}
	else if (argc != 1)
	{
		std::cerr << "Usage: " << argv[0] << " [--dump <file> | --compare <file>]\n";
		return 2;
	}

	std::vector<uint32_t> dump;
	if (!test_empty_and_small_counts(dump)) return 1;
	if (!test_boundary_radii_and_negatives(dump)) return 1;
	if (!test_multi_point_sets_activation_resize_zsort(dump)) return 1;
	if (!test_enright_advection(dump)) return 1;

	if (mode == "--dump")
	{
		std::ofstream ofs(path, std::ios::binary);
		if (!ofs)
		{
			std::cerr << "FAIL: cannot open dump file " << path << "\n";
			return 1;
		}
		ofs.write(reinterpret_cast<char const*>(dump.data()),
		          static_cast<std::streamsize>(dump.size() * sizeof(uint32_t)));
		if (!ofs)
		{
			std::cerr << "FAIL: error writing dump file " << path << "\n";
			return 1;
		}
	}
	else if (mode == "--compare")
	{
		std::ifstream ifs(path, std::ios::binary | std::ios::ate);
		if (!ifs)
		{
			std::cerr << "FAIL: cannot open reference file " << path << "\n";
			return 1;
		}
		std::streamsize sz = ifs.tellg();
		ifs.seekg(0, std::ios::beg);
		std::vector<uint32_t> ref(static_cast<std::size_t>(sz) / sizeof(uint32_t));
		if (static_cast<std::size_t>(sz) != ref.size() * sizeof(uint32_t) ||
		    !ifs.read(reinterpret_cast<char*>(ref.data()), sz))
		{
			std::cerr << "FAIL: error reading reference file " << path << "\n";
			return 1;
		}
		if (ref.size() != dump.size())
		{
			std::cerr << "FAIL: dump size mismatch got=" << dump.size()
			          << " ref=" << ref.size() << "\n";
			return 1;
		}
		for (std::size_t i = 0; i < dump.size(); ++i)
		{
			if (dump[i] != ref[i])
			{
				std::cerr << "FAIL: exact neighbor list diff at word " << i
				          << " got=" << dump[i] << " ref=" << ref[i] << "\n";
				return 1;
			}
		}
	}

	std::cout << "PASS test_parity (Real=" << (sizeof(Real) == 8 ? "double" : "float")
	          << ", words=" << dump.size() << ")\n";
	return 0;
}
