// All primitive positive kappa with a two-product Pell bridge destination
// and a different destination using at most three products, sum <= 2235.
// Use the rational lift for rows of length <= 3 in
// gfn_family_four_sign_pell24_output_bridge_triple.md. A three-word rational basis
// stays independent in the field since its nonzero minors are at most 30.
// The six rows use arbitrary field weights and signed 32-bit preparations
// safe throughout the centered box. No disjointness condition is imposed.
// Print one five-integer kappa per line for the separate four-product test.
#include "gfn_family_four_sign_pell24_output_bridge_common.h"

using namespace bridge;

int main() {
    const auto forms = words();
    const auto planes = positive_planes(forms);
    std::array<std::vector<Row>,5> lists;
    for (int i = 0; i < 5; ++i) lists[i] = normals(forms,i);
    std::array<Destination,6> targets;
    for (int i = 0; i < 6; ++i) targets[i].init(fields[i],lists);
    std::set<Row> survivors;
    Integer visits = 0, primitive_visits = 0;
    for (int f = 0; f < 6; ++f) for (const auto& plane : planes) {
        lattice(plane, fields[f], [&](const Row& kappa) {
            ++visits;
            if (divisor(kappa) != 1) return;
            ++primitive_visits;
            for (int j = 0; j < 6; ++j)
                if (f != j && targets[j].cheap(kappa, forms)) survivors.insert(kappa);
        });
    }
    assert(visits == 1'058'794 && primitive_visits == 709'074);
    assert(survivors.size() == 106);
    assert(survivors.count({175,138,280,450,130}));
    assert(survivors.count({175,276,280,450,130}));
    std::cerr << "Lattice occurrences, primitive occurrences, distinct survivors "
              << visits << ' ' << primitive_visits << ' ' << survivors.size() << '\n';
    constexpr std::array<int,6> projected{858,1,5,5,0,4};
    constexpr std::array<int,6> exact{110,0,0,2,0,1};
    for (int i = 0; i < 6; ++i) {
        assert(targets[i].projected == projected[i] && targets[i].exact == exact[i]);
        std::cerr << fields[i] << " projected, exact hits " << targets[i].projected
                  << ' ' << targets[i].exact << '\n';
    }
    // With all scales one, even the shortest row needs four products.
    for (auto& target : targets) assert(!target.cheap({1,1,1,1,1}, forms));
    for (const Row& row : survivors)
        std::cout << row[0] << ' ' << row[1] << ' ' << row[2] << ' ' << row[3] << ' ' << row[4] << '\n';
}
