// Test a second destination at the same pivot as an exceptional row.
// Input is output_rational.py --table. Output is six multipliers (pivot
// missing) and a mask certifying two fields with cost at most four.
// Prerequisite: output_exception.cpp finds zero X+X common pivots, so
// the second row must have a homogeneous rational representation.
#define PELL_RATIONAL_LIBRARY
#include "gfn_family_four_sign_pell24_output_rational.cpp"
#include "gfn_family_four_sign_pell24_output_demands.hpp"

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Search original(nullptr);
    const auto compact = adaptive(original.table);
    std::array<std::vector<Marked>,6> tests;
    for (int h = 0; h < 6; ++h) {
        tests[h].reserve(5);
        for (int f = 0; f < 5; ++f) tests[h].emplace_back(f,h,compact);
    }
    std::map<Vector,int> hits;
    I seen = 0, samples = 0, checks = 0;
    Results replay;
    rational::stream(std::cin,[&](int source, int h, const Vector& row, unsigned) {
        assert(row[h] == 0);
        bool sample = ++seen%5003 == 0;
        samples += sample;
        for (auto& test : tests[h]) {
            const int f = test.field.index;
            bool match = f == source;
            if (f != source) {
                ++test.tested;
                if (test.possible(row)) {
                    ++test.passed;
                    // Only tail multipliers are read. The pivot stays zero.
                    match = four(test.field,compact,row);
                    if (match) {
                        ++test.matched;
                        hits.emplace(row,(1 << source) | (1 << f));
                    }
                }
            }
            // Direct original cofactor equations with the slot order
            // reversed. Include every winning field and planted sources.
            if (sample || (f != source && match)) {
                ++checks;
                replay.clear();
                original.verify(row,1,test.direct,replay);
                assert(replay.all == (match ? (1 << f) : 0));
            }
        }
    });
    I tested = 0, passed = 0, matched = 0;
    for (const auto& group : tests) for (const auto& test : group) {
        tested += test.tested;
        passed += test.passed;
        matched += test.matched;
    }
    std::cerr << "Exceptional rows, other fields, pass marks, matched, distinct "
              << seen << ' ' << tested << ' ' << passed << ' ' << matched << ' ' << hits.size() << '\n';
    std::cerr << "Five-field samples, direct checks " << samples << ' ' << checks << '\n';
    for (const auto& [row,mask] : hits) {
        for (int x : row) std::cout << x << ' ';
        std::cout << mask << '\n';
    }
    assert(seen == 47947526 && tested == 4*seen);
    return std::cout ? 0 : 1;
}
