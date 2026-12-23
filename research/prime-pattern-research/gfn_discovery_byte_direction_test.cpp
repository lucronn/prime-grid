// Independent small-field checks of the staged inverse projection enumerators.
// c++ -O3 -std=c++17 gfn_discovery_byte_direction_test.cpp -o /tmp/directions
#include "gfn_discovery_byte_four_directions.hpp"
#include "gfn_discovery_byte_other_directions.hpp"
#include <iostream>
#include <utility>

#ifdef NDEBUG
#error Enable assertions for the projection checks.
#endif

namespace {
using Row = std::array<int, 8>;
using Matrix = std::array<Row, 8>;
using Pair = std::pair<int, int>;
using Results = std::vector<Pair>;

// Expand the inverse butterfly directly into signed powers of a 16th root.
// The upper lane supplies slot j xor 2 to the lower lane's slot j.
Matrix staged(int q) {
    std::array<int, 16> powers{};
    powers[0] = 1;
    for (int seed = 2; seed < q; ++seed) {
        int root = 1;
        for (int i = 0; i < (q - 1) / 16; ++i) root = root * seed % q;
        for (int i = 1; i < 16; ++i) powers[i] = powers[i - 1] * root % q;
        if (powers[8] == q - 1) break;
    }
    assert(powers[8] == q - 1);
    Matrix rows{};
    for (int r = 0; r < 8; ++r) {
        for (int c = 0; c < 8; ++c) {
            int upper = c / 4;
            int slot = (r / 2) ^ (2 * upper);
            int word = c % 4;
            int exponent = (r % 2) * (upper ? 4 : -4);
            if (slot >= 2) exponent += 8 * upper - 2 + (word >= 2 ? 8 : 0);
            if (word / 2 != slot % 2) {
                exponent += word < 2 ? -1 - 2 * upper : 5 + 2 * upper;
                if (word % 2) exponent += 8;
            }
            rows[r][c] = powers[(exponent + 16) % 16];
        }
    }
    return rows;
}

int directions(int q, const Row& a, const Row& b) {
    int count = 0;
    for (int j = 0; j < 8; ++j) {
        int i = 0;
        while (i < j && (1LL * a[i] * b[j] - 1LL * a[j] * b[i]) % q) ++i;
        if (i == j) ++count;
    }
    return count;
}

// Tabulate the exact peak at every field element. No preimage or bin logic.
struct Field {
    int q;
    std::vector<int> peaks;

    explicit Field(int modulus) : q(modulus), peaks(q) {
        for (int x = 0; x < q; ++x) {
            int word = x;
            for (int j = 0; j < 4; ++j) {
                peaks[x] = std::max(peaks[x], std::min(word, q - word));
                word = 256 * word % q;
            }
        }
    }

    std::vector<int> pool(int cap) const {
        std::vector<int> result;
        for (int x = -(q / 2); x <= q / 2; ++x)
            if (peaks[(q + x) % q] <= cap) result.push_back(x);
        return result;
    }

    Results enumerate(const Row& a, const Row& b, int n, int cap) const {
        Results found;
        auto visit = [&](int x, int y) {
            assert(0 <= x && x < q && 0 <= y && y < q && (x || y));
            found.emplace_back(x, y);
        };
        if (n == 2) two_directions(q, cap, a, b, pool(cap), visit);
        else if (n == 4) four_directions(q, cap, a, b, pool(cap), visit);
        else {
            assert(n == 8);
            eight_directions(q, cap, a, b, pool(2 * cap), visit);
        }
        std::sort(found.begin(), found.end());
        assert(std::adjacent_find(found.begin(), found.end()) == found.end());
        return found;
    }

    Results exhaustive(const Row& a, const Row& b, int cap) const {
        Results expected;
        for (int lambda = 0; lambda < q; ++lambda) {
            for (int mu = 0; mu < q; ++mu) {
                if (!lambda && !mu) continue;
                int i = 0;
                while (i < 8 && peaks[(lambda * a[i] + mu * b[i]) % q] <= cap) ++i;
                if (i == 8) expected.emplace_back(lambda, mu);
            }
        }
        return expected;
    }
};

void check_staged(int q) {
    Field field(q);
    Matrix rows = staged(q);
    std::array<int, 9> counts{}, positive{};
    int matches = 0;
    for (int cap : {0, q / 6, q / 4, q / 4 + 1, q / 2}) {
        for (int i = 0; i < 8; ++i) for (int j = i + 1; j < 8; ++j) {
            int n = directions(q, rows[i], rows[j]);
            auto expected = field.exhaustive(rows[i], rows[j], cap);
            auto found = field.enumerate(rows[i], rows[j], n, cap);
            assert(found == expected);
            ++counts[n];
            positive[n] += !found.empty();
            matches += int(found.size());
        }
    }
    assert(counts[2] == 20 && counts[4] == 40 && counts[8] == 80);
    std::cout << "Staged " << q << " checks 140 positive by direction "
              << positive[2] << ' ' << positive[4] << ' ' << positive[8]
              << " matched pairs " << matches << '\n';
}

void check_parity() {
    // Here 256 is -1. Both one-sided and two-sided projections fit the
    // no-wrap fast path, with a mixed example hitting the cap exactly.
    constexpr int q = 257, cap = 5;
    Field field(q);
    Row a{1, 1, 1, 1, 1, 1, 1, 1};
    Row b{1, q - 1, 2, q - 2, 3, q - 3, 4, q - 4};
    assert(directions(q, a, b) == 8);
    auto found = field.enumerate(a, b, 8, cap);
    assert(found == field.exhaustive(a, b, cap));
    for (Pair witness : {Pair{1, 0}, Pair{0, 1}, Pair{1, 1}})
        assert(std::binary_search(found.begin(), found.end(), witness));
    std::cout << "Eight-direction parity matched pairs " << found.size() << '\n';
}

void check_bins() {
    // At q = 256^2+1 the four-shift pools are large enough to exercise
    // the actual bucket paths. The first two words are x=lambda+mu and
    // y=lambda+2mu. Thus the other words are 256y-255x and 4368y-4367x.
    constexpr int q = 65537;
    Field field(q);
    Row a{1, 1, 1, 1, q - 1, q - 1, q - 1, q - 1};
    Row b{1, 2, 257, 4369, q - 1, q - 2, q - 257, q - 4369};
    assert(directions(q, a, b) == 4);
    for (int bins : {6, 5, 4}) {
        int cap = (q - 1) / (2 * bins);
        auto anchors = field.pool(cap);
        assert(anchors.size() > 256 && 2 * bins * cap < q);
        assert(2 * (bins + 1) * cap >= q);
        Results expected;
        for (int x : anchors) for (int y : anchors) {
            if (!x && !y) continue;
            int third = (256 * y - 255 * x) % q;
            if (field.peaks[std::abs(third)] > cap) continue;
            int fourth = (4368 * y - 4367 * x) % q;
            if (field.peaks[std::abs(fourth)] > cap) continue;
            expected.emplace_back((2 * x - y + q) % q, (y - x + q) % q);
        }
        std::sort(expected.begin(), expected.end());
        auto found = field.enumerate(a, b, 4, cap);
        assert(found == expected);
        for (Pair witness : {Pair{1, 0}, Pair{0, 1}, Pair{1, 1}})
            assert(std::binary_search(found.begin(), found.end(), witness));
        std::cout << "Bins " << bins << " cap " << cap << " anchors " << anchors.size()
                  << " matched pairs " << found.size() << '\n';
    }
}
}  // namespace

int main() {
    for (int q : {17, 97, 257}) check_staged(q);
    check_parity();
    check_bins();
}
