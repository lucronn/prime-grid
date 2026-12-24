// Certify that every admissible triple of forms lifts from the field to Q.
// Build with clang++ -O3 -std=c++17. Keep the arithmetic assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error The lift certificate requires assertions
#endif

namespace {
using I = std::int64_t;
using Row = std::array<I, 5>;
using Matrix = std::array<Row, 5>;
using Triple = std::array<Row, 3>;

constexpr Row sources{2070, 2067, 2049, 2015, 2010};
constexpr std::array<I, 6> destinations{2105, 2102, 2097, 2090, 2084, 2081};
constexpr I limit = 2235;

void enumerate(std::vector<Row>& rows, Row row, int pos, I room, I divisor) {
    if (pos == 5) {
        if (divisor == 1) rows.push_back(row);
        return;
    }
    const I radius = sources[pos] << 18;
    const I max_value = room / radius;
    for (I x = divisor ? -max_value : 0; x <= max_value; ++x) {
        row[pos] = x;
        enumerate(rows, row, pos+1, room-std::abs(x)*radius, std::gcd(divisor, x));
    }
}

I minor3(const Triple& basis, int i, int j, int k) {
    const auto& [a, b, c] = basis;
    return a[i]*(b[j]*c[k]-b[k]*c[j]) + a[j]*(b[k]*c[i]-b[i]*c[k])
           + a[k]*(b[i]*c[j]-b[j]*c[i]);
}

// The rows of the skew cofactor matrix span the two-dimensional nullspace.
bool full_rank(const Triple& basis, Matrix& minors) {
    for (int i = 0; i < 5; ++i) {
        if (!basis[0][i] && !basis[1][i] && !basis[2][i]) return false;
    }
    bool independent = false;
    for (int r = 0; r < 5; ++r) {
        for (int s = r+1; s < 5; ++s) {
            std::array<int, 3> keep{};
            int count = 0;
            for (int i = 0; i < 5; ++i) {
                if (i != r && i != s) keep[count++] = i;
            }
            const I det = minor3(basis, keep[0], keep[1], keep[2]);
            if (!det) continue;
            assert(std::abs(det) <= 30);
            assert(det % 17 && det % 23 && det % 29);
            independent = true;
            minors[r][s] = (r+s)%2 ? det : -det;
            minors[s][r] = -minors[r][s];
        }
    }
    return independent;
}

// Remove the gcd, including any common factor introduced by the column scales.
bool primitive(Row& row) {
    I divisor = 0;
    for (I x : row) divisor = std::gcd(divisor, x);
    if (!divisor) return false;
    for (I x : row) {
        if (x == 0) continue;
        if (x < 0) divisor = -divisor;
        break;
    }
    for (I& x : row) x /= divisor;
    return true;
}

struct Test {
    I t;
    Matrix scales{};
    I combinations = 0;
    I worst = 0;

    explicit Test(I field) : t(field) {
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) {
                I factor = 1;
                for (int k = 0; k < 5; ++k) {
                    if (i != k && j != k) factor *= t-sources[k];
                }
                scales[i][j] = (i == j) ? 0 : factor;
            }
        }
    }

    void certify(const Triple& basis, Matrix normals) {
        const I q = (t << 19)+1;
        Row first{};
        auto accept = [&](Row& row) {
            if (!primitive(row)) return false;
            I height = 0;
            for (I x : row) height = std::max(height, std::abs(x));
            if (height*limit >= q) return false;
            for (const auto& form : basis) {
                I dot = 0;
                for (int k = 0; k < 5; ++k) dot += row[k]*form[k]*(t-sources[k]);
                assert(dot == 0);
            }
            worst = std::max(worst, height);
            if (first == Row{}) first = row;
            return first != row;
        };
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < 5; ++j) normals[i][j] *= scales[i][j];
            if (accept(normals[i])) return;
        }
        ++combinations;
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < i; ++j) {
                for (int sign : {-1, 1}) {
                    Row sum{};
                    for (int k = 0; k < 5; ++k) sum[k] = normals[i][k]+sign*normals[j][k];
                    if (accept(sum)) return;
                }
            }
        }
        assert(false && "No two independent small normals");
    }
};
} // namespace

int main() {
    std::vector<Row> rows;
    enumerate(rows, {}, 0, INT32_MAX, 0);
    assert(rows.size() == 225);
    std::vector<Test> tests;
    for (I t : destinations) tests.emplace_back(t);
    I count = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
        for (size_t j = 0; j < i; ++j) {
            for (size_t k = 0; k < j; ++k) {
                const Triple basis{rows[i], rows[j], rows[k]};
                Matrix minors{};
                if (!full_rank(basis, minors)) continue;
                ++count;
                for (Test& test : tests) test.certify(basis, minors);
            }
        }
    }
    assert(count == 1011740);
    std::cout << "Full-support independent triples " << count << '\n';
    for (const auto& test : tests) {
        std::cout << test.t << " combined " << test.combinations
                  << " largest accepted normal entry " << test.worst << '\n';
    }
}
