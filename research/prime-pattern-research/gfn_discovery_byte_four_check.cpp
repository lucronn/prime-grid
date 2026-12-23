// Direct interpolation check for four forward transform rows occupying
// all four odd residue classes modulo 8. Input: q rho cap on each line.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error "Enable checks"
#endif

namespace {
using Word = std::uint32_t;
using Wide = std::uint64_t;
using Rows = std::array<Word, 4>;
using Matrix = std::array<Rows, 4>;
constexpr Word radix = 256;
constexpr Word last_shift = radix*radix*radix;

Word power(Word x, Word n, Word q) {
    Word y = 1;
    while (n) {
        if (n & 1) y = Wide(y)*x % q;
        x = Wide(x)*x % q;
        n >>= 1;
    }
    return y;
}

void validate(Word q, Word rho, Word cap) {
    if (q < 17 || q > 2147483647 || q % 16 != 1 || rho >= q || cap > q/2)
        throw std::invalid_argument("Expected q, rho and a centered cap");
    for (Word d = 3; d*d <= q; d += 2)
        if (q % d == 0) throw std::invalid_argument("Expected a prime field");
    if (power(rho, 8, q) != q-1) throw std::invalid_argument("Expected a sixteenth root");
}

bool small(Word x, Word q, Word cap) {
    for (int j = 0; j < 4; ++j) {
        if (x > cap && x < q-cap) return false;
        x = Wide(x)*radix % q;
    }
    return true;
}

std::vector<Word> alphabet(Word q, Word cap) {
    // If the first three centered shifts wrap by a,b,c multiples of q
    // then |B^3 x - q (B^2 a + B b + c)| <= cap. Every wrap has
    // magnitude at most (B+1) cap / q. Generate nonnegative x first.
    using Signed = std::int64_t;
    const Signed m = Signed(radix+1)*cap/q;
    const Signed scale = last_shift;
    std::vector<Word> values{0};
    auto add = [&](Word x) {
        if (small(x, q, cap)) {
            values.push_back(x);
            values.push_back(q-x);
        }
    };
    if (cap <= 65536) {
        for (Word x = 1; x <= cap; ++x) add(x);
    } else {
        for (Signed a = 0; a <= m; ++a) {
            for (Signed b = -m; b <= m; ++b) {
                for (Signed c = -m; c <= m; ++c) {
                    const Signed target = ((a*radix+b)*radix+c)*q;
                    if (target+cap < scale) continue;
                    const Signed lo = std::max<Signed>(1, (target-cap+scale-1)/scale);
                    const Signed hi = std::min<Signed>(cap, (target+cap)/scale);
                    for (Signed x = lo; x <= hi; ++x) add(x);
                }
            }
        }
    }
    std::sort(values.begin(), values.end());
    assert(std::adjacent_find(values.begin(), values.end()) == values.end());
    return values;
}

// Given the four values z_0..z_3, solve independently for each z_j with
// 4<=j<=7. The four equations per column range over the chosen exponents.
Matrix interpolate(const Rows& exponents, Word q, Word rho) {
    std::array<std::array<Word, 8>, 4> system{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 8; ++j)
            system[i][j] = power(rho, j*exponents[i], q);
    for (int j = 0; j < 4; ++j) {
        assert(system[j][j] != 0); // Distinct Vandermonde points.
        const Word inverse = power(system[j][j], q-2, q);
        for (Word& x : system[j]) x = Wide(x)*inverse % q;
        for (int i = 0; i < 4; ++i) {
            if (i == j) continue;
            const Word factor = q-system[i][j];
            for (int k = 0; k < 8; ++k)
                system[i][k] = (system[i][k]+Wide(factor)*system[j][k]) % q;
        }
    }
    Matrix result{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            result[i][j] = system[j][4+i];
    assert(result[0][0] == 1 || result[0][0] == q-1);
    return result;
}

struct Pair {
    Word sum;
    std::uint16_t first, third;
};

Wide count(const Rows& exponents, Word q, Word rho, Word cap,
           const std::vector<Word>& values) {
    const Matrix extension = interpolate(exponents, q, rho);
    const Rows& c = extension[0];
    const size_t n = values.size();
    if (n > std::numeric_limits<std::uint16_t>::max())
        throw std::overflow_error("Alphabet too large for a compact pair index");

    // c[0] is a sign. Group the highly repeated differences z_4-c[0]z_0.
    std::unordered_map<Word, std::vector<Word>> groups;
    for (Word z0 : values) {
        const Word offset = q-Wide(c[0])*z0%q;
        for (Word z4 : values)
            groups[(z4+offset)%q].push_back(z0);
    }

    // Index all possible c[1]z_1+c[3]z_3 by their top bits, with exact
    // comparison inside each bucket. Keep multiplicities for genuine ties.
    std::vector<Pair> pairs;
    pairs.reserve(n*n);
    for (size_t i = 0; i < n; ++i) {
        const Wide first = Wide(c[1])*values[i];
        for (size_t j = 0; j < n; ++j) {
            const Word key = (first+Wide(c[3])*values[j])%q;
            pairs.push_back({key, std::uint16_t(i), std::uint16_t(j)});
        }
    }
    std::sort(pairs.begin(), pairs.end(), [](const Pair& x, const Pair& y) {
        return x.sum < y.sum;
    });
    const int shift = q > 65536 ? 12 : 0;
    std::vector<Word> begin(((q-1)>>shift)+2);
    for (const Pair& pair : pairs) ++begin[(pair.sum>>shift)+1];
    for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i-1];

    Wide total = 0;
    for (Word z2 : values) {
        const Word offset = q-Wide(c[2])*z2%q;
        for (const auto& entry : groups) {
            const Word key = (entry.first+offset)%q;
            const Word bucket = key>>shift;
            for (Word k = begin[bucket]; k < begin[bucket+1]; ++k) {
                const Pair& p = pairs[k];
                if (p.sum != key) continue;
                const Word z1 = values[p.first], z3 = values[p.third];
                for (Word z0 : entry.second) {
                    int j = 1;
                    for (; j < 4; ++j) {
                        const Rows& row = extension[j];
                        const Wide z = Wide(row[0])*z0 + Wide(row[1])*z1
                                     + Wide(row[2])*z2 + Wide(row[3])*z3;
                        if (!small(z%q, q, cap)) break;
                    }
                    total += j == 4;
                }
            }
        }
    }
    assert(total > 0);
    return total-1;
}

Rows exponents(int mask) {
    Rows result{};
    for (int i = 0; i < 4; ++i) result[i] = 2*i+1+8*((mask>>i)&1);
    std::sort(result.begin(), result.end());
    return result;
}

Rows canonical(const Rows& rows) {
    // Multiplication by an odd unit permutes columns up to signs.
    Rows best = rows;
    for (Word u = 3; u < 16; u += 2) {
        Rows image{};
        for (int i = 0; i < 4; ++i) image[i] = rows[i]*u%16;
        std::sort(image.begin(), image.end());
        best = std::min(best, image);
    }
    return best;
}

void census(Word q, Word rho, Word cap) {
    validate(q, rho, cap);
    const auto values = alphabet(q, cap);
    std::map<Rows, Wide> counts;
    for (int mask = 0; mask < 16; ++mask) {
        const Rows rows = exponents(mask), key = canonical(rows);
        if (!counts.count(key)) counts[key] = count(key, q, rho, cap, values);
        std::cout << q;
        for (Word a : rows) std::cout << ' ' << a;
        std::cout << ' ' << counts[key] << '\n';
    }
    assert(counts.size() == 3);
}

void self_test() {
    constexpr Word q = 17, rho = 3;
    validate(q, rho, 0);
    int checked = 0, positive = 0;
    for (int mask = 0; mask < 16; ++mask) {
        const Rows rows = exponents(mask);
        std::array<Rows, 8> table{};
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 4; ++i)
                table[j][i] = power(rho, rows[i]*j, q);
        std::array<Wide, q/2+1> histogram{};
        // Direct enumeration of all four weights without interpolation.
        for (Word packed = 1; packed < q*q*q*q; ++packed) {
            Word rest = packed;
            Rows weights{};
            for (Word& x : weights) {
                x = rest%q;
                rest /= q;
            }
            Word peak = 0;
            for (const Rows& column : table) {
                Word z = 0;
                for (int i = 0; i < 4; ++i) z += weights[i]*column[i];
                z %= q;
                for (int k = 0; k < 4; ++k) {
                    peak = std::max(peak, std::min(z, q-z));
                    z = z*radix%q;
                }
            }
            ++histogram[peak];
        }
        Wide expected = 0;
        for (Word cap = 0; cap <= q/2; ++cap) {
            expected += histogram[cap];
            assert(count(canonical(rows), q, rho, cap, alphabet(q, cap)) == expected);
            ++checked;
            positive += expected > 0;
        }
    }
    assert(positive > 0 && positive < checked);
    std::cout << "Four-row checks " << checked << " positive " << positive << '\n';
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        self_test();
    } else if (argc == 1) {
        Word q, rho, cap;
        while (std::cin >> q) {
            if (!(std::cin >> rho >> cap)) throw std::invalid_argument("Expected q rho cap");
            census(q, rho, cap);
        }
        if (!std::cin.eof()) throw std::invalid_argument("Malformed input");
    } else {
        std::cerr << "Usage: four [--self-test], otherwise read q rho cap on stdin\n";
        return 2;
    }
}
