// Exact odd-multiplicity screen for 1 + (2j+1) * 2^m.
// The two output bitmaps are indexed by j, low bit first.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Bits = std::vector<uint64_t>;
using Wide = unsigned __int128;

static uint64_t half(uint64_t v, uint64_t modulus) {
    return (v + (v & 1) * modulus) >> 1;
}

// Solve j = (-2^(-m)-1)/2 mod p^2. The two base-p digits
// let the square step use ordinary 64-bit division even for p near 2^27.
static uint64_t lifted_root(uint64_t p, uint32_t m) {
    const uint64_t modulus = p * p;
    uint64_t value = 1;
    for (uint32_t bit = 1U << (31 - __builtin_clz(m)); bit; bit >>= 1) {
        const uint64_t hi = value / p;
        const uint64_t lo = value - hi * p;
        const uint64_t square = lo * lo;
        const uint64_t carry = square / p;
        value = ((carry + 2 * lo * hi) % p) * p + (square - carry * p);
        if (bit & m) value = half(value, modulus);
    }
    return half(modulus - 1 - value, modulus);
}

static Wide square_mod(Wide value, Wide modulus) {
    if (modulus <= UINT64_MAX) return (value * value) % modulus;
    Wide result = 0;
    for (Wide multiplier = value; multiplier; multiplier >>= 1) {
        if (multiplier & 1) {
            result += value;
            if (result >= modulus) result -= modulus;
        }
        value += value;
        if (value >= modulus) value -= modulus;
    }
    return result;
}

static Wide direct_root(Wide modulus, uint32_t m) {
    Wide value = 1;
    for (uint32_t bit = 1U << (31 - __builtin_clz(m)); bit; bit >>= 1) {
        value = square_mod(value, modulus);
        if (bit & m) value = (value + (value & 1) * modulus) >> 1;
    }
    value = modulus - 1 - value;
    return (value + (value & 1) * modulus) >> 1;
}

struct QuadraticTest {
    uint32_t p;
    std::vector<int> character;
    std::vector<int> candidate;

    QuadraticTest(uint32_t p, uint32_t m)
        : p(p), character(p, -1), candidate(p) {
        character[0] = 0;
        for (uint32_t x = 1; x < p; ++x) character[x * x % p] = 1;
        uint32_t power = 1;
        for (uint32_t i = 0; i < m % (p - 1); ++i) power = power * 2 % p;
        for (uint32_t j = 0; j < p; ++j)
            candidate[j] = character[(1 + power * (2 * j + 1)) % p];
    }

    bool nonsquare(uint32_t j, uint32_t q) const {
        return candidate[j % p] * character[q % p] == -1;
    }
};

static bool test(const Bits &row, uint32_t index) {
    return row[index / 64] & (uint64_t(1) << (index % 64));
}

static void clear(Bits &row, uint32_t index) {
    row[index / 64] &= ~(uint64_t(1) << (index % 64));
}

static void report(const Bits &row) {
    uint32_t total = 0;
    for (auto word : row) total += __builtin_popcountll(word);
    std::cerr << total << " ";
}

int main(int argc, char **argv) {
    if (argc != 4) return 1;
    const uint32_t m = std::stoul(argv[1]);
    const uint32_t width = std::stoul(argv[2]);
    const uint32_t bound = std::stoul(argv[3]);
    if (width < 6 || width > 27 || m < width + 4 || bound < 5 || bound > (1U << 27))
        throw std::runtime_error("invalid arguments");
    const uint32_t count = 1U << width;
    Bits possible(count / 64, ~uint64_t(0)), rough = possible;
    Bits prime(bound / 128 + 1, ~uint64_t(0));
    std::vector<QuadraticTest> checks;
    for (uint64_t p = 3; p <= bound; p += 2) {
        if (!test(prime, p / 2)) continue;
        for (uint64_t step = p * p; step <= bound; step += 2 * p)
            clear(prime, step / 2);
        if (p <= 313) checks.emplace_back(p, m);
    }

    uint32_t primes = 0, witnesses_missing = 0, cross_checks = 0;
    uint32_t higher_odd_removed = 0;
    std::vector<std::pair<Wide, Wide>> higher;
    for (uint64_t q = 3; q <= bound; q += 2) {
        if (!test(prime, q / 2)) continue;
        if (m < 32 && q >= (uint64_t(1) << m) + 1) break;
        ++primes;
        const uint64_t square = q * q;
        const uint64_t lift = lifted_root(q, m);
        if (q <= 65536 || primes % 512 == 0) {
            if (direct_root(square, m) != lift) throw std::runtime_error("lift failed");
            ++cross_checks;
        }
        higher.clear();
        if (lift < count) {
            Wide modulus = square;
            Wide root = lift;
            while (root < count) {
                if (modulus >= (Wide(1) << 99)) throw std::runtime_error("lift limit");
                modulus *= q;
                root = direct_root(modulus, m);
                higher.emplace_back(modulus, root);
            }
        }
        for (uint32_t j = lift % q; j < count; j += q) {
            clear(rough, j);
            if (!test(possible, j)) continue;
            unsigned exponent = 1;
            if (j % square == lift) {
                ++exponent;
                for (const auto &[modulus, root] : higher) {
                    if (j % modulus != root) break;
                    ++exponent;
                }
            }
            if (exponent % 2 == 0) continue;
            bool excluded = q % 8 != 1 || exponent % 4 != 1;
            if (!excluded) {
                for (const auto &check : checks) {
                    if (check.nonsquare(j, q)) {
                        excluded = true;
                        break;
                    }
                }
            }
            if (excluded) {
                clear(possible, j);
                if (exponent > 1) ++higher_odd_removed;
            } else {
                ++witnesses_missing;
            }
        }
        if (q == 65521) {
            report(possible);
            report(rough);
        }
    }
    std::cerr << primes << " " << cross_checks << " "
              << witnesses_missing << " " << higher_odd_removed << "\n";
    for (const auto &row : {&possible, &rough})
        std::cout.write(reinterpret_cast<const char *>(row->data()), row->size() * 8);
    return !std::cout;
}
