// Reduced controls for signed carries. Run with assertions enabled.
#include "grid_affine_word_carry.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <ctime>
#include <random>

#ifdef NDEBUG
#error Enable assertions for this check.
#endif

static int original(const Word* values, const Byte* parity, std::size_t n, Digit base,
                    std::size_t s, Digit multiplier, Digit* state) {
    auto width = [=](std::size_t i) { return base << (((0-i*s)&(n-1)) < s); };
    Wide carry = 0;
    int lifted = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Word residue = values[i];
        const Word bit = (i & 1) ? 0 : parity[i/2];
        const bool negative = (residue & 1) != bit;
        lifted += negative != (residue > prime/2);
        const Wide coefficient = negative ? Wide(residue)-prime : Wide(residue);
        carry = balance(coefficient*multiplier+carry, width(i), state[i]);
    }
    while (carry < -3 || carry > 3) {
        carry = -carry;
        for (std::size_t i = 0; carry && i < n; ++i)
            carry = balance(carry+state[i], width(i), state[i]);
    }
    state[0] -= Digit(carry);
    return lifted;
}

static void edges() {
    Word checked = 0;
    // |multiplier * coefficient| < 3*2^64 and |carry| < 2^63.
    const Wide limit = (Wide(7) << 63)-1;
    for (Digit base = 8; base <= 1048568; base += 2) {
        Word scale = shifted_digits::reciprocal(base);
        assert(scale == ((Wide(1) << 67)-1)/base);
        for (unsigned extra : {0u, 1u}) {
            const Digit width = base << extra;
            for (Wide q : {Wide(0), limit/width-1}) {
                for (int offset : {-1, 0, 1}) {
                    Wide x = q*width + width/2 + offset;
                    for (auto v : {x,-x}) {
                        Digit old_digit, new_digit;
                        Wide old_carry = balance(v, width, old_digit);
                        Wide new_carry = shifted_digits::reduce(v, base, extra, scale, new_digit);
                        assert(old_digit == new_digit && old_carry == new_carry);
                        ++checked;
                    }
                }
            }
        }
    }
    std::printf("Individual quotient and tie checks %llu\n", (unsigned long long)checked);
}

static void arrays(std::mt19937_64& random) {
    std::size_t checked = 0;
    for (unsigned n : {64u, 256u, 2048u}) {
        std::vector<Word> values(n);
        std::vector<Byte> parity(n/2);
        std::vector<Digit> x(n), y(n);
        for (Digit base : {8, 10, 12, 14, 16, 18, 56, 913408, 1048568}) {
            for (unsigned s = 0; s <= n/2; s += 32) {
                for (Digit multiplier : {1, 3}) {
                    for (Word& v : values) v = random()%prime;
                    for (Byte& bit : parity) bit = random()&1;
                    for (unsigned j = 0; j < n; j += 64) {
                        values[j] = 0;
                        values[j+1] = prime-1;
                        values[j+2] = prime/2;
                        values[j+3] = prime/2+1;
                        values[j+4] = 1;
                    }
                    int lifts = original(values.data(), parity.data(), n, base, s, multiplier, x.data());
                    int result = carry_shifted(values.data(), parity.data(), n, base, s, multiplier, y.data());
                    assert(lifts == result && x == y);
                    checked += n;
                }
            }
        }
    }
    std::printf("Chain digits including wrap %zu\n", checked);
}

static void persistent_ties() {
    // Inject a carry of ±1 at the end of strip zero. All three subsequent
    // strips must be recomputed completely because each digit is a half tie.
    constexpr unsigned n = 256;
    std::vector<Byte> parity(n/2, 0);
    std::vector<Digit> x(n), y(n);
    for (Digit b : {8, 913408}) {
        for (unsigned s : {0u, 32u, 128u}) {
            for (int sign : {-1, 1}) {
                std::vector<Word> values(n);
                for (unsigned i = n/4-1; i < n; ++i) {
                    const Word width = b << (((0-i*s)&(n-1)) < s);
                    const Word v = i == n/4-1 ? width : width/2;
                    values[i] = sign > 0 ? v : prime-v;
                }
                int old_lifts = original(values.data(), parity.data(), n, b, s, 1, x.data());
                int new_lifts = carry_shifted(values.data(), parity.data(), n, b, s, 1, y.data());
                assert(old_lifts == new_lifts && x == y && y[0] == -sign);
            }
        }
    }
}

static void benchmark(std::mt19937_64& random, unsigned s, Digit multiplier) {
    constexpr unsigned n = 1 << 18;
    constexpr Digit base = 913408;
    std::vector<Word> values(n);
    std::vector<Byte> parity(n/2);
    std::vector<Digit> x(n), y(n);
    std::vector<double> old_times, new_times;
    const auto measure = [&](auto fn, std::vector<Digit>& dst, std::vector<double>& times) {
        const std::clock_t start = std::clock();
        int result = fn(values.data(), parity.data(), n, base, s, multiplier, dst.data());
        times.push_back((std::clock()-start)*(1.e9/CLOCKS_PER_SEC)/n);
        return result;
    };
    for (unsigned trial = 0; trial < 9; ++trial) {
        // Typical transform coefficients are much smaller than the modulus.
        for (Word& v : values) {
            Word sample = random()&((Word(1) << 50)-1);
            v = (sample&1) ? prime-sample : sample;
        }
        for (std::size_t i = 0; i < n; ++i) {
            const bool negative = values[i] > prime/2;
            if (i&1) values[i] = (values[i]&~Word(1)) | negative;
            else parity[i/2] = (values[i]&1)^negative;
        }
        int reference, test;
        if (trial&1) {
            reference = measure(original, x, old_times);
            test = measure(carry_shifted, y, new_times);
        } else {
            test = measure(carry_shifted, y, new_times);
            reference = measure(original, x, old_times);
        }
        assert(reference == test && x == y);
    }
    std::sort(old_times.begin(), old_times.end());
    std::sort(new_times.begin(), new_times.end());
    std::printf("Shift %u, multiplier %d, ns/digit old %.3f new %.3f ratio %.3f\n",
                s, multiplier, old_times[4], new_times[4], old_times[4]/new_times[4]);
}

int main() {
    std::mt19937_64 random(2310);
    edges();
    arrays(random);
    persistent_ties();
    for (unsigned s : {32u, 1u << 17})
        for (Digit multiplier : {1, 3})
            benchmark(random, s, multiplier);
}
