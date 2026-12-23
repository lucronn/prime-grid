// Independent byte-window replay. Build with C++17 and GMP (-lgmpxx -lgmp).
#include <array>
#include <cassert>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

#include <gmpxx.h>

#ifdef NDEBUG
#error This replay requires assertions
#endif

namespace {
constexpr unsigned limit = 1U << 22;
constexpr unsigned side_count = 8;
constexpr unsigned width = 3524;
constexpr unsigned n_bits = 332192810;
constexpr unsigned min_length = n_bits + 24 - 512 * 216697 - width;
constexpr std::array<unsigned, side_count> rows{28, 28, 27, 29, 31, 29, 29, 29};
using Counts = std::array<unsigned, side_count>;

struct Wheel {
    mpz_class value = 4;
    mpq_class density = 1;
    mpq_class collision = 1;
    unsigned last = 0;
    unsigned shift = 0;
};

std::vector<unsigned> primes() {
    std::vector<bool> prime(limit + 1, true);
    std::vector<unsigned> result;
    for (unsigned p = 2; p <= limit; ++p) {
        if (!prime[p]) continue;
        result.push_back(p);
        if (p <= limit / p)
            for (unsigned m = p*p; m <= limit; m += p)
                prime[m] = false;
    }
    return result;
}

// Return the largest power of p <= 6000, or p itself if p exceeds 6000.
unsigned power(unsigned p) {
    unsigned value = p;
    while (value <= 6000 / p) value *= p;
    return value;
}

Wheel build(unsigned side, const std::vector<unsigned>& ps, std::vector<uint8_t>& support) {
    Wheel wheel;
    for (unsigned index = 0; index < ps.size(); ++index) {
        if (index >= 10 && (index - 10) % side_count != side) continue;
        const unsigned p = ps[index];
        const mpz_class proposed = wheel.value * power(p) * (p <= 503 ? p : 1U);
        if (mpz_sizeinbase(proposed.get_mpz_t(), 2) > width) {
            wheel.shift = width - mpz_sizeinbase(wheel.value.get_mpz_t(), 2);
            wheel.value <<= wheel.shift;
            break;
        }
        wheel.value = proposed;
        wheel.density *= mpq_class(p, p - 1);
        wheel.last = p;
        support[p] |= 1U << side;
    }
    assert(mpz_sizeinbase(wheel.value.get_mpz_t(), 2) == width);
    assert(mpz_scan1(wheel.value.get_mpz_t(), 0) >= 15);
    // Primes outside the wheel that divide a difference of distinct offsets.
    unsigned product = 1;
    for (unsigned p : ps) {
        if (support[p] & (1U << side)) continue;
        if (p > (limit - 1) / product) break;
        product *= p;
        wheel.collision *= mpq_class(p, p - 1);
    }
    return wheel;
}

Counts offsets(const std::vector<unsigned>& ps, const std::vector<uint8_t>& support,
               std::array<uint64_t, side_count>& sums) {
    // All odd divisors of b are exactly the divisors of its odd part.
    // The sum is at most b(1+log b) < 2^27 throughout the window.
    std::vector<unsigned> sigma(limit + 1);
    for (unsigned d = 1; d <= limit; d += 2)
        for (unsigned b = d; b <= limit; b += d)
            sigma[b] += d;

    std::vector<uint8_t> eligible(limit + 1, 255);
    for (unsigned p : ps) {
        for (unsigned b = p; b <= limit; b += p)
            eligible[b] &= support[p];
        const uint64_t excluded = uint64_t(p) * power(p);
        for (uint64_t b = excluded; b <= limit; b += excluded)
            eligible[b] = 0;
    }
    Counts result{};
    for (unsigned b = 1; b <= limit; ++b) {
        if ((sigma[b] & 127U) == 0) continue;
        for (unsigned mask = eligible[b]; mask; mask &= mask - 1) {
            unsigned i = __builtin_ctz(mask);
            ++result[i];
            sums[i] += uint64_t(b) * (1 + __builtin_ctz(sigma[b]));
        }
    }
    return result;
}

// Coarsen down to a 10^-14 grid before exponentiating the miss probabilities.
mpq_class round_down(const mpq_class& x) {
    const mpz_class scale("100000000000000");
    mpq_class result(x.get_num() * scale / x.get_den(), scale);
    result.canonicalize();
    return result;
}

mpq_class hit(const Wheel& wheel, unsigned count) {
    // Enclose log 2 using 2 * atanh(1/3) and a geometric tail.
    mpq_class log_lo = 0;
    mpz_class denominator = 3;
    for (unsigned j = 0; j < 18; ++j) {
        log_lo += mpq_class(2, denominator * (2*j + 1));
        denominator *= 9;
    }
    const mpq_class log_hi = log_lo + mpq_class(1, denominator/3);
    const mpq_class log_sieve = mpq_class(49999, 100000) * min_length * log_lo;
    const mpq_class slack(1, mpz_class(1) << 48);
    const mpq_class loss(502, 503);
    assert(503U * 503U * 503U > limit);
    const mpq_class mean = count * wheel.density * loss * loss * (1 - slack)
        / ((n_bits + 44) * log_hi);
    const mpq_class pairs = mpq_class(count) * (count - 1) * 2 * wheel.density
        * wheel.density * wheel.collision * (1 + slack) / (log_sieve * log_sieve);
    // The aggregate Selberg rounding term is < 2^-4300. The slack also
    // exceeds the relative prime-count and q/phi(q) error allowances.
    assert(min_length / 50000 > 4300 + 44 + 56);
    const mpq_class h = mean - pairs/2 - slack;
    assert(h > 0 && h < 1);
    // Conservatively charge the spectral loss in every row.
    return round_down(h * (1 - mpq_class(1, 1U << 30)));
}
} // namespace

int main() {
    const auto ps = primes();
    assert(ps[9] == 29 && ps[10] == 31);
    std::array<Wheel, side_count> wheels;
    std::vector<uint8_t> support(limit + 1);
    for (unsigned i = 0; i < side_count; ++i) {
        wheels[i] = build(i, ps, support);
        for (unsigned j = 0; j < i; ++j) {
            for (unsigned p : ps) {
                if (p <= 29) continue;
                if (p > wheels[j].last) break;
                const unsigned both = (1U << i) | (1U << j);
                assert((support[p] & both) != both);
            }
        }
    }
    std::array<uint64_t, side_count> sums{};
    const auto counts = offsets(ps, support, sums);
    constexpr Counts expected{115992, 120514, 123081, 117048, 109196, 118280, 116024, 118277};
    constexpr std::array<uint64_t, side_count> expected_sums{
        917528770432, 948517975098, 969305241568, 924892125907,
        856579806528, 933363326647, 911800839480, 921527953578};
    assert(counts == expected && sums == expected_sums);
    std::array<mpq_class, side_count> miss;
    std::cout << std::fixed << std::setprecision(12);
    std::cout << "wheel last-prime shift positions checksum C J hit-lower\n";
    unsigned long positions = 0;
    for (unsigned i = 0; i < side_count; ++i) {
        const auto& w = wheels[i];
        const auto h = hit(w, counts[i]);
        miss[i] = 1;
        for (unsigned j = 0; j < rows[i]; ++j)
            miss[i] *= 1 - h;
        positions += rows[i] * counts[i];
        std::cout << i << ' ' << w.last << ' ' << w.shift << ' ' << counts[i]
                  << ' ' << sums[i] << ' ' << w.density.get_d() << ' ' << w.collision.get_d()
                  << ' ' << h.get_d() << '\n';
    }
    assert(positions == 26949672);
    std::cout << "positions " << positions << '\n';
    for (unsigned omitted = 0; omitted < side_count; ++omitted) {
        mpq_class all_miss = 1;
        for (unsigned i = 0; i < side_count; ++i)
            if (i != omitted) all_miss *= miss[i];
        const mpq_class probability = 1 - all_miss;
        std::cout << "omitting " << omitted << " presence before global losses "
                  << probability.get_d() << '\n';
        assert(probability > mpq_class(50658917, 100000000));
    }
}
