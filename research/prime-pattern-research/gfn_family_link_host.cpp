// Independent signed-image tests for the compact export and ordinary comparison.
#include "gfn_family_link.cuh"
#include "gfn_family_shared_compare.h"
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
namespace plan = ordinary_constants;
using Big = mpz_class;
using Digits = std::vector<Big>;
using Image = std::vector<unsigned>;
using Bits = std::vector<std::uint8_t>;
const Big base(plan::radix);
const Big limit = 3*base/2;
const Big step = base/plan::multiplier;
int converted = 0, coefficients = 0, compared = 0, bad_compact = 0, bad_wide = 0;

Big value(const Digits& digits) {
    Big total = 0;
    for (auto it = digits.rbegin(); it != digits.rend(); ++it)
        total = total*base + *it;
    return total;
}

Big modulus(int n) {
    Big result;
    mpz_pow_ui(result.get_mpz_t(), base.get_mpz_t(), n);
    return result+1;
}

Image ordinary(const Digits& digits) {
    const int n = int(digits.size());
    Image out(12*n);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < n; ++i)
            out[j*n+i] = mpz_fdiv_ui(digits[i].get_mpz_t(), plan::primes[j]);
    return out;
}

struct Compact {
    Image input;
    Bits bits;

    Compact(const Digits& digits, int phase) : input(11*digits.size()), bits(digits.size()) {
        const int n = int(digits.size());
        for (int i = 0; i < n; ++i) {
            bits[i] = mpz_odd_p(digits[i].get_mpz_t());
            for (int j = 0; j < 11; ++j) {
                const unsigned q = plan::fields[j];
                const Big scaled = digits[i]*plan::scales[j];
                unsigned v = mpz_fdiv_ui(scaled.get_mpz_t(), q);
                if (v && ((i+j+phase)&1)) v -= q;
                input[j*n+i] = v;
            }
        }
    }
};

void compare(const Image& a, const Image& b, bool expected, bool literal_zero = false) {
    const int n = int(a.size()/12);
    assert(a.size() == b.size());
    assert(shared_equality::same(a.data(), b.data(), n) == expected);
    const unsigned status = family_link::compare_host(a.data(), literal_zero ? nullptr : b.data(), n);
    assert(status == (expected ? 0u : 4u));
    ++compared;
}

void conversion(const Digits& digits) {
    const int n = int(digits.size());
    const Big ring = modulus(n);
    Big target = value(digits)*plan::multiplier;
    mpz_mod(target.get_mpz_t(), target.get_mpz_t(), ring.get_mpz_t());
    // Repeated integer division produces a representative independently of
    // the export carries, including the one residue with no unsigned expansion.
    Digits reference(n);
    if (target == ring-1) {
        reference[0] = -1;
    } else {
        for (auto& digit : reference) {
            digit = target % base;
            target /= base;
        }
        assert(target == 0);
    }
    const Image canonical = ordinary(reference);
    reference[0] += 1;
    const Image stale = ordinary(reference);
    for (int phase : {0, 1}) {
        const Compact src(digits, phase);
        Image output(12*n, ~0u);
        assert(family_link::convert_host(output.data(), src.input.data(), src.bits.data(), n) == 0);
        ordinary_compare::detail::compare(src.input.data(), src.bits.data(), output.data(), n);
        compare(output, canonical, true);
        compare(stale, output, false);
        ++converted;
        coefficients += n;
    }
}

void carries(int n) {
    const Image zero(12*n);
    compare(zero, Image(12*n), true, true);
    for (int sign : {-1, 1}) {
        // Test both signs of the negative wrap at the final digit.
        Digits seam(n);
        seam.back() = sign*base;
        seam.front() += sign;
        assert(value(seam) == sign*modulus(n));
        compare(ordinary(seam), zero, true, true);
        seam.front() -= 2*sign;
        compare(ordinary(seam), zero, false, true);
        if (n == 1) continue;
        // Reach an exact magnitude-three carry across the seam. The next
        // carry is zero, so its incoming correction cannot be discarded.
        Digits a(n), b(n);
        a.back() = sign*limit;
        b.back() = -sign*limit;
        a.front() = 3*sign;
        assert(value(a)-value(b) == 3*sign*modulus(n));
        compare(ordinary(a), ordinary(b), true);
        a.front() -= sign;
        compare(ordinary(a), ordinary(b), false);
    }
}

void damage() {
    constexpr int n = 257;
    Image tmp(12*n);
    auto reject = [&](const Compact& src) {
        assert(family_link::convert_host(tmp.data(), src.input.data(), src.bits.data(), n) == 1);
        ++bad_compact;
    };
    // Demand input validation even when a different first digit already
    // establishes inequality. Check both operand orders and the zero path.
    const Image zero(12*n);
    auto malformed = [&](const Image& image) {
        bool rejected = false;
        try {
            shared_equality::same(image.data(), zero.data(), n);
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        assert(rejected);
        for (unsigned status : {family_link::compare_host(image.data(), zero.data(), n),
                                family_link::compare_host(zero.data(), image.data(), n),
                                family_link::compare_host(image.data(), nullptr, n)}) {
            assert(status == 2 || status == 6);
            ++bad_wide;
        }
    };
    Digits digits(n);
    digits.front() = 1;
    const Compact input(digits, 0);
    for (int j = 0; j < 11; ++j) {
        const unsigned q = plan::fields[j];
        for (unsigned raw : {q, 0u-q, 1u, 1u << 31}) {
            Compact bad = input;
            bad.input[(j+1)*n-1] = raw;
            reject(bad);
        }
    }
    for (unsigned bit : {1u, 2u, 255u}) {
        Compact bad = input;
        bad.bits.back() = std::uint8_t(bit);
        reject(bad);
    }
    for (int j = 0; j < 12; ++j) {
        for (unsigned raw : {plan::primes[j], 1u, ~0u}) {
            Image bad = ordinary(digits);
            bad[(j+1)*n-1] = raw;
            malformed(bad);
        }
    }
    // Internally consistent residues that exceed the permitted digit range.
    for (int sign : {-1, 1}) {
        digits.back() = sign*(base+1);
        reject(Compact(digits, 1));
        digits.back() = sign*(limit+1);
        malformed(ordinary(digits));
    }
}
} // namespace

int main() {
    assert(base == step*plan::multiplier);
    gmp_randclass random(gmp_randinit_mt);
    random.seed(20261223UL);
    const Digits edges = {0, 1, -1, base, -base, base-1, 1-base,
                          step, -step, step/2, step/2+1, -step/2, -step/2-1};
    for (const auto& x : edges) conversion({x});
    for (int n : {1, 2, 3, 7, 32, 127, 255, 256, 257, 511, 512, 513, 1025}) {
        carries(n);
        Digits digits(n);
        digits.back() = step; // The represented value is C^n, i.e. minus one.
        conversion(digits);
        for (int i = 0; i < n; ++i) digits[i] = edges[i%edges.size()];
        conversion(digits);
        for (auto& x : digits) x = random.get_z_range(2*base+1)-base;
        conversion(digits);
    }
    damage();
    std::cout << "d " << plan::multiplier << " conversions " << converted
              << " digits " << coefficients << " comparisons " << compared
              << " invalid compact " << bad_compact << " invalid ordinary " << bad_wide << '\n';
}
