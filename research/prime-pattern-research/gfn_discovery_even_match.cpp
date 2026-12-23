// Use the actual carry headers on short, directly convolved polynomials.
// All eleven planes retain the physical normalization and input scales.
#include "gfn_discovery_ordinary_compare.h"
#include "control.hpp"
#include "trial.hpp"
#include "match.hpp"
#include <array>
#include <cassert>
#include <iostream>
#include <random>

namespace {
using namespace ordinary_constants;
using Big = mpz_class;
constexpr int n = length;
using Words = std::array<unsigned,11*n>;
using Draws = std::array<unsigned,n>;
using Reference = std::array<unsigned,12*n>;
const Big base(radix);
const Big modulus = [] {
    Big m;
    mpz_pow_ui(m.get_mpz_t(),base.get_mpz_t(),n);
    ++m;
    return m;
}();

struct Image {
    Words words{};
    std::array<uint8_t,n> bits{};
};

unsigned centered(long x, long q) {
    x %= q;
    if (x > q/2) x -= q;
    if (x < -q/2) x += q;
    return unsigned(x);
}

Image rescale(Image input, const unsigned* ratios) {
    for (int i=0; i<11*n; ++i) {
        const int j = i/n;
        const long x = int32_t(input.words[i]);
        const long q = fields[j];
        assert(-q < x && x < q);
        input.words[i] = centered(x*ratios[j],q);
    }
    return input;
}

Reference ordinary(Big expected) {
    assert(expected>=0 && expected<modulus);
    if (expected==modulus-1) expected = -1;
    Reference words;
    for (int i=0; i<n; ++i) {
        Big digit = expected%base;
        expected /= base;
        for (int j=0; j<12; ++j)
            words[j*n+i] = mpz_fdiv_ui(digit.get_mpz_t(),primes[j]);
    }
    assert(expected==0);
    return words;
}

void verify(const Image& image, const Reference& expected) {
    ordinary_compare::check(image.words.data(),image.bits.data(),expected.data());
}

void reject(const Image& image, const Reference& expected) {
    try {
        verify(image,expected);
    } catch (const std::runtime_error&) {
        return;
    }
    throw std::runtime_error("Missed incorrect scale, residue or parity");
}

Words square(const Words& input) {
    Words output;
    for (int j=0; j<11; ++j) {
        const unsigned* row = input.data()+j*n;
        for (int i=0; i<n; ++i) {
            __int128 sum = 0;
            for (int k=0; k<n; ++k) {
                const long x = int32_t(row[k]);
                const long y = int32_t(row[(n+i-k)%n]);
                sum += (k>i ? -x : x)*y;
            }
            output[j*n+i] = centered(long(sum%fields[j])*normalization[j],fields[j]);
        }
    }
    return output;
}

template<class Recover, class Project, class Emit>
Image step(const Image& input, const Draws& draws, Recover recover, Project project, Emit emit) {
    const auto raw = square(input.words);
    using First = decltype(recover(raw.data(),n,input.bits.data(),0));
    std::array<First,n> rows;
    for (int i=0; i<n; ++i)
        rows[i] = recover(raw.data()+i,n,input.bits.data(),i);
    using Projection = decltype(project(rows[0],rows[0].sent,0));
    std::array<Projection,n> projected;
    for (int i=0; i<n; ++i) {
        auto previous = rows[(i+n-1)%n];
        if (!i) for (auto& word : previous.sent) word = -word;
        projected[i] = project(rows[i],previous.sent,draws[i]);
    }
    Image output;
    for (int i=0; i<n; ++i) {
        const auto h = i ? projected[i-1].h : -projected[n-1].h;
        output.bits[i] = emit(projected[i],h,output.words.data()+i,n);
    }
    return output;
}

struct Pair {
    Image original, candidate;
    Big expected;

    // A single nonzero digit in the original alphabet, including the shifted witness.
    Pair(const Big& digit, int index) {
        for (int j=0; j<11; ++j) {
            const long x = mpz_fdiv_ui(digit.get_mpz_t(),fields[j]);
            original.words[j*n+index] = centered(x*scales[j],fields[j]);
        }
        original.bits[index] = mpz_odd_p(digit.get_mpz_t());
        candidate = rescale(original,forward);
        assert(rescale(candidate,backward).words==original.words);
        expected = multiplier*digit;
        for (int i=0; i<index; ++i) expected *= base;
        mpz_mod(expected.get_mpz_t(),expected.get_mpz_t(),modulus.get_mpz_t());
        verify(original,ordinary(expected));
    }

    template<int A>
    bool advance(const Draws& draws) {
        original = step(original,draws,control::recover<A>,control::project<A>,control::emit<A>);
        candidate = step(candidate,draws,trial::recover<A>,trial::project<A>,trial::emit<A>);
        expected = (A*expected*expected)%modulus;
        const auto reference = ordinary(expected);
        verify(original,reference);
        verify(rescale(candidate,backward),reference);
        return original.bits!=candidate.bits;
    }
};

void check_power(const Big& expected, int prefix, int zeros) {
    const Big power = Big(std::string(exponent,prefix),2)<<zeros;
    const Big three = 3;
    Big result;
    mpz_powm(result.get_mpz_t(),three.get_mpz_t(),power.get_mpz_t(),modulus.get_mpz_t());
    assert(expected==result);
}

void trajectory(bool mixed) {
    Pair pair(-3*(base/multiplier),n-1);
    assert(pair.expected==3);
    reject(pair.candidate,ordinary(pair.expected));
    std::mt19937 rng(20261222+multiplier);
    Draws draws;
    for (auto& draw : draws) draw = 8*(rng()%8192)+4;
    draws.back() = (multiplier==484 ? 1212 : 3284)+(mixed ? 0 : 8);
    const int count = 28+(mixed ? 1584 : 1537);
    int differences = 0;
    for (int i=1; i<=count; ++i) {
        const bool triple = (i<=28 || mixed) && exponent[i]=='1';
        differences += triple ? pair.advance<3>(draws) : pair.advance<1>(draws);
        if (i==28) check_power(pair.expected,29,0);
    }
    check_power(pair.expected,mixed ? 29+1584 : 29,mixed ? 0 : 1537);
    auto converted = rescale(pair.candidate,backward);
    const auto reference = ordinary(pair.expected);
    for (int j=0; j<11; ++j) {
        auto damaged = converted;
        damaged.words[j*n+n/2] ^= 1;
        reject(damaged,reference);
    }
    converted.bits.back() ^= 1;
    reject(converted,reference);
    std::cout << multiplier << (mixed ? " mixed" : " plain") << " paired steps " << count
              << ", different parity maps " << differences << ", rejected faults 13\n";
}

template<int A>
void thresholds(int index) {
    // Put the scaled square just below or above a rounding discontinuity.
    // Squaring at n/2 flips the sign through the negacyclic seam.
    int different = 0;
    for (unsigned draw=4; draw<65536; draw+=512) {
        const Big target = (base/multiplier)*(index ? draw : 65536-draw)/(65536*A);
        Pair pair(sqrt(target),index);
        Draws draws;
        draws.fill(draw);
        if (pair.advance<A>(draws)) {
            ++different;
            pair.advance<1>(draws);
            pair.advance<3>(draws);
        }
    }
    assert(different>0);
    std::cout << multiplier << " multiplier " << A << " position " << index
              << ", different valid parity maps " << different << "/128\n";
}
} // namespace

int main() {
    trajectory(true);
    trajectory(false);
    for (int index : {0,n/2}) {
        thresholds<1>(index);
        thresholds<3>(index);
    }
}
