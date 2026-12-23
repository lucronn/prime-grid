// Full-size two-plane arithmetic with a per-operation range certificate.
// The GMP trajectory and archived PRPLL checkpoint digests are independent checks.
#include "mersenne_lane_carry.cuh"
#include "mersenne_lane_primary.hpp"
#include "mersenne_radix_integer.hpp"
#include "mersenne_table_native.cuh"

#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>

#ifdef NDEBUG
#error The range replay requires assertions.
#endif

namespace {
using lane_carry::i64;
using lane_carry::u64;
using integer::Words;
using Digits = std::vector<i64>;
using Wide = __int128_t;
using Table = std::vector<unsigned char>;
constexpr unsigned crossover = 389151821;

constexpr unsigned r = EXP % N;
constexpr Wide m31 = (1u << 31)-1;
constexpr Wide q = m31*lane_carry::p61;
constexpr unsigned limit = (q - (m31 << 55) - 1) >> 62;
static_assert(limit == 1056964607 && r < N/2);
static_assert(324ull*N <= UINT32_MAX);

unsigned phase(unsigned k) {
    return (N - u64(k)*r%N)%N;
}

template<unsigned Exponent = EXP>
unsigned width(unsigned k) {
    constexpr unsigned rem = Exponent % N;
    return Exponent/N + ((N - u64(k)*rem%N)%N < rem);
}

unsigned energy(const Digits& x) {
    assert(x.size() == N);
    unsigned total = 0;
    Wide exact = 0;
    for (unsigned k = 0; k < N; ++k) {
        const unsigned f = phase(k);
        const unsigned shift = (f >= r) + (f >= N-r);
        const i64 v = x[k] >> 31;
        const i64 u = std::max(v, ~v)+1;
        if (u > (f < r ? 17 : 9)) return UINT32_MAX;
        total += unsigned(u*u) << shift;
        exact += (Wide(x[k])*x[k]) << shift;
    }
    assert(exact <= (Wide(total) << 62));
    std::cout << " E/Q=" << double(exact)/double(q) << " U=" << total;
    return total;
}

void checkDigest(Words x, unsigned exponent, const std::string& expected) {
    // Match PRPLL's fixed-length big-endian export, including leading zeros.
    static_assert(std::endian::native == std::endian::little);
    const unsigned size = (exponent+7)/8;
    auto bytes = reinterpret_cast<unsigned char*>(x.data());
    std::reverse(bytes, bytes+size);
    std::array<unsigned char, CC_SHA256_DIGEST_LENGTH> digest;
    CC_SHA256(bytes, size, digest.data());
    std::string actual;
    for (unsigned char c : digest) {
        constexpr char hex[] = "0123456789abcdef";
        actual += hex[c >> 4];
        actual += hex[c & 15];
    }
    assert(actual == expected);
}

Digits balanced(const Words& x, unsigned exponent) {
    Digits digits(N);
    integer::balanced(x, exponent, digits);
    return digits;
}

// Retain redundant digits for the next operation. Each output digit is
// strictly below one base in magnitude. The difference from a balanced
// reference is at most 1.5 bases, so only -1, 0 and 1 can wrap.
template<unsigned Exponent>
void checkDigits(const Digits& output, const Words& expected) {
    const Digits reference = balanced(expected, Exponent);
    for (i64 initial : {0, -1, 1}) {
        i64 carry = initial;
        unsigned k = 0;
        for (; k < N; ++k) {
            const unsigned bits = width<Exponent>(k);
            assert(std::abs(output[k]) < (1ll << bits));
            const i64 difference = output[k] - reference[k] + carry;
            if (difference & ((1ll << bits)-1)) break;
            carry = difference >> bits;
        }
        if (k == N && carry == initial) return;
    }
    throw std::logic_error("GMP digit mismatch");
}

// Eight-bit midpoint thresholds for the crossover test. Use an unsigned
// offset times a positive base unit so negative digits need no left shift.
template<unsigned Exponent>
i64 correction(i64 digit, unsigned k, const Table& table) {
    if constexpr (Exponent == EXP) return 0;
    const unsigned bits = width<Exponent>(k);
    const i64 offset = (2*table[k]+1)*(1ll << (bits-9));
    return (digit+offset) >> bits;
}

template<unsigned Exponent>
Digits entrance(const Words& seed, const Table& table) {
    auto x = balanced(seed, Exponent);
    if constexpr (Exponent == crossover) {
        int previous = table_native::shift(x.back(), width<Exponent>(N-1) == 38, table.back());
        for (unsigned k = 0; k < N; ++k) {
            const bool big = width<Exponent>(k) == 38;
            const int current = table_native::shift(x[k], big, table[k]);
            assert(current == correction<Exponent>(x[k], k, table));
            x[k] = table_native::recode(x[k], big, current, previous);
            previous = current;
        }
        checkDigits<Exponent>(x, seed);
    }
    return x;
}

// Generate the same four-byte packets as the staged CUDA trial. The CPU
// transforms consume digits in logical order, unlike the native lane array.
Table nativeTable() {
    std::mt19937 generator(20261220);
    std::vector<unsigned> packed(N/4);
    for (auto& entry : packed) entry = generator();
    Table result(N);
    for (unsigned k = 0; k < N; ++k) {
        const unsigned j = k/2;
        result[k] = table_native::threshold(packed.data(), (j/1024)%1024, j%5120, k%2);
    }
    return result;
}

// Check the actual overlapping limbs of each device split against a
// single signed 128-bit division with the entire midpoint added first.
void checkSplit(table_native::Split part, Wide x, unsigned bits, unsigned t) {
    const Wide offset = Wide(2*t+1) << (bits-9);
    assert(part.carry == (x + offset) >> bits);
    assert(x == part.digit + Wide(part.carry)*(1ll << bits));
}

void nativeCarry(Digits& x, const std::vector<unsigned>& a, const std::vector<u64>& b,
                 const Table& table, unsigned scale) {
    auto raw = [&](unsigned k) {
        return scale*(m31*lane_carry::crt<false>(a[k], b[k]) + a[k]);
    };
    i64 previous = 0;
    unsigned spills = 0, redundant = 0;
    for (unsigned offset = 0; offset <= N; offset += 2) {
        const unsigned k = (offset + N-2)%N;
        const unsigned lowBits = width<crossover>(k);
        const unsigned highBits = width<crossover>(k+1);
        const Wide first = raw(k);
        // carryStepUnsignedSloppy masks the low 38 bits even for a 37-bit digit.
        const i64 u = u64(first) & ((1ull << 38)-1);
        const i64 middle = i64(first >> 38)*(1ll << (38-lowBits));
        assert(first == u + Wide(middle)*(1ll << lowBits));
        const Wide second = raw(k+1)+middle;
        const auto high = table_native::split(u64(second), i64(second >> 32), highBits == 38, table[k+1]);
        checkSplit(high, second, highBits, table[k+1]);
        if (offset) {
            const i64 value = u+previous;
            assert(std::abs(value) < (1ll << 56));
            const auto low = table_native::splitLow(value, lowBits == 38, table[k]);
            checkSplit(low, value, lowBits, table[k]);
            x[k] = low.digit;
            x[k+1] = high.digit + low.carry;
            const i64 half = 1ll << (highBits-1);
            spills += x[k+1] < -half || x[k+1] >= half;
            redundant += u >= (1ll << lowBits);
        }
        previous = high.carry;
    }
    assert(redundant && spills);
    std::cout << " extra_low=" << redundant << " spills=" << spills;
}

template<unsigned Exponent, bool Native>
void step(Digits& x, const Digits& y, const Words& expected, const Table& table, unsigned scale = 1) {
    if constexpr (Exponent == EXP) {
        if (energy(x) > limit || (&x != &y && energy(y) > limit))
            throw std::logic_error("input exceeds energy budget, replay on larger plan");
    }
    std::vector<unsigned> a(N);
    std::vector<u64> b(N);
    native_primary::transform<31,N,Exponent>(x.data(), y.data(), a.data());
    native_primary::transform<61,N,Exponent>(x.data(), y.data(), b.data());
    if constexpr (Native) {
        static_assert(Exponent == crossover);
        nativeCarry(x, a, b, table, scale);
        checkDigits<Exponent>(x, expected);
        std::cout << " PASS\n";
        return;
    }
    assert(scale == 1);

    // Test the CRT quotient before adding any incoming carry.
    unsigned maximum = 0;
    auto split = [&](unsigned k, i64 incoming) {
        const i64 t = lane_carry::crt<false>(a[k], b[k]);
        maximum = std::max(maximum, unsigned(std::abs(t >> 32)));
        return lane_carry::carry(a[k], t, 0, width<Exponent>(k), incoming);
    };
    Digits next(N);
    i64 previous = 0;
    unsigned spills = 0;
    // Form zero-input partial pairs. The final pair supplies the first carry.
    for (unsigned offset = 0; offset <= N; offset += 2) {
        const unsigned k = (offset + N-2)%N;
        const auto low = split(k, 0);
        const auto high = split(k+1, low.carry);
        // Decide the upper shift before the neighbor's carry is available.
        const i64 highShift = correction<Exponent>(high.digit, k+1, table);
        if (offset) {
            const i64 half = 1ll << (width<Exponent>(k)-1);
            const i64 biased = low.digit + previous + half;
            const i64 digit = (biased & (2*half-1))-half;
            const i64 lowShift = correction<Exponent>(digit, k, table);
            const i64 upper = 1ll << (width<Exponent>(k+1)-1);
            next[k] = digit - lowShift*(2*half);
            next[k+1] = high.digit - highShift*(2*upper) + (biased >> width<Exponent>(k)) + lowShift;
            spills += next[k+1] < -upper || next[k+1] >= upper;
        }
        previous = high.carry+highShift;
    }
    if constexpr (Exponent == EXP) {
        if (maximum >= (1u << 23)) throw std::logic_error("replay on larger plan");
    }
    checkDigits<Exponent>(next, expected);
    x.swap(next);
    std::cout << " max_high=" << maximum << " spills=" << spills << " PASS\n";
}

template<unsigned Exponent, bool Native = false>
void replay(const Table& table, const std::string& seedDigest, const std::string& productDigest) {
    mpz_t power;
    mpz_init(power);
    mpz_ui_pow_ui(power, 3, 1u << 27);
    assert(mpz_sizeinbase(power, 2) < Exponent);
    Words seed((Exponent+63)/64);
    mpz_export(seed.data(), nullptr, -1, sizeof(seed[0]), 0, 0, power);
    mpz_clear(power);
    Digits x = entrance<Exponent>(seed, table);
    Words reference = seed;
    std::cout << std::setprecision(9);
    for (unsigned j = 28; j <= 30; ++j) {
        reference = integer::square(reference, Exponent);
        std::cout << "step " << j;
        step<Exponent, Native>(x, x, reference, table);
    }
    checkDigest(reference, Exponent, seedDigest);
    if constexpr (Native) x = entrance<Exponent>(reference, table);
    reference = integer::multiply(reference, seed, Exponent);
    checkDigest(reference, Exponent, productDigest);
    std::cout << "step 30 times step 27";
    step<Exponent, Native>(x, entrance<Exponent>(seed, table), reference, table);
    std::cout << "PASS both PRPLL digests\n";
    if constexpr (Native) {
        Words three(seed.size());
        three.front() = 3;
        reference = integer::multiply(integer::square(reference, Exponent), three, Exponent);
        std::cout << "triple square";
        step<Exponent, Native>(x, x, reference, table, 3);
    }
}

} // namespace

int main(int argc, char** argv) {
    const std::string mode = argc == 2 ? argv[1] : "";
    if (mode == "--table" || mode == "--native-table") {
        const std::string seed = "4c75b248cd57c811b29276eaf6a27cd500b119e893b2c07ee9f6d1cb4bf047d9";
        const std::string product = "b0c6177a5344ae5bb5a7bb3f8d7c99713a3a452ac035ff3d52e36dc00e944287";
        if (mode == "--native-table") {
            replay<crossover, true>(nativeTable(), seed, product);
            return 0;
        }
        // A reproducible control only. The probability bound requires independent draws.
        std::mt19937 generator(20261220);
        Table table(N);
        for (auto& entry : table) entry = static_cast<unsigned char>(generator());
        replay<crossover>(table, seed, product);
        return 0;
    }
    if (argc != 1) throw std::invalid_argument("expected --table, --native-table or no arguments");
    replay<EXP>({},
        "fa99b2f9158d1d4af5dacbc26f627045d6d0427e24061f01434071493e1dd1bc",
        "d2ab34fc663d010cf0cb981abcf1026923713aa229508ee6d68636ae4ebffe0c");

    // Both endpoints and a malformed word must trigger the safe fallback.
    Digits x(N);
    for (int sign : {-1, 1}) {
        for (unsigned k = 0; k < N; ++k)
            x[k] = sign*(1ll << (width(k)-1)) - (sign > 0);
        std::cout << "endpoint " << sign;
        assert(energy(x) > limit);
        std::cout << " REJECT\n";
    }
    x[0] = INT64_MIN;
    assert(energy(x) == UINT32_MAX);
}
