// Reduced common exponents only. Build with C++20 and -lgmp.
#include "prime_norm_window_reciprocal_sixteeninput.hpp"
#include <cstdio>

namespace {
using paired::input_detail::Integer;
using Row = std::vector<std::int64_t>;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Range>
void horner(mpz_ptr out, const Range& row, unsigned bits) {
    mpz_set_ui(out, 0);
    for (auto it = row.rbegin(); it != row.rend(); ++it) {
        mpz_mul_2exp(out, out, bits);
        const auto digit = std::int64_t(*it);
        if (digit >= 0) mpz_add_ui(out, out, digit);
        else mpz_sub_ui(out, out, -digit);
    }
}

template<class T>
Row levels(const T& input, unsigned seed) {
    std::mt19937_64 rng((2ull << 32)+seed);
    Row result;
    std::uint32_t previous = input.table[33];
    for (unsigned half = 0; half < 2; ++half) {
        for (unsigned start = 0; start < T::m; start += 256) {
            const auto* words = &input.table[34*(half*T::groups+start/256)];
            const auto s = rng() % (1u << 24);
            require(words[32] == s && words[33] == previous, "bad tile header");
            for (unsigned j = 0; j < 256; ++j) {
                const auto t = (words[j/8] >> (4*(j%8))) & 15;
                if (start+j >= T::m) {
                    require(t == 0, "nonzero table padding");
                    continue;
                }
                require(t == rng()%16, "incorrect nibble order");
                previous = (t << 24)+s;
                result.push_back((2*t+1)*(1ll << 35) + std::int64_t(2*s+1)*32-(1ll << 29));
            }
        }
    }
    require(input.table[33] == previous, "wrong last upper metadata");
    return result;
}

template<class T>
Row encode(mpz_srcptr value, mpz_srcptr modulus, const Row& theta, bool shortWidth) {
    Integer x, twice;
    mpz_mod(x.value, value, modulus);
    mpz_mul_ui(twice.value, x.value, 2);
    if (mpz_cmp(twice.value, modulus) > 0) mpz_sub(x.value, x.value, modulus);
    const unsigned bits = shortWidth ? 40 : 36;
    const auto radix = 1ll << bits;
    Row row;
    std::int64_t previous = 0;
    for (unsigned i = 0; i < (shortWidth ? 2*T::m : 2*T::n); ++i) {
        mpz_add_ui(x.value, x.value, radix/2);
        const auto digit = std::int64_t(mpz_fdiv_ui(x.value, radix))-radix/2;
        mpz_fdiv_q_2exp(x.value, x.value, bits);
        const auto shift = shortWidth ? (digit+theta[i]) >> 40 : 0;
        row.push_back(digit-shift*radix+previous);
        previous = shift;
    }
    if (shortWidth) row.push_back(mpz_get_si(x.value)+previous);
    else require(!mpz_sgn(x.value), "excess long top");
    return row;
}

unsigned passed = 0, rejected = 0, edges = 0;

template<unsigned R>
void run(unsigned seed) {
    using T = paired::input_detail::Fixture<R>;
    T input(seed);
    const auto theta = levels(input, seed);
    Integer u, taps, squared, length, modulus, y, x, expected;
    horner(u.value, input.longTaps, 36);
    require(mpz_fdiv_ui(u.value, 6) == 3 && mpz_sizeinbase(u.value, 2) == 360, "invalid multiplier");
    mpz_fdiv_q_2exp(taps.value, u.value, 357);
    require(mpz_cmp_ui(taps.value, 4) == 0, "multiplier outside progression");
    horner(taps.value, input.shortTaps, 40);
    mpz_mul(squared.value, u.value, u.value);
    mpz_sub_ui(squared.value, squared.value, 1);
    mpz_mul_2exp(squared.value, squared.value, 360);
    mpz_add(squared.value, squared.value, u.value);
    require(mpz_cmp(taps.value, squared.value) == 0, "incorrect short taps");

    mpz_setbit(length.value, R);
    mpz_mul(modulus.value, length.value, length.value);
    mpz_addmul(modulus.value, u.value, length.value);
    mpz_add_ui(modulus.value, modulus.value, 1);
    horner(y.value, input.longRow, 36);
    require(mpz_invert(x.value, length.value, modulus.value), "noninvertible scale");
    mpz_mul(x.value, x.value, y.value);
    mpz_mod(x.value, x.value, modulus.value);
    horner(expected.value, input.shortRow, 40);
    mpz_mul_2exp(expected.value, expected.value, 16);
    require(mpz_congruent_p(y.value, expected.value, modulus.value), "different initial residues");
    input.check(input.shortRow.data(), true, 1, 0);
    input.check(input.longRow.data(), false, 1, 0);

    for (bool shortWidth : {false, true}) {
        for (unsigned factor : {1u, 3u, 6u}) {
            for (unsigned steps : {1u, 2u}) {
                mpz_powm_ui(expected.value, x.value, 1u << steps, modulus.value);
                mpz_mul_ui(expected.value, expected.value, steps == 1 ? factor : factor*factor*factor);
                mpz_mul_2exp(expected.value, expected.value, shortWidth ? R-16 : R);
                auto row = encode<T>(expected.value, modulus.value, theta, shortWidth);
                input.check(row.data(), shortWidth, factor, steps);
                ++passed;
                for (auto pos : {std::size_t{0}, row.size()-2, row.size()-1}) {
                    row[pos] ^= 1;
                    try {
                        input.check(row.data(), shortWidth, factor, steps);
                        throw std::logic_error("missed endpoint fault");
                    } catch (const std::runtime_error&) {
                        ++rejected;
                    }
                    row[pos] ^= 1;
                }
                // Same integer but outside the allowed first-digit range.
                const auto delta = row[0] < 0 ? -1 : 1;
                row[0] += delta*(shortWidth ? T::B : 2*T::H);
                row[1] -= delta;
                try {
                    input.check(row.data(), shortWidth, factor, steps);
                    throw std::logic_error("missed range fault");
                } catch (const std::runtime_error&) {
                    ++rejected;
                }
            }
        }
    }

    // Construct the two permitted recoded top edges across both seeds.
    const bool high = theta.back() > T::B/2;
    Row edge(2*T::m+1);
    edge[2*T::m-1] = high ? -T::B/2-1 : T::B/2;
    edge.back() = high ? 128 : -129;
    edges |= high ? 1 : 2;
    horner(y.value, edge, 40);
    mpz_mul_2exp(y.value, y.value, 16);
    input.longRow = encode<T>(y.value, modulus.value, theta, false);
    input.check(edge.data(), true, 1, 0);
}
} // namespace

int main() {
    for (unsigned seed : {360002079u, 207800361u}) {
        run<4644>(seed);
        run<10404>(seed);
        run<20484>(seed);
        run<24084>(seed);
    }
    require(edges == 3, "missing one top endpoint");
    std::printf("Paired fixtures 8 GMP checks %u faults %u top edges %u\n", passed, rejected, edges);
}
