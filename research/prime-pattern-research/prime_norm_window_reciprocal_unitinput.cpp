// Reduced logical rows for the unit-scale host fixture. C++20, -lgmp.
#include "prime_norm_window_reciprocal_unitinput.hpp"
#include <cstdio>

namespace {
using Integer = reciprocal::detail::ChainInteger;
using Row = std::vector<std::int64_t>;
constexpr std::int64_t B = 1ll << 40, H = B/2;
unsigned verified = 0, faults = 0, terminals = 0, signs = 0;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class T>
void expectFailure(const T& input, const Row& row, unsigned factor, unsigned steps) {
    try {
        input.check(row.data(), factor, steps);
    } catch (const std::runtime_error&) {
        ++faults;
        return;
    }
    throw std::runtime_error("missed unit fixture fault");
}

template<class Range>
void horner(mpz_ptr x, const Range& row) {
    mpz_set_ui(x, 0);
    for (auto it = row.rbegin(); it != row.rend(); ++it) {
        mpz_mul_2exp(x, x, 40);
        const auto digit = std::int64_t(*it);
        if (digit < 0) mpz_sub_ui(x, x, -digit);
        else mpz_add_ui(x, x, digit);
    }
}

// Extract a representative using Euclidean division at each actual threshold.
// This differs from the local diagonal shifts in the production operation.
Row encode(mpz_srcptr y, mpz_srcptr modulus, const Row& offsets) {
    Integer work, twice;
    mpz_mod(work.value, y, modulus);
    mpz_mul_ui(twice.value, work.value, 2);
    if (mpz_cmp(twice.value, modulus) > 0) mpz_sub(work.value, work.value, modulus);
    Row result;
    for (auto offset : offsets) {
        mpz_add_ui(work.value, work.value, offset);
        result.push_back(std::int64_t(mpz_fdiv_ui(work.value, B))-offset);
        mpz_fdiv_q_2exp(work.value, work.value, 40);
    }
    require(!mpz_sgn(work.value), "unexpected top at reduced size");
    return result;
}

template<unsigned m>
Row inspect(const paired::unit_detail::Fixture<m>& input, unsigned seed) {
    std::mt19937_64 levels((2ull << 32)+seed), digits(seed);
    Row offsets, balanced;
    std::uint32_t previous = input.table[33];
    for (unsigned half = 0; half < 2; ++half) {
        for (unsigned start = 0; start < m; start += 256) {
            const auto tile = half*((m+255)/256)+start/256;
            const auto* words = &input.table[34*tile];
            const auto s = levels() % (1u << 24);
            require(words[32] == s && words[33] == previous, "wrong predecessor or jitter");
            for (unsigned j = 0; j < 256; ++j) {
                const auto t = (words[j/8] >> (4*(j%8))) & 15;
                if (start+j >= m) {
                    require(t == 0, "nonzero partial group padding");
                    continue;
                }
                require(t == levels()%16, "level ordering");
                previous = (t << 24)+s;
                offsets.push_back((2*t+1)*(1ll << 35)+std::int64_t(2*s+1)*32-(1ll << 29));
                balanced.push_back(std::int64_t(digits()%B)-H);
            }
        }
    }
    require(previous == input.table[33], "missing final metadata");
    offsets.back() = H;
    Integer raw, actual;
    horner(raw.value, balanced);
    horner(actual.value, input.row);
    require(mpz_cmp(raw.value, actual.value) == 0, "initial recoding changed the integer");
    signs |= mpz_sgn(raw.value) < 0 ? 1 : 2;
    return offsets;
}

template<unsigned m>
void replay(unsigned seed) {
    paired::unit_detail::Fixture<m> input(seed);
    const auto offsets = inspect(input, seed);
    Integer u, length, modulus, y, x, expected;
    horner(u.value, input.taps);
    mpz_fdiv_q_2exp(y.value, u.value, 357);
    require(mpz_cmp_ui(y.value, 4) == 0 && mpz_fdiv_ui(u.value, 6) == 3, "invalid progression");
    mpz_setbit(length.value, 40*m);
    mpz_mul(modulus.value, length.value, length.value);
    mpz_addmul(modulus.value, u.value, length.value);
    mpz_add_ui(modulus.value, modulus.value, 1);
    horner(y.value, input.row);
    require(mpz_invert(x.value, length.value, modulus.value), "nonunit scale");
    mpz_mul(x.value, x.value, y.value);
    mpz_mod(x.value, x.value, modulus.value);
    input.check(input.row.data(), 1, 0);
    for (unsigned factor : {1u, 3u, 6u}) {
        for (unsigned steps : {1u, 2u}) {
            mpz_powm_ui(expected.value, x.value, 1u << steps, modulus.value);
            mpz_mul_ui(expected.value, expected.value, steps == 1 ? factor : factor*factor*factor);
            mpz_mul_2exp(expected.value, expected.value, 40*m);
            auto row = encode(expected.value, modulus.value, offsets);
            input.check(row.data(), factor, steps);
            ++verified;
            for (unsigned j : {0u, m-1, m, 2*m-1}) {
                row[j] ^= 1;
                expectFailure(input, row, factor, steps);
                row[j] ^= 1;
            }
            // Preserve the integer while forcing an invalid first digit.
            const int delta = row[0] < 0 ? -1 : 1;
            row[0] += delta*B;
            row[1] -= delta;
            expectFailure(input, row, factor, steps);
        }
    }

    // The stored seed (L+1)*sqrt(L) squares to -L, then +L in the L scale.
    input.taps.fill(0);
    input.taps[0] = 3;
    input.row.assign(2*m, 0);
    input.row[m/2] = input.row[m+m/2] = 1ll << (20*(m%2));
    for (unsigned steps : {1u, 2u}) {
        Row sign(2*m);
        sign[m] = steps == 1 ? -1 : 1;
        input.check(sign.data(), 1, steps);
        ++terminals;
        sign[m] = -sign[m];
        expectFailure(input, sign, 1, steps);
    }

    // Adjacent valid modular lifts at the two signed last-digit limits.
    // B^(2m) + 3*B^m + 1 is the exact difference.
    input.row.assign(2*m, 0);
    input.row.back() = -H;
    Row alternate(2*m);
    alternate.back() = H;
    alternate[m] = 3;
    alternate[0] = 1;
    input.check(alternate.data(), 1, 0);
    input.row.back() = -H-1;
    alternate.back() = H-1;
    input.check(alternate.data(), 1, 0);
}

} // namespace

int main() {
    for (unsigned seed : {360002079u, 207800361u}) {
        replay<23>(seed);
        replay<64>(seed);
        replay<256>(seed);
        replay<257>(seed);
    }
    require(signs == 3, "missing signed initial case");
    std::printf("Unit fixtures 8 GMP endpoints %u terminals %u equivalent lifts 16 faults %u\n",
                verified, terminals, faults);
}
