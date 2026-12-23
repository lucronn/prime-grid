// Full-width CPU replay of the native eight-slot M19 correction with changing inputs.
#define MERSENNE_AUXILIARY_M19
#include "mersenne_radix_oracle.hpp"
#include "mersenne_radix_integer.hpp"
#include "mersenne_lane_primary.hpp"
#include "mersenne_lane_native.cuh"
#include "mersenne_lane_rows.cuh"

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <iostream>
#include <random>

#ifdef NDEBUG
#error The chain replay requires assertions.
#endif

namespace {
using lane_carry::Digits;
using lane_carry::Limbs;
using lane_carry::i64;
using lane_carry::u64;
using Wide = __int128_t;
using Clock = std::chrono::steady_clock;
using DigitArray = std::vector<i64>;
constexpr i64 slack = 1ll << 25;
constexpr Wide modulus = Wide((1u << 31)-1)*((1ull << 61)-1);
static_assert(oracle::detail::p == P && M == 655360 && EXP == 371326717);

unsigned boundary(unsigned k) {
    return unsigned((1ull*k*EXP+N-1)/N);
}

unsigned width(unsigned k) {
    return boundary(k+1)-boundary(k);
}

unsigned logical(unsigned column, unsigned line) {
    const unsigned q = 1024*column+line%1024;
    return 2*(q + (1u << 20)*((line%5+5-q%5)%5));
}

// A balanced or slightly redundant digit fits strictly between -base and base.
// Starting with zero, the carry into the next digit is -1 or zero. If the
// final carry is -1, restarting with -1 closes the ring by monotonicity.
integer::Words canonical(const DigitArray& digits) {
    integer::Words words((EXP+63)/64);
    for (i64 initial : {0, -1}) {
        i64 carry = initial;
        std::fill(words.begin(),words.end(),0);
        for (unsigned k = 0; k < N; ++k) {
            const unsigned start = boundary(k);
            const unsigned bits = boundary(k+1)-start;
            const i64 half = 1ll << (bits-1);
            const i64 extra = (k&1) ? slack : 0;
            assert(digits[k] >= -half-extra && digits[k] < half+extra);
            const i64 total = digits[k]+carry;
            const u64 word = u64(total) & ((1ull << bits)-1);
            carry = total >> bits;
            const unsigned shift = start%64;
            words[start/64] |= word << shift;
            if (shift+bits > 64) words[start/64+1] |= word >> (64-shift);
        }
        if (carry == initial) {
            if (words.back() == integer::detail::high_mask(EXP) &&
                std::all_of(words.begin(),words.end()-1,[](auto x) { return x == UINT64_MAX; }))
                std::fill(words.begin(),words.end(),0);
            return words;
        }
    }
    throw std::logic_error("carry did not close");
}

integer::Words reference(const DigitArray& x, const DigitArray& y, int scale) {
    const auto a = canonical(x);
    auto result = &x == &y ? integer::square(a,EXP) : integer::multiply(a,canonical(y),EXP);
    if (scale == 3) {
        mpz_t product, m;
        mpz_inits(product,m,nullptr);
        mpz_import(product,result.size(),-1,sizeof(result[0]),0,0,result.data());
        mpz_mul_ui(product,product,3);
        mpz_setbit(m,EXP);
        mpz_sub_ui(m,m,1);
        mpz_mod(product,product,m);
        std::fill(result.begin(),result.end(),0);
        mpz_export(result.data(),nullptr,-1,sizeof(result[0]),0,0,product);
        mpz_clears(product,m,nullptr);
    }
    return result;
}

struct Surface {
    std::vector<unsigned> low = std::vector<unsigned>(M);
    std::vector<unsigned char> high = std::vector<unsigned char>(M);
    Plane<true> plane() { return {low.data(),high.data()}; }

    // Native order at the carry boundary, natural binary order in the middle.
    void binary(bool inverse) {
        static const auto powers = [] {
            std::vector<oracle::Pair> table(L/2+1);
            table[0] = {1,0};
            for (unsigned k = 1; k <= L/2; ++k)
                table[k] = oracle::detail::mul(table[k-1],{227330,479828});
            return table;
        }();
        std::vector<oracle::Pair> row(L);
        for (unsigned base = 0; base < M; base += L) {
            for (unsigned j = 0; j < L; ++j) {
                const unsigned offset = (j%1024)*128+j/1024;
                const Pair value = plane().read(base+(inverse ? j : offset));
                row[j] = {value.a,value.b};
            }
            oracle::detail::transform(row.data(),L,powers,inverse);
            for (unsigned j = 0; j < L; ++j) {
                const unsigned offset = (j%1024)*128+j/1024;
                plane().write(base+(inverse ? offset : j),{row[j].a,row[j].b});
            }
        }
    }

    void convolve(const Surface& other) {
        const bool square = this == &other;
        std::vector<Pair> powers(L/2+1);
        powers[0] = {1,0};
        for (unsigned k = 1; k <= L/2; ++k) powers[k] = mul(powers[k-1],{227330,479828});
        binary(false);
        if (square) {
            for (unsigned k = 0; k <= L/2; ++k)
                stage::combineRows<false>(plane(), Plane<true>{}, powers.data(), k);
        } else {
            Surface right = other;
            right.binary(false);
            for (unsigned k = 0; k <= L/2; ++k)
                stage::combineRows<true>(plane(), right.plane(), powers.data(), k);
        }
        binary(true);
    }
};

struct Register {
    DigitArray digits = DigitArray(N);
    Surface surface;

    Register(int sign, unsigned seed) {
        // Unrelated dense inputs near opposite endpoints stress signed alias recovery.
        std::mt19937 rng(seed);
        for (unsigned k = 0; k < N; ++k) {
            const i64 half = 1ll << (width(k)-1);
            const i64 extra = (k&1) ? slack : 0;
            digits[k] = sign*(half+extra-1-(rng() % (1u<<24)));
        }
        for (unsigned g = 0; g < 5120; ++g) {
            for (unsigned u = 0; u < 128; ++u) {
                Digits pairs[8];
                for (unsigned i = 0; i < 8; ++i) {
                    const unsigned k = logical(u+128*i,g);
                    pairs[i] = {digits[k],digits[k+1]};
                }
                surface.plane().write(native_lane::address(u,g),native_lane::fold(u,g,pairs));
            }
        }
        verifyFold();
    }

    // Check each packed surface against all logical digits directly. The next
    // transform consumes the actual surface emitted by finish, never this sum.
    void verifyFold() {
        for (unsigned j = 0; j < M; ++j) {
            const unsigned address = j%5*L + (j%1024)*128 + (j/1024)%128;
            const Pair pair = surface.plane().read(address);
            for (unsigned s = 0; s < 2; ++s) {
                i64 total = 0;
                for (unsigned k = 2*j+s; k < N; k += 2*M) {
                    const unsigned phase = unsigned(1ull*boundary(k)*N-1ull*k*EXP);
                    total += digits[k]*(1ll << ((10*phase)%19));
                }
                assert((total%P+P)%P == (s ? pair.b : pair.a));
            }
        }
    }
};

template<int Scale>
void update(Register& x, const Register& y) {
    const bool square = &x == &y;
    const auto start = Clock::now();
    const auto expected = reference(x.digits,y.digits,Scale);
    const auto ready = Clock::now();
    std::vector<unsigned> n31(N);
    std::vector<u64> n61(N);
    native_primary::transform<31>(x.digits.data(),y.digits.data(),n31.data());
    native_primary::transform<61>(x.digits.data(),y.digits.data(),n61.data());
    x.surface.convolve(y.surface);
    const auto transformed = Clock::now();
    Surface next;
    std::array<i64,1024> previous{}, current{};
    unsigned positive = 0, negative = 0, spill = 0;
    i64 wrapped = 0;
    // WMUL=2 redoes the first two lines once the last line's carries arrive.
    for (unsigned line = 0; line < 5122; ++line) {
        const unsigned g = line%5120;
        for (unsigned u = 0; u < 128; ++u) {
            Pair small[8];
            Limbs large[8];
            Digits pairs[8];
            i64 outgoing[8], incoming[8];
            for (unsigned i = 0; i < 8; ++i) {
                const unsigned col = u+128*i;
                const unsigned k = logical(col,g);
                small[i] = {n31[k],n31[k+1]};
                large[i] = {n61[k],n61[k+1]};
                const unsigned src = (col+1024-(g%1024 == 0))%1024;
                incoming[i] = previous[src];
                if (line >= 2)
                    assert((logical(src,(g+5119)%5120)+2)%N == k);
            }
            const unsigned at = native_lane::address(u,g);
            native_lane::decodePairs<Scale>(u,g,small,large,x.surface.plane().read(at),pairs,outgoing);
            for (unsigned i = 0; i < 8; ++i) current[u+128*i] = outgoing[i];
            if (line < 2) continue;
            if (g == 0 && u == 0) wrapped = incoming[0];
            for (unsigned i = 0; i < 8; ++i) {
                // This includes an unknown low-to-high carry smaller than 2^60.
                // Count only high coefficients definitely outside centered CRT.
                const unsigned bits = width(logical(u+128*i,g)+1);
                const Wide high = Wide(outgoing[i])*(1ll<<bits)+pairs[i].b;
                constexpr Wide edge = Scale*modulus/2+(1ll<<60);
                positive += high > edge;
                negative += high < -edge;
            }
            next.plane().write(at,native_lane::finish(u,g,pairs,incoming));
            for (unsigned i = 0; i < 8; ++i) {
                const unsigned k = logical(u+128*i,g);
                x.digits[k] = pairs[i].a;
                x.digits[k+1] = pairs[i].b;
                const i64 half = 1ll << (width(k+1)-1);
                spill += pairs[i].b < -half || pairs[i].b >= half;
            }
        }
        previous.swap(current);
    }
    x.surface = std::move(next);
    x.verifyFold();
    const auto actual = canonical(x.digits);
    if (actual != expected) {
        const auto mismatch = std::mismatch(actual.begin(),actual.end(),expected.begin());
        throw std::runtime_error("GMP mismatch at word " + std::to_string(mismatch.first-actual.begin()));
    }
    assert(wrapped != 0);
    auto seconds = [](auto a, auto b) { return std::chrono::duration<double>(b-a).count(); };
    std::cout << "PASS " << (square ? "square" : "product") << " scale=" << Scale
              << " high_alias_pos=" << positive << " high_alias_neg=" << negative
              << " unbalanced_high=" << spill << " wrap=" << wrapped
              << " low64=" << std::hex << actual.front() << std::dec
              << " seconds_GMP=" << seconds(start,ready)
              << " transforms=" << seconds(ready,transformed)
              << " carry_verify=" << seconds(transformed,Clock::now()) << std::endl;
}

} // namespace

int main() {
    Register x(-1, 391), y(1, 57954);
    update<1>(x,y);
    update<3>(y,y);
    update<1>(y,y);
    update<1>(x,y);
}
