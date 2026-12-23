#include "gfn_skip_scale_bridge.h"
#include <cassert>
#include <cstdio>
#include <random>

namespace {
using namespace scale_bridge;
using Digits = std::vector<Big>;
constexpr auto import_scale = Direction::import;
constexpr auto unscale = Direction::unscale;
const Big C = Big(PACKED_D) * PACKED_D << (2*GFN_BASE_SHIFT);
const Big radix = C*C;
const Big limit = radix+(radix>>19)+64002;
const Big scale("1746702055607885223546773885632537967302482011797061633");
const Big unit = Big(1)<<64;
std::mt19937_64 rng(20261221197ULL+GFN_BASE_SHIFT);

Digits panel(U count) {
    Digits digits = {0, -1, 3, radix, -radix, limit, -limit,
                     radix/2, -radix/2, C/2, -C/2, limit-1, 1-limit};
    while (digits.size() < count) {
        Big x = static_cast<unsigned long>(rng());
        for (int i=0; i<2; ++i) x = (x<<64)+static_cast<unsigned long>(rng());
        digits.push_back(x%(2*limit+1)-limit);
    }
    return digits;
}

template<U N>
void seed(Result<N>& input, const Digits& digits) {
    for (U j=0; j<fields; ++j) {
        const U q = narrow[j];
        const Big encoder = inverse(unit, q);
        std::vector<U> panel;
        for (const Big& digit: digits) {
            const Big word = digit*encoder;
            panel.push_back(U(mpz_fdiv_ui(word.get_mpz_t(), q)));
        }
        for (U i=0; i<N; ++i) {
            const U index = (i+211*(i>>10)+173*(i>>14))%digits.size();
            const U word = panel[index];
            input.words[j*N+i] = word && ((i^j^(i>>5))&1) ? word-q : word;
            if (j == 0) input.parity[i] = uint8_t(mpz_odd_p(digits[index].get_mpz_t()));
        }
    }
}

// Reconstruct from the first six planes by CRT, independent of the last-six
// split reconstruction in the bridge. Use full integers only for small N.
template<U N>
Big value(const Result<N>& image, const Big& bound) {
    Big result = 0;
    for (U i=N; i-- > 0;) {
        Big digit = 0;
        for (U j=0; j<6; ++j) {
            const Big part = scale/narrow[j];
            digit += int32_t(image.words[j*N+i])*part*inverse(part, narrow[j]);
        }
        digit *= unit;
        mpz_mod(digit.get_mpz_t(), digit.get_mpz_t(), scale.get_mpz_t());
        if (2*digit > scale) digit -= scale;
        assert(abs(digit) <= bound && image.parity[i] == mpz_odd_p(digit.get_mpz_t()));
        result = radix*result+digit;
    }
    return result;
}

template<U N>
void boundaries(const Result<N>& result, const Big& expected, const Big& modulus) {
    Result<N> next;
    std::vector<uint16_t> draws(N);
    for (auto& draw: draws) draw = uint16_t(4*(rng()%16384)+2);
    int shared[skip_refresh::threads];
    static_assert(skip_export::threads == skip_refresh::threads);
    static_assert(skip_export::stride == skip_refresh::stride);
    for (U block=0; block*skip_refresh::stride<N; ++block)
        for (U lane=0; lane<skip_refresh::threads; ++lane)
            skip_refresh::refresh_lane<N>(result.words.data(), result.parity.data(), draws.data(),
                                          next.words.data(), next.parity.data(), block, lane, shared);
    assert((value(next, limit)-expected)%modulus == 0);
    std::vector<U> wide(12*N);
    std::vector<int8_t> witness(N);
    for (U block=0; block*skip_export::stride<N; ++block)
        for (U lane=0; lane<skip_export::threads; ++lane)
            skip_export::convert_lane<N>(next.words.data(), wide.data(), witness.data(),
                                         block, lane, shared);
    for (U i=0; i<N; ++i)
        assert(skip_export::verify<N>(next.words.data(), next.parity.data(),
                                      wide.data(), witness.data(), i));
}

template<class Function>
void reject(Function function) {
    try { function(); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("missed scale bridge fault");
}

template<U N>
void check() {
    Bridge<N> bridge;
    Big power;
    mpz_pow_ui(power.get_mpz_t(), radix.get_mpz_t(), N);
    const Big modulus = power+1;
    const Big reciprocal = inverse(scale, modulus);
    const Digits samples = panel(128+N);
    Result<N> input;
    for (const auto direction: {import_scale, unscale}) {
        U positive = 0, negative = 0;
        for (U test=0; test<128; ++test) {
            Digits digits(samples.begin()+test, samples.begin()+test+N);
            if (test < 13) digits.assign(N, samples[test]);
            if (test == 13) { digits.assign(N, 0); digits.back() = radix; } // -1 mod M
            if (test == 14) { digits.assign(N, 0); digits[0] = 3; }
            seed(input, digits);
            Big exact = 0;
            for (U i=N; i-- > 0;) exact = radix*exact+digits[i];
            assert(exact == value(input, limit));
            auto output = bridge.convert(input.view(), direction);
            const Big actual = value(output, radix);
            const Big expected = exact*(direction == import_scale ? scale : reciprocal);
            assert((actual-expected)%modulus == 0);
            const Big x = direction == import_scale ? exact : actual;
            const Big y = direction == import_scale ? actual : exact;
            assert(scale*x == y+output.wrap*modulus);
            positive += output.wrap > 0;
            negative += output.wrap < 0;
            boundaries(output, actual, modulus);
            const auto other = direction == import_scale ? unscale : import_scale;
            auto recovered = bridge.convert(output.view(), other);
            assert((value(recovered, radix)-exact)%modulus == 0);
            if (test != 14) continue;
            assert(((scale+1)*x-y)%modulus != 0);
            reject([&]{ bridge.verify(input.view(), output.view(), direction, output.wrap+1); });
            reject([&]{ bridge.verify(input.view(), output.view(), other, output.wrap); });
            output.parity[1] ^= 1;
            reject([&]{ bridge.verify(input.view(), output.view(), direction, output.wrap); });
            output.parity[1] ^= 1;
            output.words[0] ^= 1;
            reject([&]{ bridge.verify(input.view(), output.view(), direction, output.wrap); });
            output.words[0] ^= 1;
            const U last = direction == import_scale ? N-1 : 0;
            input.parity[last] ^= 1;
            reject([&]{ bridge.convert(input.view(), direction); });
            input.parity[last] ^= 1;
            input.words.back() ^= 1;
            reject([&]{ bridge.convert(input.view(), direction); });
            input.words.back() ^= 1;
            auto replay = bridge.convert(input.view(), direction);
            assert(replay.words == output.words && replay.parity == output.parity &&
                   replay.wrap == output.wrap);
        }
        assert(positive && negative);
        std::printf("n=%u %s 128 checks, wrap +/- %u/%u, 6 rejected, replay ok\n",
                    N, direction == import_scale ? "import" : "export", positive, negative);
    }
}

void benchmark() {
    constexpr U n = skip_refresh::size;
    const auto start = Clock::now();
    Bridge<n> bridge;
    std::printf("setup %.3f ms\n",
                std::chrono::duration<double, std::milli>(Clock::now()-start).count());
    Result<n> input;
    seed(input, panel(4096));
    for (const auto direction: {import_scale, unscale}) {
        const auto output = bridge.convert(input.view(), direction);
        std::printf("n=%u %s allocate %.3f prefactor %.3f convert %.3f verify %.3f total %.3f ms\n",
                    n, direction == import_scale ? "import" : "export",
                    output.allocate_ms, output.prefactor_ms, output.convert_ms, output.verify_ms,
                    output.allocate_ms+output.prefactor_ms+output.convert_ms+output.verify_ms);
    }
}
} // namespace

int main(int argc, char** argv) {
    check<2>();
    check<8>();
    check<32>();
    if (argc == 2 && std::string(argv[1]) == "--full") benchmark();
}
