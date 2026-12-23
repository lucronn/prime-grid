// Exercise the staged boundary code on full-size matched digits and wrong checkpoints.
#include <gfn_pair_export.cuh>
#include <gfn_skip_export.cuh>
#include <gfn_skip_bridge.cuh>
#include <cassert>
#include <cstdio>
#include <vector>

namespace {
using U = uint32_t;
using S = int32_t;
using W = uint64_t;
constexpr U n = skip_refresh::size;
constexpr U samples = 4096;
constexpr int fields = skip_refresh::fields;
static_assert(n == pair_refresh::size && n == skip_bridge::size && fields == 11);
static_assert(pair_export::C == skip_export::C);

struct Digit {
    U source[fields];
    U converted[fields];
    U residual[fields];
    U draw;
    S outgoing;
    U parity;
};

U index_of(U i) {
    if (i == n-1) return samples-1;
    return (i + 211*(i>>10) + 173*(i>>14)) % samples;
}

template<class Convert>
void export_all(Convert convert) {
    static_assert(pair_export::threads == skip_export::threads);
    static_assert(pair_export::stride == skip_export::stride);
    int shared[skip_export::threads];
    for (U block=0; block*skip_export::stride<n; ++block)
        for (U lane=0; lane<skip_export::threads; ++lane)
            convert(block,lane,shared);
}

void run() {
    std::vector<Digit> digits(samples);
    static_assert(sizeof(Digit) == (3*fields+3)*4);
    assert(std::fread(digits.data(),sizeof(Digit),samples,stdin) == samples);
    assert(std::getchar() == EOF && digits.back().outgoing == 1);
    std::vector<U> original(fields*n), revised(fields*n), wide(12*n);
    std::vector<int8_t> witness(n);
    std::vector<uint16_t> draws(n);
    std::vector<uint8_t> parity(n,2), next(n,2);
    for (U i=0; i<n; ++i) {
        const auto& digit = digits[index_of(i)];
        draws[i] = uint16_t(digit.draw);
        for (int j=0; j<fields; ++j) {
            const U word = digit.source[j];
            const bool negative = ((i>>5)^i^j)&1;
            original[j*n+i] = negative && word ? word-pair_export::narrow[j] : word;
        }
    }

    export_all([&](U block, U lane, int* shared) {
        pair_export::convert_lane<n>(original.data(),wide.data(),witness.data(),block,lane,shared);
    });
    const auto valid_old = [&](U i) {
        return pair_export::verify<n>(original.data(),nullptr,wide.data(),witness.data(),i);
    };
    const auto valid_new = [&](U i) {
        return skip_export::verify<n>(revised.data(),parity.data(),wide.data(),witness.data(),i);
    };
    for (U i=0; i<n; ++i) assert(valid_old(i));
    for (U i=0; i<n; ++i) {
        skip_bridge::convert_lane<n>(original.data(),revised.data(),parity.data(),i);
        assert(valid_new(i));
        const auto& digit = digits[index_of(i)];
        assert(parity[i] == digit.parity);
        for (int j=0; j<fields; ++j) {
            const U q = skip_export::narrow[j];
            assert((int64_t(S(revised[j*n+i]))+q)%q == digit.converted[j]);
        }
    }

    // A corrupt unused source plane cannot be detected by the bridge alone.
    for (int j=0; j<fields; ++j) {
        const U i = U(j)*(n-1)/(fields-1);
        original[j*n+i] ^= 1;
        assert(!valid_old(i));
        original[j*n+i] ^= 1;
        assert(valid_old(i));
        revised[j*n+i] ^= 1;
        assert(!valid_new(i));
        revised[j*n+i] ^= 1;
        parity[i] ^= 1;
        assert(!valid_new(i));
        parity[i] ^= 1;
        assert(valid_new(i));
    }
    assert(witness.back()==1);
    witness.back() = -1;
    assert(!valid_old(0) && !valid_new(0) && !valid_old(n-1) && !valid_new(n-1));
    witness.back() = 1;
    wide.back() ^= 1;
    assert(!valid_new(n-1) && !valid_old(n-1));
    wide.back() ^= 1;
    assert(valid_old(0) && valid_new(0) && valid_old(n-1) && valid_new(n-1));

    // Reuse the old storage only after validating the entire conversion.
    S shared[skip_refresh::threads];
    for (U block=0; block*skip_refresh::stride<n; ++block)
        for (U lane=0; lane<skip_refresh::threads; ++lane)
            skip_refresh::refresh_lane<n>(revised.data(),parity.data(),draws.data(),original.data(),
                                          next.data(),block,lane,shared);
    revised.swap(original);
    parity.swap(next);
    export_all([&](U block, U lane, int* scratch) {
        skip_export::convert_lane<n>(revised.data(),wide.data(),witness.data(),block,lane,scratch);
    });
    U stale = 0;
    for (U i=0; i<n; ++i) {
        const auto& digit = digits[index_of(i)];
        const S incoming = i ? digits[index_of(i-1)].outgoing : -digits.back().outgoing;
        assert(valid_new(i));
        assert(parity[i] == (digit.parity^(U(incoming)&1)));
        stale += next[i] != parity[i];
        for (int j=0; j<fields; ++j) {
            const U q = skip_export::narrow[j];
            const W word = W(int64_t(S(revised[j*n+i]))+q);
            const W unscale = (W(1)<<32)%q;
            const W actual = (word*unscale%q)*unscale%q;
            const int64_t expected = int64_t(digit.residual[j])+incoming+q;
            assert(actual == W(expected%q));
        }
    }
    assert(stale && !skip_export::verify<n>(revised.data(),next.data(),wide.data(),witness.data(),0));
    std::printf("Converted and refreshed %u digits, %u words each, stale parity mismatches %u\n",
                n,n*fields,stale);
}
} // namespace

int main() {
    run();
}
