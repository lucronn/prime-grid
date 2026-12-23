// Verify the signed transform, carry, refresh and staging on a common trajectory.
#include <gfn_dither_carry.cuh>
#include <gfn_dither_export.cuh>
#include "gfn_oriented.cuh"
#ifdef GFN_DRAW_GROUP
#include "gfn_draw_expand.cuh"
#endif
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>

void pair_replay_square(uint32_t* data);

namespace {
using namespace dither_carry;
namespace ex = dither_export;
namespace refresh = dither_refresh;
using Z = __int128;
using Image = std::vector<U>;
using Draws = std::vector<uint16_t>;
#ifndef GFN_BASE_SHIFT
#define GFN_BASE_SHIFT 8
#endif
constexpr Z base_value = Z(PACKED_D)<<GFN_BASE_SHIFT;
constexpr Z C = base_value*base_value;
static_assert(C%4 == 0 && C == ex::C);
static_assert(size == oriented::n && size == refresh::size);

// Multiply by 1+X+...+X^(n-1) in Z[X]/(X^n+1) via one prefix sum.
// The array remains small even for the fourth power at n=2^21.
struct Reference {
    std::vector<Z> coefficients;
    int exponent = 1;

    explicit Reference(int n): coefficients(n,1) {}

    void multiply_series() {
        Z total = 0, prefix = 0;
        for (Z a : coefficients) total += a;
        for (Z& a : coefficients) {
            prefix += a;
            a = 2*prefix-total;
        }
        ++exponent;
    }

    Z at(int i) const {
        return i<0 ? -coefficients[coefficients.size()+i] : coefficients[i];
    }

    // Factor one X out of the nonconstant terms of (1+X/2)^exponent.
    Z numerator(int i) const {
        if (exponent==1) return 8*at(i);
        if (exponent==2) return 16*at(i)+4*at(i-1);
        assert(exponent==4);
        return 32*at(i)+24*at(i-1)+8*at(i-2)+at(i-3);
    }

    template<class Consumer>
    void stream(Consumer consume) const {
        const int n = int(coefficients.size());
        const int scale = exponent==1 ? 1 : exponent==2 ? 3 : 9;
        // Keep +C/2 at a tie. The exporter chooses -C/2, so the initial
        // state exercises a nonzero connecting carry through the wrap.
        Z incoming = -((scale*numerator(n-1)+7)>>4);
        for (int i=0; i<n; ++i) {
            const Z a = scale*numerator(i);
            const Z outgoing = (a+7)>>4;
            // C may be only 4 mod 16. Keep the fractional part of the
            // high limb as an exact integer multiple of C/4 in the low limb.
            const Z quarters = (a-16*outgoing)*(C/4);
            Z high = (quarters+1)>>2;
            Z low = scale*at(i)+incoming+(quarters-4*high)*(C/4);
            const Z adjust = int(low>=C/2)-int(low< -C/2);
            low -= adjust*C;
            high += adjust;
            assert(-C/2 <= low && low < C/2 && -C/2 < high && high <= C/2);
            consume(2*i,low);
            consume(2*i+1,high);
            incoming = outgoing;
        }
    }
};

mpz_class integer(Z x) {
    mpz_class result;
    const Z magnitude = x < 0 ? -x : x;
    mpz_import(result.get_mpz_t(),1,1,sizeof(Z),0,0,&magnitude);
    return x < 0 ? -result : result;
}

void small_check() {
    const mpz_class radix = integer(C);
    const mpz_class base = radix*radix;
    for (int n : {4,5,8,16,32}) {
        Reference ref(n);
        mpz_class modulus;
        mpz_pow_ui(modulus.get_mpz_t(),base.get_mpz_t(),n);
        ++modulus;
        mpz_class exact = (base/2+1)*((modulus-2)/(base-1));
        for (int exponent : {1,2,4}) {
            while (ref.exponent<exponent) ref.multiply_series();
            if (exponent>1) exact = (exact*exact*(exponent==2 ? 3 : 1))%modulus;
            mpz_class actual = 0, power = 1;
            ref.stream([&](int, Z x) {
                actual += power*integer(x);
                power *= radix;
            });
            assert((actual-exact)%modulus == 0);
        }
    }
}

Image initial() {
    Image state(fields*size);
    const mpz_class c = integer(C);
    const mpz_class digit = c*c/2+1;
    for (int j=0; j<fields; ++j) {
        const mpz_class q = oriented::primes[j];
        const mpz_class square = mpz_class(1)<<64;
        mpz_class inverse;
        assert(mpz_invert(inverse.get_mpz_t(),square.get_mpz_t(),q.get_mpz_t()));
        const mpz_class word = (digit*inverse)%q;
        std::fill_n(state.data()+j*size,size,U(word.get_ui()));
    }
    return state;
}

void refresh_image(Image& state, Draws& draws, std::mt19937& rng) {
#ifdef GFN_DRAW_GROUP
    static_assert(draw_expand::size == size);
    Draws seed(draw_expand::Layout<GFN_DRAW_GROUP>::seed_words);
    for (auto& u : seed) u = uint16_t(rng());
    draw_expand::expand_host<GFN_DRAW_GROUP>(seed.data(), draws.data());
#else
    for (auto& u : draws) u = uint16_t(rng());
    draws.front() = 0;
    draws.back() = 65535;
#endif
    Image output(fields*size);
    S shared[refresh::threads];
    for (U block=0; block*refresh::stride<size; ++block)
        for (U lane=0; lane<refresh::threads; ++lane)
            refresh::refresh_lane<size>(state.data(),nullptr,draws.data(),output.data(),
                                         nullptr,block,lane,shared);
    state.swap(output);
}

template<int Multiplier>
void step(Image& state, const Draws& draws) {
    pair_replay_square(state.data());
    Image output(fields*size);
    std::array<Lift,threads> weights;
    std::array<Slope,threads> slopes;
    std::array<Quotient,threads> z;
    for (U start=0; start<size; start+=payload) {
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+lane-2)&(size-1);
            slopes[lane] = lift<true,Multiplier>(state.data(),nullptr,size,i,weights[lane]);
        }
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+lane-2)&(size-1);
            z[lane] = quotient<true,Multiplier>(weights[lane],slopes[lane ? lane-1 : 0],
                                                i,draws[i]);
        }
        for (U lane=2; lane<threads && start+lane-2<size; ++lane)
            emit<Multiplier>(weights[lane],z[lane],z[lane-1],output.data(),
                             nullptr,size,start+lane-2);
    }
    state.swap(output);
}

// If two balanced limb sequences agree modulo C^(2n)+1 the connecting
// carries are at most one. The last carry returns with opposite sign.
bool same_value(const Image& wide, const Reference& ref, bool negate_wrap) {
    int first = 0, incoming = 0;
    bool valid = true;
    ref.stream([&](int j, Z expected) {
        Z actual;
        if (!ex::read_wide<size>(wide.data()+j,actual)) {
            valid = false;
            return;
        }
        const Z delta = actual-expected;
        const int outgoing = int(delta>C/2)-int(delta< -C/2);
        if (!j) {
            const Z initial = C*outgoing-delta;
            if (initial < -1 || initial > 1) valid = false;
            else first = incoming = int(initial);
        }
        if (delta != C*outgoing-incoming) valid = false;
        // Use the decoder only to suggest a carry. Compare all six staged
        // words directly to the independent series plus that carry.
        const Z predicted = expected+C*outgoing-incoming;
        for (int field=0; field<6; ++field) {
            const U q = ex::wide[field];
            const I residue = I(predicted%q);
            if (wide[2*size*field+j]!=U(residue<0 ? residue+q : residue)) valid = false;
        }
        incoming = outgoing;
    });
    return valid && incoming == (negate_wrap ? -first : first);
}

int verify(Image& state, const Reference& ref) {
    Image wide(12*size);
    std::vector<int8_t> witness(size);
    int shared[ex::threads];
    for (U block=0; block*ex::stride<size; ++block)
        for (U lane=0; lane<ex::threads; ++lane)
            ex::convert_lane<size>(state.data(),wide.data(),witness.data(),block,lane,shared);
    auto valid = [&](U i) {
        return ex::verify<size>(state.data(),nullptr,wide.data(),witness.data(),i);
    };
    for (U i=0; i<size; ++i) assert(valid(i));
    assert(same_value(wide,ref,true));
    state.back() ^= 1;
    assert(!valid(size-1));
    state.back() ^= 1;
    wide.back() ^= 1;
    assert(!valid(size-1));
    wide.back() ^= 1;
    const auto last = witness.back();
    witness.back() = last == 0 ? 1 : 0;
    assert(!valid(0) && !valid(size-1));
    witness.back() = last;
    assert(valid(0) && valid(size-1));
    return !same_value(wide,ref,false);
}
} // namespace

int main() {
    small_check();
    Reference ref(size);
    auto state = initial();
    std::mt19937 rng(U(PACKED_D));
    Draws draws(size);
    int wraps = verify(state,ref);
    refresh_image(state,draws,rng);
    wraps += verify(state,ref);
    step<3>(state,draws);
    ref.multiply_series();
    wraps += verify(state,ref);
    constexpr bool redraw = base_value < (Z(3400000000u)<<8);
    if (redraw) {
        refresh_image(state,draws,rng);
        wraps += verify(state,ref);
    }
    step<1>(state,draws);
    ref.multiply_series();
    ref.multiply_series();
    wraps += verify(state,ref);
    assert(wraps>0);
    std::cout << "D " << PACKED_D << " checked boundaries " << (4+int(redraw))
              << " detected positive wraps " << wraps << '\n';
}
