// Exercise the carry functions with the exact two-halo block layout on the host.
#include "gfn_dither_carry.cuh"
#include "gfn_dither_boundary.h"
#include "gfn_dither_ntt.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#ifdef DITHER_COMBINED
#include "gfn_dither_export.cuh"
void dither_replay_square(uint32_t*);
bool verify_equivalent(const uint32_t*,const uint32_t*,const uint8_t*);
bool dither_equivalent(const uint32_t*,const uint8_t*,const uint32_t*,const uint8_t*);
#endif

namespace {
using namespace dither_carry;
using Z = mpz_class;
using dither_boundary::encode;
using dither_boundary::decode;

struct Image {
    U n;
    std::vector<U> words;
    std::vector<uint8_t> parity;

    explicit Image(U count) : n(count), words(fields*n), parity(n) {}
    bool operator==(const Image& other) const {
        return words == other.words && parity == other.parity;
    }
};

const Z base = (Z(PACKED_D)<<8)*(Z(PACKED_D)<<8)*(Z(PACKED_D)<<8)*(Z(PACKED_D)<<8);
const auto& primes = dither_boundary::fields;
std::mt19937 random_word(2026122119);

U mod(const Z& x, U q) {
    return U(mpz_fdiv_ui(x.get_mpz_t(),q));
}

std::vector<uint16_t> table(U n) {
    std::vector<uint16_t> draws(n);
    for (auto& u : draws) u = uint16_t(random_word());
    draws.front() = 0;
    draws.back() = 65535;
    return draws;
}

template<bool Paired, int A>
Image block_replay(const Image& input, const std::vector<uint16_t>& draws) {
    const U n = input.n;
    Image result(n);
    std::array<Lift,threads> x;
    std::array<Slope,threads> slopes;
    std::array<Quotient,threads> z;
    for (U start=0; start<n; start+=payload) {
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+lane-2)&(n-1);
            slopes[lane] = lift<Paired,A>(input.words.data(),input.parity.data(),n,i,x[lane]);
        }
        for (U lane=0; lane<threads; ++lane) {
            const U i = (start+lane-2)&(n-1);
            z[lane] = quotient<Paired,A>(x[lane],slopes[lane ? lane-1 : 0],i,draws[i]);
        }
        for (U lane=2; lane<threads && start+lane-2<n; ++lane)
            emit<A>(x[lane],z[lane],z[lane-1],result.words.data(),
                    result.parity.data(),n,start+lane-2);
    }
    return result;
}

template<int A>
Image both(const Image& input, const std::vector<uint16_t>& draws) {
    Image result = block_replay<true,A>(input,draws);
    assert((result == block_replay<false,A>(input,draws)));
    return result;
}

U factor(U q, int exponent) {
    const U r = U((W(1)<<32)%q);
    const U inverse = dither_ntt::detail::power(r,q-2,q);
    return U(W(size/2)*dither_ntt::detail::power(inverse,exponent,q)%q);
}

// Use the correct physical inverse scale even at reduced transform lengths.
void powers(int level) {
    const U n = 1u<<level;
    const auto draws = table(n);
    Z modulus;
    mpz_pow_ui(modulus.get_mpz_t(),base.get_mpz_t(),n);
    ++modulus;
    for (const Z& seed : std::array<Z,3>{-1,3,(modulus-2)/(base-1)*(base/2)}) {
        Image state(n);
        encode(seed,PACKED_D,n,draws.data(),state.words.data(),state.parity.data());
        Z exact = seed;
        for (int step=0; step<12; ++step) {
            for (int j=0; j<fields; ++j) {
                const U q = primes[j];
                U* words = state.words.data()+n*j;
                dither_ntt::square(words,q,level);
                const W scale = factor(q,1);
                for (U i=0; i<n; ++i) words[i] = U(scale*words[i]%q);
            }
            const bool triple = ((step+1)&2) != 0;
            state = triple ? both<3>(state,draws) : both<1>(state,draws);
            exact = (exact*exact*(triple ? 3 : 1))%modulus;
            assert(decode(PACKED_D,n,state.words.data(),state.parity.data()) == exact);
        }
    }
}

// Synthesize coefficients throughout the lift guard. The odd slots must
// be even, and the even slots determine the two input diagonal parities.
template<int A>
void extreme() {
    constexpr U n = 4096;
    Z product = 1;
    for (U q : primes) product *= q;
    const Z limit = 19*product/20;
    const auto draws = table(n);
    Image src(n);
    std::vector<Z> coeff(n), carry(n);
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(2026122110+A);
    for (U i=0; i<n; ++i) {
        Z& c = coeff[i];
        c = rng.get_z_range(2*limit+1)-limit;
        if (i%32 == 0) c = limit;
        if (i%32 == 1) c = -limit;
        if (i%32 == 2) c = 0;
        if (i%32 == 3) c = product/2;
        if (i&1) c -= mpz_odd_p(c.get_mpz_t()) ? mpz_sgn(c.get_mpz_t()) : 0;
        else src.parity[i/2] = mod(c,2);
        for (int j=0; j<fields; ++j)
            src.words[j*n+i] = mod(c*factor(primes[j],5),primes[j]);
    }
    const Image actual = both<A>(src,draws);
    const Z denominator = (base*base)<<16;
    for (U i=0; i<n; ++i) {
        const Z prev = i ? coeff[i-1] : -coeff.back();
        const Z numerator = (A*(coeff[i]*base+prev)<<16)+draws[i]*base*base;
        Z& z = carry[i];
        mpz_fdiv_q(z.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
        // Determine the chosen rounding only. Check its value independently.
        Lift x;
        const U before = (i+n-1)%n;
        const auto slope = lift<true,A>(src.words.data(),src.parity.data(),n,before,x);
        lift<true,A>(src.words.data(),src.parity.data(),n,i,x);
        const auto chosen = quotient<true,A>(x,slope,i,draws[i]);
        const U residue = mod((Z(chosen.z[0])<<32)-z,primes[0]);
        assert(residue == 0 || residue == 1 || residue == primes[0]-1);
        z += residue == primes[0]-1 ? -1 : int(residue);
        const Z error = (numerator-z*denominator)<<19;
        assert(-denominator < error && error < (denominator<<19)+denominator);
        assert(mod(z,2) == chosen.parity);
        for (int j=0; j<fields; ++j)
            assert(mod((Z(chosen.z[j])<<32)-z,primes[j]) == 0);
    }
    for (U i=0; i<n; ++i) {
        const Z prev = i ? carry[i-1] : -carry.back();
        const Z digit = A*coeff[i]+prev-base*carry[i];
        assert(actual.parity[i] == mod(digit,2));
        for (int j=0; j<fields; ++j) {
            const U word = actual.words[j*n+i];
            assert(word<primes[j] && mod((Z(word)<<64)-digit,primes[j]) == 0);
        }
    }
    src.parity[0] ^= 1;
    assert(!(both<A>(src,draws) == actual));
    src.parity[0] ^= 1;
    src.words[0] = mod(coeff[0],primes[0]);
    assert(!(both<A>(src,draws) == actual));
    Lift x, last;
    const auto end = lift<true,A>(src.words.data(),src.parity.data(),n,n-1,last);
    src.words[0] = mod(coeff[0]*factor(primes[0],5),primes[0]);
    lift<true,A>(src.words.data(),src.parity.data(),n,0,x);
    const auto wrap = quotient<true,A>(x,end,0,draws[0]);
    const auto wrong = quotient<true,A>(x,end,1,draws[0]);
    assert(wrap.z[0] != wrong.z[0]);
}

#ifdef DITHER_COMBINED
using Wide = __int128;
constexpr Wide half_base = Wide(PACKED_D)*PACKED_D*(1<<16);
constexpr U old_primes[] = {998244353,985661441,943718401,935329793,918552577,897581057};

// Ordinary convolution of the affine sequence a+bi with itself up to k.
Wide affine(Wide a, int b, Wide k) {
    return (k+1)*a*(a+b*k)+b*b*(k-1)*k*(k+1)/6;
}

Wide fourth(int i) {
    return 9*(affine(2-int(size),2,i)-affine(size,-2,int(size)-2-i));
}

struct Reference {
    std::vector<U> words = std::vector<U>(12*size);
    std::vector<uint8_t> bits = std::vector<uint8_t>(2*size);

    void set(int i, Wide x) {
        assert(x >= -half_base/2 && x <= half_base/2);
        bits[i] = U(x)&1;
        for (int j=0; j<6; ++j) {
            const U q = old_primes[j];
            const I r = I(x%q);
            words[2*size*j+i] = U(r<0 ? r+q : r);
        }
    }

    // Write each coefficient as low + C*high, C^2=B, in the six-field image.
    void build(int stage) {
        for (int i=0; i<int(size); ++i) {
            const auto shifted = [i,stage](int distance) {
                const int j = (i-distance+size)&(size-1);
                const Wide value = stage == 1 ? 3*(2*j+2-int(size)) : fourth(j);
                return i < distance ? -value : value;
            };
            Wide low = 1, high = half_base/2;
            if (stage == 1) {
                // 3*(1+B/2)^2 = 3*(1+B+B^2/4). Half ties round toward zero.
                low = shifted(0)+shifted(1)+shifted(2)/4;
                high = (shifted(1)%4)*(half_base/4);
            } else if (stage == 2) {
                const auto rounded = [](Wide x) { return x<0 ? (x-7)/16 : (x+7)/16; };
                low = shifted(0)+2*shifted(1)+3*shifted(2)/2+shifted(3)/2+rounded(shifted(4));
                const Wide tail = shifted(3);
                high = (tail-16*rounded(tail))*(half_base/16);
            }
            set(2*i,low);
            set(2*i+1,high);
        }
    }

    bool matches(const Image& state) const {
        if (!dither_equivalent(words.data(),bits.data(),state.words.data(),state.parity.data()))
            return false;
        namespace ex = dither_export;
        std::vector<U> wide(12*size);
        std::vector<int8_t> witness(size);
        int shared[ex::threads];
        for (U block=0; block*ex::stride<size; ++block)
            for (U lane=0; lane<ex::threads; ++lane)
                ex::convert_lane<size>(state.words.data(),wide.data(),witness.data(),block,lane,shared);
        for (U i=0; i<size; ++i)
            if (!ex::verify<size>(state.words.data(),state.parity.data(),wide.data(),witness.data(),i))
                return false;
        return verify_equivalent(wide.data(),words.data(),bits.data());
    }
};

Image refreshed(const Image& state, const std::vector<uint16_t>& draws) {
    Image output(size);
    S shared[dither_refresh::threads];
    for (U block=0; block*dither_refresh::stride<size; ++block)
        for (U lane=0; lane<dither_refresh::threads; ++lane)
            dither_refresh::refresh_lane<size>(state.words.data(),state.parity.data(),draws.data(),
                output.words.data(),output.parity.data(),block,lane,shared);
    return output;
}

void connected() {
    Reference reference;
    reference.build(0);
    Image state(size);
    std::fill(state.parity.begin(),state.parity.end(),1);
    for (int j=0; j<fields; ++j) {
        const U word = dither_boundary::detail::field_word(base/2+1,j,dither_boundary::detail::basis());
        std::fill_n(state.words.data()+j*size,size,word);
    }
    assert(reference.matches(state));
    auto draws = table(size);
    state = refreshed(state,draws);
    assert(reference.matches(state));
    constexpr bool first_paired = PACKED_D > 3400000000u;
    dither_replay_square(state.words.data());
    state = block_replay<first_paired,3>(state,draws);
    reference.build(1);
    assert(reference.matches(state));
    if (!first_paired) {
        draws = table(size);
        state = refreshed(state,draws);
        assert(reference.matches(state));
    }
    dither_replay_square(state.words.data());
    state = block_replay<!first_paired,1>(state,draws);
    reference.build(2);
    assert(reference.matches(state));
    state.words.back() ^= 1;
    assert(!reference.matches(state));
    state.words.back() ^= 1;
    state.parity.front() ^= 1;
    assert(!reference.matches(state));
    std::cout << "D " << PACKED_D << " connected square, fourth power and wide exports matched, refreshes "
              << (first_paired ? 1 : 2) << '\n';
}
#endif
} // namespace

int main() {
    extreme<1>();
    extreme<3>();
    for (int level : {1,3,5,8,9,10}) powers(level);
    std::cout << "D " << PACKED_D << " passed 8192 lift cases and 216 repeated power steps\n";
#ifdef DITHER_COMBINED
    connected();
#endif
}
