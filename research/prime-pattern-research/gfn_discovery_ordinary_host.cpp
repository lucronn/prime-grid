// Host replay of the exact device carry, with raw GMP coefficients and
// direct powers at every transition of the short-ring holdout schedule.
#include "ordinary_transform.hpp"
#include "gfn_discovery_ordinary_carry.cuh"
#include "parity_schedule.h"
#include <gmpxx.h>
#include <array>
#include <iostream>

namespace {
using namespace ordinary_constants;
namespace carry = ordinary_carry;
using Big = mpz_class;
constexpr int n = 32;
using Digits = std::array<Big,n>;
using Stage = std::array<carry::I,n*carry::stride>;
const Big base_value(radix);

Big value(const Digits& digits) {
    Big x = 0;
    for (int i=n; i--;) x = base_value*x+digits[i];
    return x;
}

U residue(const Big& x, U q) {
    return U(mpz_fdiv_ui(x.get_mpz_t(),q));
}

Big piece(const Stage& s, int group, int i) {
    Big v = 0;
    for (int k=carry::limbs; k--;)
        v = (v<<27)+long(s[(group*carry::limbs+k)*n+i]);
    return v;
}

Digits check_carry(const Digits& raw, Image& data, U factor) {
    Stage scratch{};
    Digits low, middle, high, result;
    for (int i=0; i<n; ++i) {
        carry::split(data.data(),scratch.data(),n,i,factor);
        low[i] = piece(scratch,0,i);
        middle[i] = piece(scratch,1,i);
        high[i] = long(scratch[2*carry::limbs*n+i]);
        assert(100*abs(low[i]) < 51*base_value && 100*abs(middle[i]) < 51*base_value);
        assert(abs(high[i]) < (Big(1)<<42));
        assert(low[i]+base_value*(middle[i]+base_value*high[i])==factor*raw[i]);
    }
    for (int i=0; i<n; ++i) {
        carry::join(scratch.data(),data.data(),n,i);
        result[i] = low[i]+(i ? 1 : -1)*middle[(i+n-1)%n]+(i<2 ? -1 : 1)*high[(i+n-2)%n];
        assert(abs(result[i])<=2*base_value);
        for (int j=0; j<12; ++j)
            assert(data[j*n+i]==residue(result[i],primes[j]));
    }
    return result;
}

void extreme() {
    gmp_randclass rng(gmp_randinit_default);
    rng.seed(20261221);
    const Big bound = 4*length*base_value*base_value;
    for (int pass=0; pass<128; ++pass) {
        Digits raw;
        for (auto& x : raw) x = rng.get_z_range(2*bound+1)-bound;
        raw[0] = -bound;
        raw[1] = bound;
        raw[2] = 0;
        raw[n-2] = (base_value/2)*base_value+pass-64;
        raw[n-1] = -base_value/2+pass-64;
        for (U factor : {1u,3u}) {
            Image data(12*n);
            for (int j=0; j<12; ++j)
                for (int i=0; i<n; ++i) data[j*n+i] = residue(raw[i],primes[j]);
            check_carry(raw,data,factor);
        }
    }
    std::puts("8192 full-coefficient checks including extremes, half ties and both wrap edges");
}

void chain() {
    std::array<Roots<n>,12> roots{};
    Image data(12*n);
    for (int j=0; j<12; ++j) {
        roots[j].prepare(primes[j]);
        data[j*n] = 3;
    }
    Big modulus;
    mpz_pow_ui(modulus.get_mpz_t(),base_value.get_mpz_t(),n);
    ++modulus;
    Digits digits{};
    digits[0] = 3;
    const auto step = [&](U factor) {
        Digits raw{};
        for (int i=0; i<n; ++i)
            for (int k=0; k<n; ++k)
                raw[(i+k)%n] += (i+k<n ? 1 : -1)*digits[i]*digits[k];
        for (int j=0; j<12; ++j) {
            auto first = data.begin()+j*n;
            const Image out = transform(roots[j],Image(first,first+n));
            for (int i=0; i<n; ++i) assert(out[i]==residue(raw[i],primes[j]));
            std::copy(out.begin(),out.end(),first);
        }
        digits = check_carry(raw,data,factor);
    };
    const auto verify = [&](const Big& exponent) {
        Big expected, three = 3;
        mpz_powm(expected.get_mpz_t(),three.get_mpz_t(),exponent.get_mpz_t(),modulus.get_mpz_t());
        const Big delta = value(digits)-expected;
        assert(delta%modulus==0);
    };
    for (int i=1; i<=28; ++i) step(exponent_bits[i]=='1' ? 3 : 1);
    const Big prefix = 0x1999FB1F;
    verify(prefix);
    const auto warm = data;
    const auto initial = digits;
    for (int i=29; i<425; ++i) step(exponent_bits[i]=='1' ? 3 : 1);
    verify(Big(std::string(exponent_bits,425),2));
    data = warm;
    digits = initial;
    for (int i=0; i<384; ++i) step(1);
    verify(prefix<<384);
    std::puts("808 transitions at n=32, 310272 independently checked residues, three direct powers");
}
} // namespace

int main() {
    extreme();
    chain();
}
