#pragma once

// The first carry is GMP-checked. Sample its next square before either
// forward transform and compare with the actual cooperative handoff.
namespace chain {
using namespace dither_carry;
constexpr int n = size;
constexpr int offsets[] = {0, payload-1, payload, n/2, n-2, n-1};

// Evaluate the first exact output at B = 2^384. Each coefficient of
// its ordinary square is below n*2^320, so balanced slots are unique.
class PackedSquare {
    using Big = scale_oracle::Big;
    static_assert(GMP_NUMB_BITS == 64 && n == (1<<21));
    static constexpr int width = 6;
    const Big base = Big(1) << (width*64);
    Big input, product;
    mp_limb_t* buffer = mpz_limbs_write(input.get_mpz_t(),width*n);
    int count = 0;
    bool borrow = false;

    Big ordinary(int i) const {
        mp_limb_t word[width];
        for (int k=0; k<width; ++k)
            word[k] = mpz_getlimbn(product.get_mpz_t(),width*i+k);
        Big result;
        mpz_import(result.get_mpz_t(),width,-1,sizeof(mp_limb_t),0,0,word);
        // The sign of the preceding slot records the borrow into this one.
        if (i && (mpz_getlimbn(product.get_mpz_t(),width*i-1)>>63)) ++result;
        if (word[width-1]>>63) result -= base;
        return result;
    }

public:
    void save(int i, const Big& digit) {
        assert(i==count && i<n && abs(digit)<(Big(1)<<160));
        Big word = digit-int(borrow);
        borrow = word<0;
        if (borrow) word += base;
        auto* slot = buffer+width*i;
        std::fill_n(slot,width,0);
        mpz_export(slot,nullptr,-1,sizeof(mp_limb_t),0,0,word.get_mpz_t());
        ++count;
    }

    void verify(int multiplier, const std::vector<U>& inverse, const std::vector<U>& output,
                const std::vector<uint8_t>& bits, const std::vector<uint16_t>& draws,
                const std::vector<uint8_t>& input_bits) {
        assert(count==n && buffer);
        // Negate a negative packed integer in place. Squaring discards the sign.
        if (borrow) mpn_neg(buffer,buffer,width*n);
        mpz_limbs_finish(input.get_mpz_t(),width*n);
        buffer = nullptr;
        mpz_mul(product.get_mpz_t(),input.get_mpz_t(),input.get_mpz_t());
        Big().swap(input);
        assert(ordinary(2*n-1)==0);
        scale_oracle::Check test(GFN_BASE_SHIFT,multiplier,inverse.data(),output.data(),
                                 bits.data(),draws.data());
        const Big modulus = test.fixture.first*test.fixture.second;
        Big peak = 0, k, prior, d;
        const auto parity = [&](int i) {
            if (i & 1) return 0;
            return input_bits[i/2]^input_bits[i/2+n/2];
        };
        const auto correction = [&](int i) {
            const Big c = ordinary(i)-ordinary(i+n);
            if (mpz_odd_p(c.get_mpz_t()) != parity(i)) scale_oracle::reject("square parity",i);
            if (abs(c)>peak) peak = abs(c);
            test.lift(k,i);
            test.digit(d,i,c,k,prior);
            return test.correction(i,d,k,parity((i+1)%n));
        };
        test.lift(prior,n-2);
        const long last = correction(n-1);
        long previous = -last;
        prior = -k;
        test.adjacent = 0;
        for (int i=0; i<n; ++i) {
            const long h = correction(i);
            test.check_output(i,d,previous,h);
            previous = h;
            prior.swap(k);
        }
        assert(previous==last && 1000*peak<=995*modulus);
        const Big ppm = (1000000*peak+modulus-1)/modulus;
        std::cout << "Exact second square coefficients " << n << ", peak ceiling ppm "
                  << ppm << ", adjacent floors " << test.adjacent << std::endl;
    }
};

struct Samples {
    I residues[fields][std::size(offsets)]{};

    void square(const std::vector<U>& input) {
        const scale_oracle::Fixture fixture(GFN_BASE_SHIFT);
        for (int j=0; j<fields; ++j) {
            const U* row = input.data()+j*n;
            const I q = scale_oracle::primes[j];
            // Each input is e/R^2. Undo both factors after convolution.
            const I decode = scale_oracle::inverse(fixture.encode[j],q);
            const I scale = decode*decode%q;
            for (size_t k=0; k<std::size(offsets); ++k) {
                const int i = offsets[k];
                // At most 2^21 products of signed 32-bit words.
                __int128 sum = 0;
                for (int t=0; t<=i; ++t) sum += I(S(row[t]))*S(row[i-t]);
                for (int t=i+1; t<n; ++t) sum -= I(S(row[t]))*S(row[n+i-t]);
                residues[j][k] = ((I(sum%q)+q)%q)*scale%q;
            }
        }
    }

    void verify(const std::vector<U>& inverse) const {
        const scale_oracle::Fixture fixture(GFN_BASE_SHIFT);
        for (int j=0; j<fields; ++j) {
            const U* row = inverse.data()+j*n;
            const I q = scale_oracle::primes[j];
            const I radix = scale_oracle::residue(fixture.radix,q);
            const I factor = j<6 ? scale_oracle::residue(fixture.cofactor[j],q)
                                 : scale_oracle::inverse(fixture.tail[j],q);
            for (size_t k=0; k<std::size(offsets); ++k) {
                const int i = offsets[k];
                const I previous = i ? I(S(row[i-1])) : -I(S(row[n-1]));
                const auto decode = [&](U word) {
                    const I value = j<6 ? radix*S(word)-previous : I(S(word));
                    return ((value%q+q)%q)*factor%q;
                };
                assert(decode(row[i])==residues[j][k]);
                assert(decode(row[i]^1u)!=residues[j][k]);
            }
        }
    }
};

template<int A>
void check(const reference::Bank* roots, std::vector<U>& grid, std::vector<U>& ordinary,
           const std::vector<uint8_t>& parity, const std::vector<uint8_t>& old_parity,
           const std::vector<uint16_t>& draws, std::vector<U>& output, const Samples& samples,
           PackedSquare& exact) {
    constexpr int multiplier = A==1 ? 3 : 1;
    int inverse_changes = 0;
    for (int j=0; j<fields; ++j) {
        U* actual = grid.data()+j*n;
        U* baseline = ordinary.data()+j*n;
        reference::finish_square(actual,roots+j);
        reference::finish_square(baseline,roots+j);
        const I q = scale_oracle::primes[j];
        inverse_changes += reference::aliases(baseline,actual,n,q);
        for (int i=0; i<n; ++i) {
            assert(4*std::abs(I(S(actual[i])))<=3*q);
            assert(4*std::abs(I(S(baseline[i])))<=3*q);
        }
    }
    samples.verify(grid);

    // A timed slice uses one draw table throughout, including its final carry.
    std::fill(output.begin(),output.end(),0x80000000u);
    std::vector<uint8_t> next(n,255), expected(n,254);
    std::array<Lane,threads> block;
    for (blockIdx.x=0; blockIdx.x<(n+payload-1)/payload; ++blockIdx.x) {
        for (int i=0; i<threads; ++i) {
            threadIdx.x = i;
            block[i] = carry<true,multiplier>(grid.data(),parity.data(),draws.data(),
                                              output.data(),next.data());
        }
        for (auto lane : block) lane.frame.resume();
        for (auto lane : block) lane.finish();
    }

    // The control uses direct products and scalar predecessor handling.
    Residues prior{};
    S last = 0;
    int output_changes = 0;
    for (int k=-2; k<n; ++k) {
        const int i = (n+k)%n;
        Lift x;
        lift_at<false,multiplier>(ordinary.data(),old_parity.data(),n,i,x,i);
        const S h = k==-2 ? 0 : correction<false,multiplier>(x,prior,i,draws[i]);
        prior = x.current;
        if (k>=0) {
            U words[fields];
            emit_at<false,multiplier>(x,h,last,words,expected.data(),1,i,0);
            for (int j=0; j<fields; ++j) {
                const I actual = S(output[j*n+i]);
                const I baseline = S(words[j]);
                const I q = scale_oracle::primes[j];
                assert(std::abs(actual)<q && std::abs(baseline)<q);
                assert((actual-baseline)%q==0);
                output_changes += actual!=baseline;
            }
        }
        last = h;
    }
    assert(next==expected && inverse_changes==0 && output_changes==0);
    exact.verify(multiplier,grid,output,next,draws,parity);
    std::cout << "Chained " << A << " then " << multiplier << ", direct checks and bit faults "
              << fields*std::size(offsets) << ", inverse and exit aliases " << inverse_changes
              << " " << output_changes << ", matched parities " << next.size() << std::endl;
}
} // namespace chain
