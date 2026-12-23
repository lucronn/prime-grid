// Check a full triple square against GMP, then feed its digits into a second square.
#include "gfn_dither_ntt.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <gmpxx.h>
#include <iostream>
#include <random>

namespace {
using Z = mpz_class;
using I = int64_t;
using U = uint32_t;
constexpr int level = 21;
constexpr int n = 1 << level;
constexpr int m = 11;
constexpr I radix = I(1) << 32;
using Row = std::array<int32_t,m+1>;
using Residues = std::array<int32_t,m>;
using Fields = std::array<std::vector<U>,m>;

U residue(const Z& x, U q) {
    return U(mpz_fdiv_ui(x.get_mpz_t(),q));
}

int32_t centered(I x, U q) {
    I r = x%q;
    if (r > I(q)/2) r -= q;
    if (r < -I(q)/2) r += q;
    return int32_t(r);
}

U canonical(int32_t x, U q) {
    return x < 0 ? U(I(x)+q) : U(x);
}

// For |x| < .8*2^32*q the signed correction leaves a value in (-1.3q,1.3q).
int32_t reduce(I x, U q) {
    const int32_t k = int32_t(U(x)*(2u-q));
    I r = (x >> 32)-((I(k)*q) >> 32);
    if (r > I(q)/2) r -= q;
    if (r < -I(q)/2) r += q;
    assert(2*std::abs(r) < q);
    return int32_t(r);
}

struct Fixed {
    I hi = 0;
    I lo = 0;

    void add(int32_t t, const Fixed& f) {
        hi += t*f.hi;
        lo += t*f.lo;
    }
};

// Compute the product sum modulo 2^64 and recover the proved signed result.
// The same pair products of t are reused across all constant matrix rows.
I pairs(const Row& x, int count=m+1) {
    I value = 0;
    for (int k=0; k<count; k+=2) value += I(x[k])*x[k+1];
    return value;
}

I paired(const Row& t, const Row& row, I common, I constant, int count=m+1) {
    uint64_t value = 0;
    for (int k=0; k<count; k+=2) {
        const int32_t x = t[k]+row[k+1], y = t[k+1]+row[k];
        value += uint64_t(I(x)*y);
    }
    return I(value-uint64_t(common)-uint64_t(constant));
}

struct Carry {
    Residues words{};
    U parity = 0;
};

struct ProjectionRows {
    Row hi{}, lo{};
    I hi_pairs, lo_pairs;

    void prepare(const std::array<Fixed,m+1>& coefficients, int hi_count) {
        for (int j=0; j<=m; ++j) {
            if (j<hi_count) hi[j] = int32_t(coefficients[j].hi);
            lo[j] = int32_t(coefficients[j].lo);
        }
        hi_pairs = pairs(hi,hi_count);
        lo_pairs = pairs(lo);
    }
};

struct Plan {
    std::array<U,m> q;
    Row parity;
    std::array<Fixed,m+1> frac, slope;
    ProjectionRows fractional, delayed;
    std::array<Row,m> matrix;
    std::array<I,m> row_pairs;
    Residues weights, raw, cancel, input_scale, square_scale;
    int32_t reciprocal;

    void read(const Z& b) {
        for (auto& prime : q) std::cin >> prime;
        for (int j=0; j<m; ++j) {
            U inverse;
            std::cin >> inverse;
            const I r = radix%q[j];
            const I r2 = r*r%q[j];
            const I r4 = r2*r2%q[j];
            const I cofactor = dither_ntt::detail::power(inverse,q[j]-2,q[j]);
            const I inv = dither_ntt::detail::power(U(r),q[j]-2,q[j]);
            input_scale[j] = centered(inv*inv,q[j]);
            square_scale[j] = centered(r4,q[j]);
            weights[j] = centered((inverse*r%q[j])*r4,q[j]);
            raw[j] = centered(3*(inv*cofactor%q[j]),q[j]);
            cancel[j] = centered(-I(residue(b,q[j])),q[j]);
        }
        for (auto& p : parity) std::cin >> p;
        for (auto& f : frac) std::cin >> f.hi >> f.lo;
        for (auto& f : slope) std::cin >> f.hi >> f.lo;
        fractional.prepare(frac,m+1);
        delayed.prepare(slope,m-1);
        for (auto& row : matrix)
            for (auto& c : row) std::cin >> c;
        for (int j=0; j<m; ++j) row_pairs[j] = pairs(matrix[j]);
        assert(std::cin);
        reciprocal = int32_t(((I(1)<<56)+slope[m].hi/2)/slope[m].hi);
    }

    // Compute both the ordinary CRT lift and the delayed quotient contribution.
    Fixed lift(int i, const Fields& fields, U diagonal, Row& t, I& common) const {
        Fixed current;
        U odd = diagonal;
        for (int j=0; j<m; ++j) {
            t[j] = reduce(I(fields[j][i])*weights[j],q[j]);
            odd ^= U(t[j]);
            current.add(t[j],slope[j]);
        }
        odd &= 1;
        // The last pair depends on the lift itself. Compute its high slope
        // separately, then extend the shared sum for the other fourteen rows.
        common = pairs(t,m-1);
        const I high = paired(t,delayed.hi,common,delayed.hi_pairs,m-1)
                     + I(t[m-1])*slope[m-1].hi;
        assert(high == current.hi);
        const I top = high >> 24;
        assert(std::abs(top) < (I(1)<<31));
        const I integral = (top*reciprocal) >> 32;
        const I quotient = (integral+1-odd) >> 1;
        t[m] = int32_t(-(2*quotient+odd));
        assert(std::abs(t[m]) <= 6);
        common += I(t[m-1])*t[m];
        current.add(t[m],slope[m]);
        const I low = paired(t,delayed.lo,common,delayed.lo_pairs);
        assert(low == current.lo);
        return {high+t[m]*slope[m].hi,low};
    }

    Carry quotient(const Row& t, I common, Fixed prev, int sign, uint16_t draw) const {
        Fixed combined{sign*prev.hi+(I(draw)<<14),sign*prev.lo};
        U bit = 0;
        for (int j=0; j<=m; ++j) {
            combined.add(t[j],frac[j]);
            bit ^= U(t[j])&parity[j];
        }
        const I high = paired(t,fractional.hi,common,fractional.hi_pairs)
                     + sign*prev.hi+(I(draw)<<14);
        const I low = paired(t,fractional.lo,common,fractional.lo_pairs)+sign*prev.lo;
        assert(high == combined.hi && low == combined.lo);
        const I small = (high+(low >> 24)) >> 30;
        Carry z;
        z.parity = (bit^U(small))&1;
        for (int j=0; j<m; ++j) {
            I x = small;
            for (int k=0; k<=m; ++k) x += I(t[k])*matrix[j][k];
            const I fast = paired(t,matrix[j],common,row_pairs[j])+small;
            assert(x == fast);
            z.words[j] = reduce(fast,q[j]);
        }
        return z;
    }

    int32_t digit(int j, int32_t weight, const Carry& z, const Carry& prev, int sign) const {
        const I combined = I(weight)*raw[j]+I(sign)*prev.words[j]+I(z.words[j])*cancel[j];
        return reduce(combined,q[j]);
    }
};

struct Input {
    std::vector<uint16_t> draws = std::vector<uint16_t>(n);
    std::vector<int> flips = std::vector<int>(n);

    Input() {
        std::mt19937 rng(3081352000u);
        for (int i=0; i<n; ++i) {
            draws[i] = uint16_t(rng());
            flips[i] = draws[i] >> 15;
        }
    }

    int correction(int i) const {
        return i ? flips[i-1] : -flips.back();
    }

    U diagonal(int i) const {
        return (i&1) ? 0 : U(correction(i/2)^correction(i/2+n/2))&1;
    }

    void transform(const Plan& plan, const Z& b, Fields& fields) const {
        for (int j=0; j<m; ++j) {
            const U q = plan.q[j];
            const I half = residue(b/2,q);
            fields[j].resize(n);
            for (int i=0; i<n; ++i) {
                I x = (flips[i] ? -half : half)+correction(i);
                if (x < 0) x += q;
                if (x >= q) x -= q;
                fields[j][i] = canonical(centered(x*plan.input_scale[j],q),q);
            }
            dither_ntt::square(fields[j].data(),q,level);
        }
    }
};

// d=(B/2)(1-2g)+Sg, where 1 denotes the all-ones polynomial.
// Pack the 0/1 polynomial g with a 24-bit stride. No coefficient carries.
struct Oracle {
    std::vector<int> cross = std::vector<int>(n);
    std::vector<int> convolution = std::vector<int>(n);
    Z half, quarter_square;

    Oracle(const Input& input, const Z& b) : half(b/2), quarter_square(half*half) {
        std::vector<U> words(2*n);
        int total = 0;
        for (int i=0; i<n; ++i) {
            words[i] = input.flips[i];
            total += input.flips[i];
            cross[i] = 2*total;
        }
        Z polynomial;
        mpz_import(polynomial.get_mpz_t(),n,-1,sizeof(U),0,8,words.data());
        polynomial *= polynomial;
        size_t length = 0;
        std::fill(words.begin(),words.end(),0);
        mpz_export(words.data(),&length,-1,sizeof(U),0,8,polynomial.get_mpz_t());
        assert(length < 2*n);
        for (int i=0; i<n; ++i) {
            cross[i] -= total;
            convolution[i] = int(words[i])-int(words[i+n]);
        }
    }

    Z coefficient(int i) const {
        const int one = 2*i+2-n;
        const int j = (i+n-1)%n;
        const int k = (i+n-2)%n;
        const int middle = (i ? 1 : -1)*(cross[j]-2*convolution[j]);
        return (one-4*cross[i]+4*convolution[i])*quarter_square
             + (2*middle)*half+(i >= 2 ? 1 : -1)*convolution[k];
    }
};

// A direct signed convolution uses at most 21+62 magnitude bits per sum.
U direct_coefficient(const std::vector<U>& words, int i, U q) {
    __int128 sum = 0;
    for (int k=0; k<=i; ++k) sum += I(words[k])*words[i-k];
    for (int k=i+1; k<n; ++k) sum -= I(words[k])*words[n+i-k];
    return U((sum%q+q)%q);
}

void verify_next_square(const Plan& plan, Fields& fields) {
    constexpr std::array<int,3> probes{0,n/2,n-1};
    for (int j=0; j<m; ++j) {
        const U q = plan.q[j];
        std::array<U,probes.size()> reference;
        for (size_t k=0; k<probes.size(); ++k)
            reference[k] = direct_coefficient(fields[j],probes[k],q);
        dither_ntt::square(fields[j].data(),q,level);
        for (size_t k=0; k<probes.size(); ++k)
            assert(reference[k] == fields[j][probes[k]]);
    }
    std::cout << "Second square direct checks " << m*probes.size() << '\n';
}

void verify(const Plan& plan, const Z& b, const Input& input, Fields& fields) {
    const Oracle oracle(input,b);
    Z q = 1;
    for (U p : plan.q) q *= p;
    const Z denominator = (b*b)<<16;
    const Z quarter = b*b/4;
    const Z max_plain = n*quarter;
    assert(max_plain > q);
    const Z ordinary = max_plain-2*q*((max_plain+q)/(2*q));
    assert(ordinary != max_plain && (max_plain-ordinary)%2 == 0);
    for (U p : plan.q) assert(residue(ordinary,p) == residue(max_plain,p));

    // An adversary reading the table before choosing the input could keep
    // exactly the positive half-digits. There would be no rounding carries.
    int adaptive = 0;
    for (int i=0; i<n; ++i) adaptive += !input.flips[i] && !input.flips[n-1-i];
    assert(adaptive*quarter > q);
    std::cout << "Adaptive input final coefficient in multiples of Q "
              << adaptive*quarter.get_d()/q.get_d() << '\n';

    Fixed slope;
    Carry prev;
    Z last_z, last_c, maximum = 0, largest_digit = 0;
    U negative = 0, changes = 0, aliases = 0, wrong_wrap = 0, unscaled = 0;
    U missing_slope = 0, signed_inputs = 0;
    for (int index=-2; index<n; ++index) {
        const int i = (index+n)%n;
        const int sign = i ? 1 : -1;
        Row t;
        I common;
        const Fixed next = plan.lift(i,fields,input.diagonal(i),t,common);
        const Z c = oracle.coefficient(i);
        assert(20*abs(c) < 19*q);
        if (index != -2) {
            const Carry z = plan.quotient(t,common,slope,sign,input.draws[i]);
            const Z numerator = (3*(b*c+sign*last_c)<<16)+input.draws[i]*b*b;
            Z actual;
            mpz_fdiv_q(actual.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
            // The fixed-point floor can be one unit to either side of the exact floor.
            const I first = I(z.words[0])*(radix%plan.q[0]);
            const int diff = centered(first-residue(actual,plan.q[0]),plan.q[0]);
            assert(std::abs(diff) <= 1);
            if (index >= 0 && index < 16) {
                const Carry mutant = plan.quotient(t,common,{},sign,input.draws[i]);
                const I wrong = I(mutant.words[0])*(radix%plan.q[0]);
                missing_slope += std::abs(centered(wrong-residue(actual,plan.q[0]),plan.q[0])) > 1;
            }
            actual += diff;
            const Z error = (numerator-actual*denominator)<<19;
            assert(-denominator < error && error < ((denominator<<19)+denominator));
            assert(z.parity == residue(actual,2));
            if (index >= 0) {
                if (abs(c)>maximum) maximum = abs(c);
                aliases += abs((2*i+2-n)*quarter) > q;
                changes += diff != 0;
                const Z d = 3*c-b*actual+sign*last_z;
                assert((input.diagonal(i)^prev.parity) == residue(d,2));
                assert(abs(d) < b+(b>>19)+46001);
                negative += d < 0;
                if (abs(d)>largest_digit) largest_digit = abs(d);
                for (int j=0; j<m; ++j) {
                    const U p = plan.q[j];
                    assert(centered(I(fields[j][i])*plan.square_scale[j],p) == centered(residue(c,p),p));
                    assert(centered(I(z.words[j])*(radix%p),p) == centered(residue(actual,p),p));
                    const U expected = residue(d*plan.input_scale[j],p);
                    const int32_t encoded = plan.digit(j,t[j],z,prev,sign);
                    fields[j][i] = canonical(encoded,p);
                    assert(fields[j][i] == expected);
                    signed_inputs += encoded < 0;
                    if (!i) {
                        wrong_wrap += canonical(plan.digit(j,t[j],z,prev,1),p) != expected;
                        unscaled += residue(d,p) != expected;
                    }
                }
            }
            last_z = actual;
            prev = z;
        }
        slope = next;
        last_c = c;
    }
    assert(wrong_wrap == m && unscaled == m && aliases > n/2);
    assert(missing_slope && signed_inputs);
    std::cout << "Omitted slope rejections in first 16, negative encodings "
              << missing_slope << ' ' << signed_inputs << '\n';
    std::cout << "Digits, per-stage fields, negative, ordinary aliases, wrong wraps, floor changes "
              << n << ' ' << n*m << ' ' << negative << ' ' << aliases << ' ' << wrong_wrap
              << ' ' << changes << '\n';
    std::cout << "Largest |c|/Q and |output|/B " << maximum.get_d()/q.get_d()
              << ' ' << largest_digit.get_d()/b.get_d() << '\n';
}
} // namespace

int main() {
    unsigned long d;
    std::cin >> d;
    const Z b = (Z(d)<<8)*(Z(d)<<8)*(Z(d)<<8)*(Z(d)<<8);
    Plan plan;
    plan.read(b);
    const Input input;
    Fields fields;
    input.transform(plan,b,fields);
    verify(plan,b,input,fields);
    verify_next_square(plan,fields);
}
