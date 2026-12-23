// Host oracle for the d=484 chain. Stream twelve ordinary planes one
// position at a time, then commit the verified redraw in place.
#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <utility>
#include <vector>
#include <gmpxx.h>

namespace parity_restart {
namespace detail {
using I = long;
using Big = mpz_class;
using Image = std::vector<std::uint32_t>;
using Bits = std::vector<std::uint8_t>;
using Draws = std::vector<std::uint16_t>;
using Plain = std::array<I,12>;
constexpr I d = 484;
constexpr std::size_t length = 1u << 21;
static_assert(sizeof(I)==8 && (-1L>>1)==-1);

// gfn_discovery_parity_kernel.plan(), in physical image order.
constexpr I fields[] = {1085276161,1083703297,1006108673,976224257,957349889,
                        1103626241,1102053377,1099431937,1095761921,1092616193,1091043329};
constexpr I scales[] = {257002243,107793688,133032899,232245746,59393926,
                        432804589,354328709,19442757,61982049,486950505,260277342};
constexpr I ordinary[] = {998244353,985661441,943718401,935329793,918552577,897581057,
                          880803841,754974721,683671553,666894337,645922817,595591169};

inline void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

inline I mod(I x, I q) {
    I r = x%q;
    return r < 0 ? r+q : r;
}

inline I center(I x, I q) {
    I r = mod(x,q);
    return 2*r >= q ? r-q : r;
}

inline I residue(const Big& x, I q) {
    return I(mpz_fdiv_ui(x.get_mpz_t(),q));
}

inline I inverse(const Big& x, I q) {
    const Big modulus = q;
    Big result;
    require(mpz_invert(result.get_mpz_t(),x.get_mpz_t(),modulus.get_mpz_t()),"invalid field");
    return result.get_si();
}

inline void accumulate(Big& x, const Big& weight, I term) {
    if (term<0) mpz_submul_ui(x.get_mpz_t(),weight.get_mpz_t(),-term);
    else mpz_addmul_ui(x.get_mpz_t(),weight.get_mpz_t(),term);
}

inline I word(std::uint32_t x) {
    return I(x)-(I(x>>31)<<32);
}

struct Row {
    Big digit, quotient;
    I carry, low, quotient_bit, offset;
};

struct Plan {
    Big s = 1, base, product = 1;
    Big parts[5], cofactors[6];
    I factors[6], unscale, ordinary_factor[6], low_weight[7], export_weight[12][6];

    Plan() {
        for (int j=0; j<5; ++j) s *= fields[j];
        base = d*s;
        require(base == Big("535255573885629324128182618837934620010063331812"),"radix");
        for (int j=0; j<5; ++j) {
            parts[j] = s/fields[j];
            factors[j] = inverse(parts[j]*scales[j],fields[j]);
        }
        factors[5] = inverse(s,fields[5]);
        unscale = inverse(Big(scales[5]),fields[5]);
        for (int j=0; j<6; ++j) product *= ordinary[j];
        require(product > 2*base,"ordinary capacity");
        for (int j=0; j<6; ++j) {
            cofactors[j] = product/ordinary[j];
            ordinary_factor[j] = inverse(cofactors[j],ordinary[j]);
            low_weight[j] = residue(cofactors[j],2*d);
        }
        low_weight[6] = residue(product,2*d);
        for (int j=0; j<12; ++j) {
            for (int k=0; k<5; ++k) export_weight[j][k] = residue(d*parts[k],ordinary[j]);
            export_weight[j][5] = residue(base,ordinary[j]);
        }
    }

    // Recover the signed compact digit from five centered terms and a sixth
    // field, then check the complete input against this independent lift.
    Row read(const Image& image, const Bits& bits, std::size_t i, I incoming) const {
        Row row;
        I terms[5], rounded = 1L<<28;
        for (int j=0; j<5; ++j) {
            terms[j] = center(word(image[j*bits.size()+i])*factors[j],fields[j]);
            accumulate(row.digit,parts[j],terms[j]);
            rounded += terms[j]>>1;
        }
        const I sixth = mod(word(image[5*bits.size()+i])*unscale,fields[5]);
        const I k = center((sixth-residue(row.digit,fields[5]))*factors[5],fields[5]);
        require(std::abs(k)<=d+2,"compact lift");
        accumulate(row.digit,s,k);
        require(abs(row.digit)<=base,"compact digit bound");
        for (int j=0; j<11; ++j) {
            const I x = word(image[j*bits.size()+i]);
            require(std::abs(x)<fields[j] && mod(x,fields[j])==
                    residue(row.digit,fields[j])*scales[j]%fields[j],"compact residue");
        }
        require(bits[i]==mpz_odd_p(row.digit.get_mpz_t()),"stale compact parity");
        const I slope = rounded>>29;
        row.carry = k+slope;
        require(std::abs(slope)<=3 && std::abs(row.carry)<=d,"export carry");
        Plain wide;
        for (int j=0; j<12; ++j) {
            I sum = incoming-slope*export_weight[j][5];
            for (int t=0; t<5; ++t) sum += terms[t]*export_weight[j][t];
            wide[j] = mod(sum,ordinary[j]);
        }
        const Big expected = d*row.digit-base*row.carry+incoming;
        restore(wide,expected,row);
        require((incoming-row.low)%d==0,"incoming low residue");
        row.offset = (incoming-row.low)/d;
        require(std::abs(row.offset)<=1,"incoming offset");
        return row;
    }

    void restore(const Plain& wide, const Big& expected, Row& row) const {
        Big x = 0;
        I rounded = 1L<<28, low = 0;
        for (int j=0; j<6; ++j) {
            const I t = center(wide[j]*ordinary_factor[j],ordinary[j]);
            accumulate(x,cofactors[j],t);
            rounded += t>>1;
            low += t*low_weight[j];
        }
        const I level = -(rounded>>29);
        accumulate(x,product,level);
        require(abs(x)<base && x==expected,"ordinary lift");
        for (int j=0; j<12; ++j)
            require(residue(x,ordinary[j])==wide[j],"ordinary residue");
        const I z = mod(low+level*low_weight[6],2*d);
        row.low = center(z,d);
        row.quotient_bit = ((z-row.low)/d)&1;
        row.quotient = (x-row.low)/d;
        require(z==residue(x,2*d) && d*row.quotient+row.low==x &&
                mpz_odd_p(row.quotient.get_mpz_t())==row.quotient_bit,"cold low bits");
    }
};

struct Redraw {
    I cold, resident;
};

// With offset l=(Jc-v)/d, the cold digit is e+l-C J^-1 l. The two floors
// differ by J^-1 l. Use a signed GMP floor on cold data and check the exact
// floor inequalities independently on the resident side.
inline Redraw redraw(const Plan& plan, const Row& row, I next_low, I next_offset, I draw) {
    require(4<=draw && draw<=65532 && draw%8==4,"invalid midpoint");
    const Big restored = row.quotient+plan.s*next_low;
    require(abs(restored)<plan.base && restored==row.digit+row.offset-plan.base*next_offset,
            "cold restore");
    require(mpz_odd_p(restored.get_mpz_t())==((row.quotient_bit^next_low)&1),"restored bit");
    const Big numerator = (restored<<16)+draw*plan.base;
    const Big unit = plan.base<<16;
    Big quotient;
    mpz_fdiv_q(quotient.get_mpz_t(),numerator.get_mpz_t(),unit.get_mpz_t());
    const I h = quotient.get_si();
    const I g = h+next_offset;
    require(std::abs(h)<=1 && std::abs(g)<=1,"redraw carry");
    const Big remainder = ((row.digit+row.offset-g*plan.base)<<16)+draw*plan.base;
    require(0<=remainder && remainder<unit,"resident floor");
    return {h,g};
}

struct Update {
    std::int8_t carry;
    std::uint8_t bit;
};
static_assert(sizeof(Update)==2);

inline void stream(const Plan& plan, Image& image, Bits& bits, const Draws& draws) {
    const std::size_t n = bits.size();
    require(n>=3 && image.size()==11*n && draws.size()==n,"checkpoint shape");
    const I before_tail = plan.read(image,bits,n-2,0).carry;
    const Row tail = plan.read(image,bits,n-1,before_tail);
    const Row head = plan.read(image,bits,0,-tail.carry);
    const Redraw seed = redraw(plan,tail,-head.low,-head.offset,draws.back());
    Redraw prior{-seed.cold,-seed.resident};
    Row row = head;
    std::vector<Update> changes(n);
    for (std::size_t i=0; i<n; ++i) {
        const bool last = i+1==n;
        Row next = last ? head : plan.read(image,bits,i+1,row.carry);
        const I next_low = last ? -next.low : next.low;
        const I next_offset = last ? -next.offset : next.offset;
        const Redraw step = redraw(plan,row,next_low,next_offset,draws[i]);
        const Big cold = row.quotient+plan.s*next_low-step.cold*plan.base+prior.cold;
        const Big resident = row.digit-step.resident*plan.base+prior.resident;
        require(cold==resident && abs(cold)<=plan.base,"redraw disagreement");
        const I bit = (row.quotient_bit^next_low^prior.cold)&1;
        require(bit==mpz_odd_p(cold.get_mpz_t()) && bit==((bits[i]^prior.resident)&1),
                "redraw bit");
        changes[i] = {std::int8_t(step.resident),std::uint8_t(bit)};
        prior = step;
        row = std::move(next);
    }
    require(prior.cold==seed.cold && prior.resident==seed.resident,"redraw wrap");
    // Apply only after validating every position. Keep the incoming signed
    // representative when both corrections vanish.
    I incoming = -seed.resident;
    for (std::size_t i=0; i<n; ++i) {
        const I g = changes[i].carry;
        if (g || incoming) {
            for (int j=0; j<11; ++j) {
                auto& x = image[j*n+i];
                const I delta = incoming-g*residue(plan.base,fields[j]);
                x = std::uint32_t(center(word(x)+delta*scales[j],fields[j]));
            }
        }
        bits[i] = changes[i].bit;
        incoming = g;
    }
}

inline void controls(const Plan& plan) {
    constexpr std::size_t n = 32;
    Image image(11*n);
    Bits bits(n);
    Draws draws(n,4);
    // Every group has a large preceding carry and an input on a midpoint
    // threshold. Include both low-part ties and the negated seam.
    const I carries[] = {-d,-d/2-1,-d/2,d/2,d/2+1,-1,1,d};
    const I midpoints[] = {4,32764,32772,65532};
    Big original = 0, place = 1;
    for (std::size_t i=0; i<n; ++i) {
        draws[i] = std::uint16_t(midpoints[(i/4)%4]);
        Big x = -(plan.base*draws[i]/65536)+I(i%4)-1;
        if (i%4==3) x = plan.s*carries[i/4];
        for (int j=0; j<11; ++j)
            image[j*n+i] = std::uint32_t(center(residue(x,fields[j])*scales[j],fields[j]));
        bits[i] = std::uint8_t(mpz_odd_p(x.get_mpz_t()));
        original += x*place;
        place *= plan.base;
    }
    for (int fault=0; fault<3; ++fault) {
        Bits damaged = bits;
        damaged[0] ^= 1;
        if (fault==1) damaged[n/2] ^= 1;
        if (fault==2) damaged[0] = 2;
        bool rejected = false;
        try {
            stream(plan,image,damaged,draws);
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        require(rejected,"missed parity corruption");
    }
    stream(plan,image,bits,draws);
    Big after = 0;
    for (std::size_t i=n; i-- > 0;)
        after = after*plan.base+plan.read(image,bits,i,0).digit;
    require((after-original)%(place+1)==0,"short restart value");
}
} // namespace detail

inline void check(std::vector<std::uint32_t>& image, std::vector<std::uint8_t>& bits,
                  const std::vector<std::uint16_t>& draws) {
    using namespace detail;
    require(bits.size()==length,"physical parity length");
    const Plan plan;
    controls(plan);
    stream(plan,image,bits,draws);
    std::printf("Verified parity restart: %zu positions, %zu ordinary words, "
                "three parity faults rejected\n",length,12*length);
}
} // namespace parity_restart
