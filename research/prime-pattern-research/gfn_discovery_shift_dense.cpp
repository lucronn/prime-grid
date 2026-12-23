// Independent short-integer check of every dense, full-length stored image.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <gmpxx.h>
#include "gfn_discovery_direct_chain.h"
#include "gfn_discovery_shift_checkpoint.h"

namespace {
namespace cp = checkpoint::detail;
using Big = mpz_class;
using I = long;
using Unsigned = uint64_t;
using Huge = unsigned __int128;
using cp::mod;
constexpr int size = length;
constexpr I unit = 1L<<18;
#include "high_square.hpp"
#include "dense_constants.hpp"
static_assert(length==int(cp::length) && length%period==0 && 8*period<length);

void redraw_edges() {
    const cp::Redraw refresh;
    cp::Retained retained;
    const I previous[] = {-512,-257,-256,-255,0,255,256,257,512};
    int tested = 0, wrong = 0;
    for (I c=-512; c<=512; ++c) {
        for (I r=-16; r<16; ++r) {
            const I j = (r-16*c)&8191;
            const I m = (16*c+j-r)/8192;
            const I prev = previous[(32*(c+512)+r+16)%9];
            const I v = cp::centered(prev,512);
            const I correction = (prev-v)/512;
            // The exact zero lies strictly between two consecutive integers z.
            const Big lower = (-refresh.s*(2*r+1))>>5;
            for (int side=0; side<=1; ++side) {
                const Big z = lower+side;
                const Big e = refresh.s*c+z-correction;
                if (abs(e)>base) continue;
                assert(abs(512*z+v)<base);
                cp::Signed input;
                for (int k=0; k<fields; ++k) {
                    const I q = cp::compact[k];
                    input[k] = cp::centered(cp::residue(e,q)*cp::scale[k],q);
                }
                const I draw = 8*j+4;
                const I observed = retained.outgoing(refresh,input,c,prev,draw);
                assert(observed==m+side-1 && std::abs(observed)<=1);
                wrong += observed!=((16*c+j)>>13);
                ++tested;
            }
        }
    }
    assert(tested==65536 && retained.projected==65536 && retained.exact==65536 && wrong);
    // At this tie in the low nine bits ignoring the previous carry changes the floor.
    cp::Signed row;
    const Big digit = -(refresh.s-1)/32-1;
    assert(refresh.s%32==1);
    for (int k=0; k<fields; ++k) {
        const I q = cp::compact[k];
        row[k] = cp::centered(cp::residue(digit,q)*cp::scale[k],q);
    }
    assert(retained.outgoing(refresh,row,0,256,4)==0);
    assert(retained.outgoing(refresh,row,0,0,4)==-1);
    std::cout << "Threshold neighbors, wrong coarse floors " << tested << " " << wrong << std::endl;
}

std::vector<Big> target() {
    int count;
    assert(std::cin>>count && count>0 && count<length);
    std::vector<Big> result(count);
    for (Big& digit : result) {
        assert(std::cin>>digit);
        assert(digit>=0 && digit<base);
    }
    return result;
}

// The decoration (J-B)h changes the digits but preserves the represented value.
void populate(Image& data, const Draws& draws) {
    std::array<int,period> bias;
    std::array<cp::Signed,period> block;
    for (int i=0; i<period; ++i) {
        Big digit;
        assert(std::cin>>digit);
        Big scaled = digit*65536;
        mpz_fdiv_q(scaled.get_mpz_t(),scaled.get_mpz_t(),base.get_mpz_t());
        bias[i] = int(scaled.get_si());
        for (int j=0; j<fields; ++j) block[i][j] = cp::residue(digit,cp::compact[j]);
    }
    auto outgoing = [&](int i) { return (bias[i%period]+draws[i])>>16; };
    cp::Signed radix;
    for (int j=0; j<fields; ++j) radix[j] = cp::residue(base,cp::compact[j]);
    int previous = -outgoing(length-1);
    for (int i=0; i<length; ++i) {
        const int h = outgoing(i);
        for (int j=0; j<fields; ++j) {
            const I q = cp::compact[j];
            const I x = block[i%period][j]+previous-h*radix[j];
            data[Grid::source(i)+j*plane] = U(cp::centered(x*cp::scale[j],q));
        }
        previous = h;
    }
}

Big read_digit(const Image& image, int i, bool tiled, const cp::Decoder& decoder) {
    cp::Signed row;
    for (int j=0; j<fields; ++j) {
        const U index = tiled ? Grid::source(i)+j*plane : i+j*length;
        row[j] = S(image[index]);
    }
    const Big digit = decoder.read(row.data());
    assert(abs(digit)<=base && cp::signed_matches(row,digit,true));
    return digit;
}

// Check (1-J^K)^degree E - D = (B-J)c using a ring of degree*K digits.
// The initial incoming carry is the negative final carry and is much smaller than B.
Digits verify(const Image& image, bool tiled, int step, const std::vector<Big>& reference) {
    assert(image.size()==fields*length);
    const cp::Decoder decoder(cp::compact,cp::scale,base);
    const int degree = 1<<step;
    const int width = period*degree;
    std::vector<Big> history(width);
    for (int j=0; j<width; ++j)
        history[j] = -read_digit(image,length-width+j,tiled,decoder);
    Big initial, carry, delta, remainder, scaled;
    Digits high(length);
    int nonzero = 0;
    I peak = 0;
    for (int i=0; i<length; ++i) {
        const Big digit = read_digit(image,i,tiled,decoder);
        nonzero += digit!=0;
        delta = digit;
        if (std::size_t(i)<reference.size()) delta -= reference[i];
        for (int j=1; j<=degree; ++j) {
            const Big& lag = history[(i+width-period*j)%width];
            const int c = coefficients[step][j];
            if (c<0) mpz_submul_ui(delta.get_mpz_t(),lag.get_mpz_t(),-c);
            else mpz_addmul_ui(delta.get_mpz_t(),lag.get_mpz_t(),c);
        }
        history[i%width] = digit;
        if (!i) {
            initial = -delta;
            mpz_mod(initial.get_mpz_t(),initial.get_mpz_t(),base.get_mpz_t());
            if (2*initial>base) initial -= base;
            assert(abs(initial)<=257);
            carry = initial;
            // Reversing every lag sign at zero must make the first carry impossible.
            Big reversed = 2*(digit-reference[0])-delta;
            mpz_mod(reversed.get_mpz_t(),reversed.get_mpz_t(),base.get_mpz_t());
            assert(reversed>257 && reversed<base-257);
        }
        delta += carry;
        mpz_tdiv_qr(carry.get_mpz_t(),remainder.get_mpz_t(),delta.get_mpz_t(),base.get_mpz_t());
        assert(remainder==0 && abs(carry)<=257);
        peak = std::max(peak,std::abs(carry.get_si()));
        scaled = unit*digit+base/2;
        mpz_fdiv_q(scaled.get_mpz_t(),scaled.get_mpz_t(),base.get_mpz_t());
        assert(abs(scaled)<=unit);
        high[i] = S(scaled.get_si());
    }
    assert(carry==-initial && nonzero==length);
    std::cout << "Step, tiled, nonzero digits, reference length, peak carry "
              << step << " " << tiled << " " << nonzero << " " << reference.size()
              << " " << peak << std::endl;
    return high;
}

void guard(const Digits& high) {
    const auto squared = square_high(high);
    I peak = 0;
    for (int i=0; i<size; ++i) peak = std::max(peak,std::abs(centered(squared,i)));
    for (int i : {0, 4095, size/2, size-1}) {
        I exact = 0;
        for (int j=0; j<size; ++j) {
            const int k = i-j;
            exact += I(high[j])*(k<0 ? -high[k+size] : high[k]);
        }
        assert(exact==centered(squared,i));
    }
    // |unit*e/B - high| <= 1/2. Bound both cross terms and the residual product.
    const Big numerator = (peak+size*unit+size/4)*base*base;
    const Big denominator = product*unit*unit;
    assert(1000*numerator<495*denominator);
    std::cout << "High square maximum, coefficient bound / ST " << peak << " "
              << numerator.get_d()/denominator.get_d() << std::endl;
}

// Additionally compare one rotating full negacyclic dot on each physical plane.
void transform_check(Image& data, int step) {
    cp::Signed expected;
    std::array<int,fields> probe;
    for (int j=0; j<fields; ++j) {
        const int at = (step*65537+j*131071)&(length-1);
        probe[j] = at;
        __int128 sum = 0;
        for (int i=0; i<length; ++i) {
            const I x = S(data[Grid::source(i)+j*plane]);
            const I y = S(data[Grid::source((at-i+length)%length)+j*plane]);
            sum += x*(i>at ? -y : y);
        }
        const I q = cp::compact[j];
        expected[j] = mod(I(sum%q)*normalization[j],q);
    }
    square(data);
    for (int j=0; j<fields; ++j) {
        const I q = cp::compact[j];
        const I observed = S(data[Grid::source(probe[j])+j*plane]);
        assert(mod(observed,q)==expected[j]);
        for (int i=0; i<length; ++i)
            assert(std::abs(I(S(data[Grid::source(i)+j*plane])))<=inverse_limit[j]);
    }
}
} // namespace

int main() {
    redraw_edges();
    Image data(length*fields);
    Draws draws(length);
    fill(draws,seed+1);
    populate(data,draws);
    guard(verify(data,true,0,target()));
    transform_check(data,0);
    fill(draws,seed+2);
    execute<1>(data,draws,0,data);
    guard(verify(data,true,1,target()));
    transform_check(data,1);
    fill(draws,seed+3);
    {
        Image output(data.size());
        standalone(data,draws,output);
        data.swap(output);
    }
    const auto expected = target();
    const auto before = verify(data,false,2,expected);
    fill(draws,seed+4);
    checkpoint::restart(data,draws);
    const auto after = verify(data,false,2,expected);
    int changed = 0;
    for (int i=0; i<length; ++i) changed += before[i]!=after[i];
    assert(changed);
    std::cout << "Changed high parts at restart " << changed << std::endl;
    guard(after);
    {
        Image tiled(data.size());
        for (int j=0; j<fields; ++j)
            for (int i=0; i<length; ++i)
                tiled[Grid::source(i)+j*plane] = data[i+j*length];
        data.swap(tiled);
    }
    transform_check(data,2);
    fill(draws,seed+5);
    execute<1>(data,draws,0,data);
    verify(data,true,3,target());
    assert((std::cin>>std::ws).eof());
}
