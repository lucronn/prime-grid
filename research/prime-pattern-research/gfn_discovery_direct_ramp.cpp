// Exact dense oracle for both inverse transforms and both carried images.
#include "gfn_discovery_direct_chain.h"

namespace {
using I = int64_t;
using Wide = __int128;
#include "ramp_constants.hpp"

I ramp(int i) {
    return i+1-length/2;
}

I triangle(int m, I d) {
    // Convolution on [0,m] of (i+d) with itself. The second term is
    // (m+1)m(m-1)/6, which also vanishes on the empty interval m=-1.
    return (m+1)*d*(m+d)+I(m+1)*m*(m-1)/6;
}

I curved(int i) {
    return triangle(i,1-length/2)-triangle(length-2-i,-length/2);
}

template<typename Function>
I delayed(Function f, int i) {
    return i<0 ? -f(i+length) : f(i);
}

Wide second_coefficient(int i) {
    Wide total = 0;
    for (int k=0; k<=4; ++k)
        total += Wide(fourth[k])*delayed(curved,i-k);
    return total;
}

I first_digit(int i, I j) {
    return 1024*ramp(i)+64*j*delayed(ramp,i-1)+j*j*delayed(ramp,i-2);
}

void populate(Image& data) {
    for (int j=0; j<fields; ++j) {
        for (int i=0; i<length; ++i) {
            const I r = initial[j][i!=0];
            assert(0<r && r<prime[j]);
            data[Grid::source(i)+j*plane] = U((i+j)%2 ? r-prime[j] : r);
        }
    }
}

enum Stage { InverseOne, CarryOne, InverseTwo, CarryTwo };

template<Stage stage>
void verify(const Image& data) {
    constexpr bool inverse = stage==InverseOne || stage==InverseTwo;
    constexpr bool tiled = stage!=CarryTwo;
    int active = 0, wrong = 0;
    for (int i=0; i<length; ++i) {
        Wide value = 0;
        if constexpr (stage==CarryOne) value = first_digit(i,65);
        if constexpr (stage==InverseTwo) value = second_coefficient(i);
        if constexpr (stage==CarryTwo) value = 1536*second_coefficient(i);
        const U index = tiled ? Grid::source(i) : U(i);
        bool any = false;
        for (int j=0; j<fields; ++j) {
            const I q = prime[j];
            const I w = S(data[index+j*(tiled ? plane : length)]);
            if constexpr (inverse) assert(std::abs(w)<=limit[j]);
            else assert(16*std::abs(w)<(j<5 ? 17 : 16)*q);
            I expected;
            if constexpr (stage==InverseOne) {
                expected = 0;
                for (int k=0; k<=2; ++k)
                    expected += initial_square[j][k]*delayed(ramp,i-k);
            } else {
                expected = I(value%q)*(inverse ? normalization[j] : scale[j]);
            }
            assert((expected-w)%q==0);
            if constexpr (stage==CarryOne)
                wrong += ((first_digit(i,64)%q)*scale[j]-w)%q!=0;
            any |= w%q!=0;
        }
        active += any;
    }
    assert(100*active>=99*length);
    if constexpr (stage==CarryOne) assert(wrong>0);
    std::cout << "Stage, nonzero rows, words checked, wrong-J failures "
              << stage << " " << active << " " << length*fields << " " << wrong << std::endl;
}
} // namespace

int main() {
    Image data(length*fields);
    Draws draws(length);
    populate(data);
    fill(draws,20261221502ULL & 0xffffffffu);
    square(data);
    verify<InverseOne>(data);
    execute<1>(data,draws,0,data);
    verify<CarryOne>(data);
    fill(draws,20261221503ULL & 0xffffffffu);
    square(data);
    verify<InverseTwo>(data);
    Image output(length*fields);
    standalone(data,draws,output);
    verify<CarryTwo>(output);
}
