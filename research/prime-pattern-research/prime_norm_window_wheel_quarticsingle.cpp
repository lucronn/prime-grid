// Scalar and butterfly probes. The driver supplies the actual row primitives.
#include "row_primitives.hpp"

#ifdef __CUDA_ARCH__
constexpr U modulus = FIELD;

extern "C" __attribute__((global)) void addition(U a, U b, U* output) {
    *output = add<modulus>(a,b);
}

extern "C" __attribute__((global)) void product(U a, U b, U* output) {
    *output = mul<modulus>(a,b);
}

template<bool inverse>
__attribute__((device,always_inline)) inline void transform(Pair* data, U cosine) {
    Pair values[8];
    for (unsigned j = 0; j < 8; ++j) values[j] = data[j];
    eight<inverse,modulus>(values,cosine);
    for (unsigned j = 0; j < 8; ++j) data[j] = values[j];
}

extern "C" __attribute__((global)) void forward(Pair* data, U cosine) {
    transform<false>(data,cosine);
}

extern "C" __attribute__((global)) void inverse(Pair* data, U cosine) {
    transform<true>(data,cosine);
}
#else
#include <cassert>
#include <cstdio>
#include <random>

using Wide = __uint128_t;
constexpr U B = 1ULL << 32;

void miniature() {
    U total = 0, faults = 0;
    for (unsigned radix = 2; radix <= 256; radix *= 2) {
        unsigned mask = radix-1;
        for (unsigned p = 1; p < radix; ++p) {
            for (unsigned a = 0; a < p; ++a) {
                for (unsigned b = 0; b < radix && a+b < 2*p; ++b) {
                    unsigned s = (a+b)&mask, t = (s-p)&mask;
                    unsigned expected = (a+b)%p;
                    assert((t < b ? t : s) == expected);
                    faults += (t < a ? t : s) != expected;
                    ++total;
                }
            }
        }
    }
    assert(faults);
    std::printf("small sums %llu reversed errors %llu\n",total,faults);
}

template<U P> void verify() {
    constexpr U K = (P+1)/B;
    const U edges[] = {0,1,2,B-1,B,B+1,P/2,P/2+1,P-2,P-1,P,P+1,~U(0)};
    U sums = 0, products = 0, large = 0;
    auto check_sum = [&](U a, U b) {
        Wide sum = Wide(a)+b;
        assert(a < P && sum < 2*Wide(P));
        assert(add<P>(a,b) == sum%P);
        ++sums;
    };
    auto check_product = [&](U a, U b) {
        U result = mul<P>(a,b);
        Wide product = Wide(a)*b;
        assert(result < P && (Wide(result)<<64)%P == product%P);
        Wide first = (product>>32)+K*unsigned(product);
        Wide second = (first>>32)+K*unsigned(first);
        // The limb routine puts the complete low-by-low term in l.
        U h = U((product-Wide(unsigned(a))*unsigned(b))>>64);
        U l = U(second-h);
        assert(h < P && Wide(h)+l == second);
        check_sum(h,l);
        if (l >= P) ++large;
        ++products;
        return Pair{h,l};
    };
    for (U a : edges) {
        if (a >= P) continue;
        for (U b : edges) {
            if (Wide(a)+b < 2*Wide(P)) check_sum(a,b);
            if (b < P) check_product(a,b);
        }
        check_sum(a,P-1-a);
        check_sum(a,P-a);
        check_sum(a,P+1-a);
    }
    U left = (B-K+1)*B+1, right = B-1;
    Pair boundary = check_product(left,right);
    assert(boundary.x == B-K && boundary.y == P);
    assert(mul<P>(left,right) == B-K);
    assert(add<P>(B-K,P) == B-K);
    assert(add<P>(P,B-K) != B-K);
    std::mt19937_64 random(20261220846ULL^P);
    for (unsigned i = 0; i < 100000; ++i) {
        U a = random()%P, b = random()%P;
        check_sum(a,b);
        check_product(a,b);
        check_product(a,a);
    }
    assert(large);
    std::printf("field %llu sums %llu products %llu large %llu\n",P,sums,products,large);
}

int main() {
    miniature();
    #include "single_fields.hpp"
}
#endif
