// Field trace from a single diagonal sequence over GF(2)[X]/Phi_(3n).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>
#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
#endif

namespace {
using Word = std::uint64_t;

// Product in the polynomial basis. X^(3n) = 1, X^(2n) = X^n + 1.
template<int N>
struct Element {
    static constexpr int words = (2*N+63)/64;
    using Product = std::array<Word, 2*words+1>;
    std::array<Word,words> data{};

    bool zero() const {
        return std::all_of(data.begin(),data.end(),[](Word x){ return x == 0; });
    }
    void add(const Element& other) {
        for (int i=0; i<words; ++i) data[i] ^= other.data[i];
    }

    // Several products may be added before reduction.
    static void accumulate(Product& p, const Element& x, const Element& y) {
        for (int i=0; i<words; ++i) {
            Word a=x.data[i];
#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
            for (int j=0; j<words; ++j) {
                auto v=vreinterpretq_u64_p128(vmull_p64(a,y.data[j]));
                p[i+j] ^= vgetq_lane_u64(v,0);
                p[i+j+1] ^= vgetq_lane_u64(v,1);
            }
#else
            while (a) {
                int b=__builtin_ctzll(a);
                for (int j=0; j<words; ++j) {
                    p[i+j] ^= y.data[j] << b;
                    if (b) p[i+j+1] ^= y.data[j] >> (64-b);
                }
                a &= a-1;
            }
#endif
        }
    }

    static Element reduce(const Product& p) {
        Element out;
        constexpr Word last = (Word(1) << (N%64))-1;
        auto slice = [&](int bit) {
            return (p[bit/64] >> (bit%64)) | (p[bit/64+1] << (64-bit%64));
        };
        for (int i=0; i<words; ++i) out.data[i]=p[i];
        for (int i=0; i<=N/64; ++i) {
            Word mask=i==N/64 ? last : ~Word(0);
            Word mid=slice(2*N+64*i)&mask;
            out.data[i] ^= mid^(slice(3*N+64*i)&mask);
            out.data[i+N/64] ^= mid << (N%64);
            if (i+N/64+1<words) out.data[i+N/64+1] ^= mid >> (64-N%64);
        }
        out.data.back() &= (Word(1) << (2*N%64))-1;
        return out;
    }

    Element operator*(const Element& y) const {
        Product p{};
        accumulate(p,*this,y);
        return reduce(p);
    }
};

// Division-free Berlekamp-Massey. A degree N recurrence on 2N samples
// from an N-dimensional operator determines det(I-zT), up to scale.
template<int N>
int evaluate(const Word* samples, int degree, Word* output) {
    using E=Element<N>;
    std::vector<E> seq(2*N), poly(N+1), previous(N+1), temp(N+1);
    for (int i=0; i<2*N; ++i)
        std::copy_n(samples+i*E::words,E::words,seq[i].data.begin());
    poly[0].data[0]=previous[0].data[0]=1;
    E prior=poly[0];
    int length=0, gap=1;
    for (int t=0; t<2*N; ++t) {
        typename E::Product sum{};
        for (int j=0; j<=std::min(t,length); ++j)
            E::accumulate(sum,poly[j],seq[t-j]);
        E delta=E::reduce(sum);
        if (!delta.zero()) {
            int updated=std::max(length,t+1-length);
            if (updated>N) return -1;
            for (int j=0; j<=updated; ++j) {
                temp[j]=poly[j]*prior;
                if (j>=gap) temp[j].add(previous[j-gap]*delta);
            }
            if (updated>length) {
                prior=delta;
                previous=poly;
                length=updated;
                gap=0;
            }
            poly.swap(temp);
        }
        ++gap;
    }
    if (length!=N) return length;
    // Positive power traces are the coefficients of zP'(z)/P(z).
    // In characteristic two P(z)^2 is already a series in z^2.
    std::vector<E> numerator(N+1);
    for (int j=1; j<=N; j+=2) numerator[j]=poly[j];
    while (degree>0) {
        int bit=degree&1;
        for (int i=0; i<=N; ++i) {
            int target=2*i+bit;
            typename E::Product sum{};
            for (int j=std::max(0,target-N); j<=std::min(N,target); ++j)
                E::accumulate(sum,numerator[j],poly[target-j]);
            temp[i]=E::reduce(sum);
        }
        numerator.swap(temp);
        for (auto& coefficient : poly) coefficient=coefficient*coefficient;
        degree/=2;
    }
    std::copy_n(numerator[0].data.begin(),E::words,output);
    std::copy_n(poly[0].data.begin(),E::words,output+E::words);
    return length;
}
}  // namespace

extern "C" int field_trace(int n, const Word* samples, int degree, Word* out) {
    switch (n) {
        case 1: return evaluate<1>(samples,degree,out);
        case 3: return evaluate<3>(samples,degree,out);
        case 9: return evaluate<9>(samples,degree,out);
        case 27: return evaluate<27>(samples,degree,out);
        case 81: return evaluate<81>(samples,degree,out);
        case 243: return evaluate<243>(samples,degree,out);
        case 729: return evaluate<729>(samples,degree,out);
        default: return -1;
    }
}
