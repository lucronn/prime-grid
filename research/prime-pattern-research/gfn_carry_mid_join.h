// Materialize the ordinary inverse in wide integers using the original scalar
// root table. This path has neither stripe storage nor delayed products.
namespace reference {
template<int Base, int Depth>
void wide_join(S* data, S q, const Bank* table, int start) {
    using I = std::int64_t;
    const auto roots = detail::layer_roots<true,Base,Depth>(table,start);
    constexpr int half = 8>>Depth;
    for (int g=0; g<(1<<Depth); ++g) {
        const auto w = roots.group[g];
        for (int i=2*g*half; i<2*g*half+half; ++i) {
            const I a = data[i], b = data[i+half];
            I v = a+b;
            const I delta = (Depth<2 || (g&1)) ? a-b : b-a;
            assert(std::abs(v)<(I(1)<<31) && std::abs(delta)<(I(1)<<31));
            if (Depth%2) v -= q*((v+(I(1)<<29))>>30);
            const I h = (delta*w.quotient+(I(1)<<31))>>32;
            const I z = delta*w.value-h*q;
            assert(std::abs(z)<(I(1)<<31));
            data[i] = S(g&1 ? z : v);
            data[i+half] = S(g&1 ? v : z);
        }
    }
    if constexpr (Depth>0) wide_join<Base,Depth-1>(data,q,table,start);
}

void centered_inverse(U* data, const Bank* table) {
    const S q = table->first[0].value;
    for (int first=0; first<4096; first+=16) {
        std::array<Lane,512> words{};
        for (int lane=0; lane<512; ++lane) {
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i) words[lane][i] = S(data[pos+i*32*4096]);
            wide_join<32,3>(words[lane].data(),q,table,32+lane/16);
        }
        transpose<16,256,false>(words);
        for (int lane=0; lane<512; ++lane)
            wide_join<2,3>(words[lane].data(),q,table,2+lane/256);
        exchange_columns<true>(words);
        for (int lane=0; lane<512; ++lane) {
            scalar_run<true,1,1>(words[lane].data(),q,table,1+8*(lane/256)+(lane&7));
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i)
                data[pos+(i^(5*(lane/256)))*32*4096] = U(words[lane][i]);
        }
    }
}
} // namespace reference

namespace aliases {
using W = std::uint32_t;
using I = std::int64_t;

inline int difference(W old, W now, I q, I limit) {
    const I a = scale_oracle::signed_word(old), b = scale_oracle::signed_word(now);
    assert(std::abs(a)<=limit && std::abs(b)<=limit);
    assert((b-a)%q==0);
    return int((b-a)/q);
}

inline int compare(const std::vector<W>& old, const std::vector<W>& now, bool before) {
    int changed = 0;
    for (std::size_t i=0; i<old.size(); ++i) {
        const I q = scale_oracle::primes[i/scale_oracle::length];
        changed += difference(old[i],now[i],q,before ? q-1 : 2096911860)!=0;
    }
    return changed;
}
} // namespace aliases
