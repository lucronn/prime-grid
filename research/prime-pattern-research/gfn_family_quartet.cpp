// Direct polynomial evaluation of every physical 16-word run.
// The reference computes natural roots by bit reversal with no bank lookups.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <gfn_pair_transform.cuh>

namespace {
using namespace pair_transform;
using oriented::I;
using dither_ntt::detail::power;
using Lane = std::array<S,16>;
constexpr I R = I(1)<<32;
constexpr I limit = R/2;
constexpr int bases[] = {2,32,512,8192};

S residue(I x, S q) {
    const S r = S(x%q);
    return r<0 ? r+q : r;
}

Root head_at(const Bank& bank, int base, int i) {
#if !PACKED_CASE
    if (base==512) return bank.scaled[i].a;
#endif
    return bank.first[2+2*((base-2)/15)+i];
}

S restoring(const Bank& bank, int i) {
#if PACKED_CASE
    return head_at(bank,8192,i).value;
#else
    return bank.scaled[i/16].b.value;
#endif
}

int reverse(int i, int width) {
    int x = 0;
    for (int b=1; b<width; b*=2) {
        x = 2*x+(i&1);
        i >>= 1;
    }
    return x;
}

template<int Base>
Lane evaluate(Lane x, S q, const Bank& bank, int i) {
    const detail::ColumnWords v{x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],
                                x[8],x[9],x[10],x[11],x[12],x[13],x[14],x[15]};
    const auto y = detail::column_run<false,4,Base>(v,q,&bank,Base+i);
    return {y.r0,y.r1,y.r2,y.r3,y.r4,y.r5,y.r6,y.r7,
            y.r8,y.r9,y.r10,y.r11,y.r12,y.r13,y.r14,y.r15};
}

int sign(int base, int j) {
    if (base<8192) return (j&4) ? -1 : 1;
    // Derived by scattering the four raw signs back through XOR h.
    static constexpr int scattered[4][4] = {
        {1,-1,1,-1}, {-1,-1,-1,-1}, {1,-1,-1,1}, {-1,-1,1,1}
    };
    const int split = (PACKED_CASE ? (j&4) : (SHARED_D13 && (j&8))) ? -1 : 1;
    return split*scattered[j/4][j%4];
}

struct Stats {
    int outputs=0, negative=0, missing=0, sibling=0, damaged=0;
};

template<int Base>
void check(const Bank& bank, S q, std::mt19937& rng, Stats& stats) {
    constexpr int width = 16*Base;
    const U z = dither_ntt::detail::root_of_order(2*width,q);
    const S rinv = S(power(U(R%q),q-2,q));
    const S target = S(power(U(R%q),4+PACKED_CASE,q));
    for (int i=0; i<Base; ++i) {
        Lane natural, physical;
        for (int j=0; j<16; ++j) {
            const S value = S(rng()%q);
            natural[j] = j==0 ? 1-q : (j==15 ? q-1 : (j&1 ? -value : value));
            physical[j ^ ((i&3)*4)] = natural[j];
        }
        const auto result = evaluate<Base>(physical,q,bank,i);
        const S scale = Base==8192 ? restoring(bank,i) : head_at(bank,Base,i).value;
        S gain = residue(I(scale)*rinv,q);
        if (Base==8192 && PACKED_CASE) gain = residue(I(gain)*rinv,q);
        I product = 1;
        if constexpr (Base==8192) {
            for (int b : {2,32,512}) product = product * head_at(bank,b,i/(Base/b)).value % q;
            assert(residue(product*scale,q)==target);
        }
        for (int j=0; j<16; ++j) {
            const S lambda = S(power(z,1+2*reverse(16*i+j,width),q));
            I value = 0;
            for (int k=15; k>=0; --k) value = (value*lambda+natural[k])%q;
            // The two input swaps contribute lambda^(-8) and lambda^(-4).
            // The two reversed splits add 1/w, with w = +/-lambda^stride.
            const int shift = (i&3)*4 + ((j&8) ? 2 : 0) + ((j&4) ? 1 : 0);
            const bool flip = ((j&10)==10) != ((j&5)==5);
            const S factor = S(power(lambda,2*width-shift,q));
            const int branch = sign(Base,j);
            const S expected = residue((value*factor%q)*gain*(flip ? -branch : branch),q);
            assert(residue(result[j],q)==expected);
            ++stats.outputs;
            if constexpr (Base==8192) {
                const int global = 16*i+j;
                const int accumulated = branch * sign(2,(global>>12)&15)
                     * sign(32,(global>>8)&15) * sign(512,(global>>4)&15);
                stats.negative += accumulated < 0;
                const S wrong = restoring(bank,i^16);
                stats.missing += expected && residue(product*R,q)!=target;
                stats.sibling += expected && residue(product*wrong,q)!=target;
                // Independently express the scattered sign as a Boolean formula.
                const int h = j/4;
                const int layer_sign = PACKED_CASE ? h%2 : (SHARED_D13 && (j&8));
                const int odd = ((j|h)&1) ^ ((j&h&2)>>1) ^ layer_sign;
                assert(branch==(odd ? -1 : 1));
            }
        }
        if (i<8) {
            std::swap(physical[1],physical[3]);
            const auto bad = evaluate<Base>(physical,q,bank,i);
            for (int j=0; j<16; ++j)
                stats.damaged += residue(result[j],q)!=residue(bad[j],q);
        }
    }
}

void corners(const Bank& bank, S q) {
    for (int i : {0,1,510,511}) {
        const Root head = head_at(bank,512,i);
        const RootTwin tail = bank.twins[7*34+i];
        for (int mask=0; mask<16; ++mask) {
            const auto value = [mask](int bit) { return S(mask&bit ? limit-1 : -limit); };
            S a=value(1), c=value(2), b=value(4), d=value(8);
            detail::quartet(a,c,b,d,head,tail,-2*head.value,q);
            assert(100*std::max({std::abs(I(a)),std::abs(I(c)),std::abs(I(b)),std::abs(I(d))})
                   <= 69*I(q));
            const S h=q/2;
            a=value(1); c=value(2); b=value(4); d=value(8);
            detail::quartet(a,c,b,d,{h,h},{{h,h},{h,h}},-2*h,q);
#if PACKED_CASE
            a=std::max(S(1-limit),value(1)); c=value(2); b=value(4); d=value(8);
            detail::unit_quartet<false>(a,c,b,d,{{h,h},{h,h}},h,q);
            const U adjust = U(q-2)*U(-limit)+(1u<<31);
            assert(detail::unit_finish(limit,adjust,q)==detail::quartet_finish(-limit,q)+1);
#endif
        }
    }
}
} // namespace

int main() {
#if PACKED_CASE
    static_assert(sizeof(Bank)==2831232);
#else
    static_assert(sizeof(Bank)==3093376);
    static_assert(offsetof(Bank,scaled)==17488*8 && offsetof(Bank,extra)==2831232);
#endif
    std::vector<Bank> storage(1);
    Bank& bank = storage.front();
    std::mt19937 rng(202612237);
    Stats stats;
    S q;
    int fields_seen = 0;
    while (std::cin >> q) {
        detail::make_roots(&bank,q);
        for (int base : bases) {
            for (int i=0; i<std::min(base,512); ++i) {
                S expected;
                assert(std::cin>>expected);
                const S actual = base==8192 ? restoring(bank,16*i) : head_at(bank,base,i).value;
                assert(actual==expected);
            }
        }
        corners(bank,q);
        check<2>(bank,q,rng,stats);
        check<32>(bank,q,rng,stats);
        check<512>(bank,q,rng,stats);
        check<8192>(bank,q,rng,stats);
        ++fields_seen;
    }
    assert(std::cin.eof() && fields_seen==64 && stats.outputs==64*8738*16);
    assert(stats.missing && stats.sibling && stats.damaged);
    std::cout << "Shared d13 " << SHARED_D13 << ", polynomial outputs " << stats.outputs
              << ", negative selectors " << stats.negative << ", omitted restore " << stats.missing
              << ", wrong parent " << stats.sibling << ", swapped inputs " << stats.damaged << '\n';
}
