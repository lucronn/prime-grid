#include <gfn_pair_transform.cuh>
#include <gfn_dither_carry.cuh>
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <random>

namespace dc = dither_carry;
namespace pt = pair_transform::detail;
using dc::S;
using dc::U;
using dc::W;
using dc::I;
using oriented::Root;
using Words = std::array<U, dc::fields>;
static_assert(sizeof(dc::Residues) == 20);

namespace exchange {
using dc::Residues;
constexpr int threads = 512, warps = 16;
#include <storage.h>

Residues marker(int position) {
    Residues x{};
    for (int j=0; j<5; ++j) x.p[j] = 5*position+j;
    return x;
}

void verify(const CarryStorage& a, int slot, int position) {
    const auto x = load(a, slot);
    for (int j=0; j<5; ++j) assert(x.p[j] == 5*position+j);
}

void check() {
    CarryStorage a{};
    for (int warp=0; warp<warps; ++warp) {
        const int start = 33*warp, first = 4096*warp;
        save(a, start+1, marker(first-2));
        save(a, start, marker(first-1));
        verify(a, start+1, first-2);
        for (int tile=0; tile<128; ++tile) {
            const int swap = 32*(tile&1);
            for (int col=0; col<32; ++col) {
                const int out = start+col+1-(col==31 ? swap : 0);
                save(a, out, marker(first+32*tile+col));
            }
            for (int col=0; col<32; ++col) {
                const int prior = start+col+(col==0 ? swap : 0);
                verify(a, prior, first+32*tile+col-1);
            }
        }
    }
}
} // namespace exchange

struct Weights {
    Root back[53]{}, front[53]{};
    U inverse[53]{};
};

static Weights roots[4];
static uint8_t parity[dc::size], next_bit[dc::size];

U power(U a, U exponent, U q) {
    W result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = result*a % q;
        a = W(a)*a % q;
    }
    return U(result);
}

U mod(I value, U q) {
    return U((value % I(q)+q) % q);
}

void verify_bank(const pair_transform::Bank& bank, int j) {
    constexpr auto plan = dc::parameters<1>();
    static_assert(GFN_BASE_SHIFT == 1 || GFN_BASE_SHIFT == 4);
    constexpr W odd = GFN_BASE_SHIFT == 1 ? 425666959249ULL : 55826137939ULL;
    const U q = plan.q[j];
    const U radix = power(U((odd << GFN_BASE_SHIFT)%q), 4, q);
    const U step = j<6 ? radix : 1;
    W denominator = dc::size/8;
    for (int k=0; k<(j<6 ? 6 : dc::fields); ++k) {
        if (k!=j) denominator = denominator*plan.q[k]%q;
    }
    const U target = power(U((W(1)<<32)%q), j<6 ? 5 : 6, q);
    const U fourth = mod(bank.front[0].b.value, q);
    assert(W(fourth)*fourth%q == q-1);
    for (int key=0; key<16; ++key) {
        const U i = key&7;
        const U sign = key<8 ? fourth : q-fourth;
        const auto front = bank.front[key], back = bank.scaled[key];
        const W expected = power(step, i, q);
        assert(mod(front.a.value, q) == expected);
        assert(mod(front.b.value, q) == expected*sign%q);
        const W factor = denominator*power(step, i+1, q)%q;
        const W old = factor*mod(back.a.value, q)%q;
        if (j<6) assert(old != target);
        assert(old*(j<6 ? 2 : 1)%q == target);
        assert(mod(back.b.value, q) == W(mod(back.a.value, q))*sign%q);
    }
}

void make_weights() {
    auto bank = std::make_unique<pair_transform::Bank>();
    constexpr auto plan = dc::parameters<1>();
    for (int j=0; j<dc::fields; ++j) {
        const U q = plan.q[j];
        pt::make_roots(bank.get(), q);
        verify_bank(*bank, j);
        for (int group=0; group<4; ++group) {
            auto& entry = roots[group];
            for (int i=0; i<(j<6 ? 8 : 1); ++i) {
                const int key = 8*(group&1)+i;
                const int slot = j<6 ? 8*j+i : 48+j-6;
                const auto back = bank->scaled[key];
                const auto front = bank->front[key];
                entry.back[slot] = group>=2 ? back.b : back.a;
                entry.front[slot] = group>=2 ? front.b : (j<6 ? front.a : Root{1,0});
                const U weight = mod(entry.back[slot].value, q);
                assert(weight && mod(I(back.a.value)*back.a.value+I(back.b.value)*back.b.value,q)==0);
                entry.inverse[slot] = power(weight,q-2,q);
            }
        }
    }
}

const Weights& at(U i) {
    return roots[2*(i >= dc::size/2)+((i >> 16)&1)];
}

Words read_words() {
    Words result{};
    for (auto& value: result) {
        long long input;
        assert(std::scanf("%lld", &input)==1);
        value = U(input);
    }
    return result;
}

// Restore the exact signed alias selected by the compiled physical root.
template<int A, bool Weighted>
int prepare(dc::Lift& lift, const Words& desired, U index) {
    constexpr auto plan = dc::parameters<A>();
    const auto& weights = at(index);
    Words raw = desired;
    int shift = 0;
    if constexpr (Weighted) {
        for (int j=0; j<dc::fields; ++j) {
            const U q = plan.q[j];
            const int slot = j<6 ? 8*j+(index&7) : 48+j-6;
            raw[j] = mod(I(S(desired[j]))*weights.inverse[slot],q);
            const auto root = weights.back[slot];
            const I quotient = (I(raw[j])*root.quotient+(I(1)<<31)) >> 32;
            const I restored = I(raw[j])*root.value-quotient*q;
            assert(restored == oriented::times(S(raw[j]),root,q));
            assert(4*std::abs(restored) <= 3*I(q));
            const I diff = restored-S(desired[j]);
            assert(diff % q == 0);
            if (j<6) shift += 2*int(diff/q);
        }
    }
    dc::lift_at<!Weighted,A,Weighted>(raw.data(),parity,1,0,lift,index,weights.back);
    return shift;
}

template<int A, bool Weighted>
int check(U i, uint16_t draw, int h, int previous, int bit,
          const Words& prior, const Words& row, const Words& expected) {
    constexpr auto plan = dc::parameters<A>();
    dc::Lift x{}, prev{};
    const int old_shift = prepare<A,Weighted>(prev, prior, (i-1)&(dc::size-1));
    const int shift = prepare<A,Weighted>(x, row, i);
    const S correction = dc::correction<!Weighted,A>(x, prev.current, i, draw);
    assert(correction == h-A*shift && std::abs(correction) <= 28);
    Words output{};
    const auto& weights = at(i);
    dc::emit_at<!Weighted,A,Weighted>(x, correction, previous-A*old_shift, output.data(),
                                next_bit, 1, i, 0, weights.front);
    assert(next_bit[i] == bit);
    for (int j=0; j<dc::fields; ++j) {
        const int slot = j<6 ? 8*j+(i&7) : 48+j-6;
        const int weight = Weighted ? weights.front[slot].value : 1;
        assert(mod(S(output[j]), plan.q[j]) == mod(I(expected[j])*weight, plan.q[j]));
    }
    return shift != 0;
}

template<int A>
void damaged() {
    std::mt19937 rng(20261221+A);
    for (int trial=0; trial<1024; ++trial) {
        U i = trial%2 ? rng()&(dc::size-1) : 0;
        const auto& weights = at(i);
        Words raw{}, output{};
        for (auto& word: raw) word = rng();
        dc::Lift x{};
        dc::Residues prev{};
        for (auto& p: prev.p) p = i ? S(rng()) : INT32_MIN;
        dc::lift_at<false,A,true>(raw.data(),parity,1,0,x,i,weights.back);
        const S h = dc::correction<false,A>(x,prev,i,uint16_t(4*(rng()%16384)+2));
        dc::emit_at<false,A,true>(x,h,S(rng()),output.data(),next_bit,1,i,0,weights.front);
        assert(next_bit[i] <= 1);
    }
}

int main() {
    exchange::check();
    make_weights();
    U i;
    int a, low, high, draw, h, prev, bit, rows=0, changed=0;
    while (std::scanf("%d %u %d %d %d %d %d %d",&a,&i,&low,&high,&draw,&h,&prev,&bit)==8) {
        assert(i<dc::size && (a==1 || a==3));
        parity[i/2] = uint8_t(low);
        parity[i/2+dc::size/2] = uint8_t(high);
        const auto prior = read_words(), current = read_words(), expected = read_words();
        if (a==1) {
            check<1,false>(i,draw,h,prev,bit,prior,current,expected);
            changed += check<1,true>(i,draw,h,prev,bit,prior,current,expected);
        } else {
            check<3,false>(i,draw,h,prev,bit,prior,current,expected);
            changed += check<3,true>(i,draw,h,prev,bit,prior,current,expected);
        }
        ++rows;
    }
    assert(rows==1024 && changed>0);
    damaged<1>();
    damaged<3>();
    std::printf("%d probes, %d field checks, %d changed even lifts, 2048 damaged rows\n",
                rows, 2*dc::fields*rows, changed);
}
