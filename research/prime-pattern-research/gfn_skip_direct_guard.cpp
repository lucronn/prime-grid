// Compare the generated carry templates on extreme raw inputs and wrap seams.
#include <gfn_dither_carry.cuh>
#include <cassert>
#include <cstdio>
#include <random>

using namespace dither_carry;

template<int A>
void check(std::mt19937& rng) {
    constexpr auto plan = parameters<A>();
    constexpr S edges[] = {INT32_MIN, INT32_MIN+1, -1, 0, 1, INT32_MAX-1, INT32_MAX};
    static uint8_t parity[size];
    int mutations = 0;
    for (int trial=0; trial<4096; ++trial) {
        const U index = trial%4 == 0 ? 0 : (trial%4 == 1 ? size-1 : rng()%(size/2));
        const uint16_t draw = uint16_t(4*(rng()%16384)+2);
        U raw[fields];
        oriented::Root back[53]{}, front[53]{};
        for (int j=0; j<fields; ++j) {
            const U q = plan.q[j];
            const int slot = j<6 ? 8*j+(index&7) : 48+j-6;
            raw[j] = trial<28 ? U(edges[(j+trial/4)%7]) : U(rng());
            back[slot] = oriented::encode(1+rng()%(q-1),q);
            front[slot] = oriented::encode(1+rng()%(q-1),q);
        }
        parity[index/2] = rng()&1;
        parity[index/2+size/2] = rng()&1;
        Lift direct{}, paired{};
        lift_at<false,A,true>(raw,parity,1,0,direct,index,back);
        lift_at<true,A,true>(raw,parity,1,0,paired,index,back);
        assert(direct.projection == paired.projection);
        assert(direct.current.parity == paired.current.parity);
        Residues prev{};
        prev.parity = rng()&1;
        for (int j=0; j<5; ++j) {
            assert(direct.current.p[j] == paired.current.p[j]);
            prev.p[j] = index == 0 ? INT32_MIN : S(rng());
        }
        Lift damaged = direct;
        const S h = correction<false,A>(direct,prev,index,draw);
        const S ref = correction<true,A>(paired,prev,index,draw);
        assert(h == ref && direct.parity == paired.parity);
        for (int j=0; j<6; ++j) assert(direct.words[j] == paired.words[j]);
        if (index == 0) {
            // Negating INT_MIN in a single word before extending omits one radix.
            correction<false,A>(damaged,prev,1,draw);
            for (int j=0; j<5; ++j) {
                assert(I(direct.words[j])-damaged.words[j] == 1);
                ++mutations;
            }
        }
        const S last = S(rng()%29)-14;
        U actual[fields], expected[fields];
        static uint8_t bit[size], original[size];
        emit_at<false,A,true>(direct,h,last,actual,bit,1,index,0,front);
        emit_at<true,A,true>(paired,h,last,expected,original,1,index,0,front);
        assert(bit[index] == original[index]);
        for (int j=0; j<fields; ++j) assert(actual[j] == expected[j]);
    }
    assert(mutations == 5120);
    std::printf("Multiplier %d: 4096 carry rows, %d wrap differences detected\n", A, mutations);
}

int main() {
    std::mt19937 rng(20261221);
    check<1>(rng);
    check<3>(rng);
}
