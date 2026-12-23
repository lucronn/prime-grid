// Signed-word checks against ordered products and the original layer schedule.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>
#include <gfn_pair_transform.cuh>
#include <reference.hpp>
#include <padded.hpp>

namespace {
using namespace pair_transform;
using oriented::I;
using Lane = std::array<S,16>;
namespace tr = pair_transform::detail;
constexpr int threads = 512, width = 32;
constexpr I R = I(1)<<32;
constexpr S threshold = R/7;
#include <movement.hpp>

template<int From, int To>
void check_exchange() {
    constexpr bool forward = From>To;
    std::array<Lane,256> x, y;
    padded::TileWord buffer[1088];
    for (int lane=0; lane<256; ++lane) {
        for (int i=0; i<16; ++i) x[lane][i] = 16*lane+i;
        const int index = forward ? 0 : mask<From,false>(lane);
        padded::store_middle<From>(x[lane].data(),buffer,lane,index);
    }
    vector_transpose<From,To,forward>(x);
    for (int fault=0; fault<2; ++fault) {
        buffer[0].v[0] ^= fault;
        int wrong = 0;
        for (int lane=0; lane<256; ++lane) {
            const int index = forward ? mask<To,true>(lane) : 0;
            padded::load_middle<To>(y[lane].data(),buffer,lane,index);
            for (int i=0; i<16; ++i) wrong += x[lane][i]!=y[lane][i];
        }
        assert(wrong==fault);
    }
}

S mod(I x, S q) {
    return S((x%q+q)%q);
}

S root_at(int slot, S q, U generator) {
    int exponent = 1;
    for (int bit=0; bit<17; ++bit)
        exponent |= ((slot>>bit)&1)<<(17-bit);
    return S(dither_ntt::detail::power(generator,exponent,q));
}

Lane ordered(const Lane& input, S q, S w, S inverse_scale) {
    Lane result{};
    for (int base : {0,8}) {
        for (int i=0; i<8; ++i) {
            for (int j=0; j<8; ++j) {
                const S product = mod(I(input[base+i])*input[base+j],q);
                const S weight = i+j<8 ? 1 : (base ? -w : w);
                S& value = result[base+(i+j)%8];
                value = mod(value+I(product)*weight,q);
            }
        }
    }
    for (S& v : result) v = mod(I(v)*inverse_scale,q);
    return result;
}

void verify_terminal(Lane input, S q, const Bank* bank, int slot, U generator,
                     S inverse_scale, std::array<int,3>& faults) {
    const int start = deep+slot;
    const S w = root_at(slot,q,generator);
    const S inv = S(dither_ntt::detail::power(w,q-2,q));
    const Root root = tr::load<deep>(bank,start+deep,q);
    assert(mod(root.value,q)==w);
    assert(mod(tr::load<deep,true>(bank,start,q).value,q)==inv);
    assert(mod(tr::load<deep>(bank,start,q).value,q)==((slot&2) ? inv : w));
    Lane squares = input;
    tr::square8<false>(squares.data(),root,q);
    tr::square8<true>(squares.data()+8,root,q);
    const Lane expected = ordered(input,q,w,inverse_scale);
    for (int i=0; i<16; ++i) assert(mod(squares[i],q)==expected[i]);
    const Lane wrong_root = ordered(input,q,inv,inverse_scale);
    const Lane wrong_scale = ordered(input,q,w,1);
    faults[0] += wrong_root!=expected;
    faults[1] += wrong_scale!=expected;

    Lane old = input, trial = input, mixed = input;
    tr::old_terminal(old.data(),q,bank,start);
    tr::terminal(trial.data(),q,bank,start);
    tr::mixed_terminal(mixed.data(),q,bank,start);
    for (int i=0; i<8; ++i) {
        const I a = expected[i], b = expected[i+8];
        const S sum = mod(a+b,q), diff = mod((a-b)*inv,q);
        for (const auto& actual : {old,trial,mixed}) {
            assert(mod(actual[i],q)==sum && mod(actual[i+8],q)==diff);
            const I bound = (5*I(q)>=R ? 10 : 13)*I(q)/8;
            for (S value : {actual[i],actual[i+8]})
                assert(q-bound<=value && value<=bound);
        }
    }
}

template<bool Inverse, int Base>
void compare_layers(Lane input, S q, const Bank* bank, int slot, int& faults) {
    constexpr int levels = Base==deep ? 1 : 4;
    const int start = Base+slot%Base;
    Lane old = input, trial = input;
    tr::old_run<Inverse,levels,Base>(old.data(),q,bank,start);
    tr::run<Inverse,levels,Base>(trial.data(),q,bank,start);
    assert(old==trial);
    std::swap(input[0],input[8]);
    tr::run<Inverse,levels,Base>(input.data(),q,bank,start);
    faults += input!=old;
}

void exercise(S q, Bank* bank) {
    tr::make_roots(bank,q);
    const U generator = dither_ntt::detail::root_of_order(2*length,q);
    const S inv = S(dither_ntt::detail::power(U(R%q),q-2,q));
    assert(mod(R*inv,q)==1);
    for (S side : {-1,1}) {
        for (S step : {-1,0,1}) {
            const S z = side*(1<<29)+step;
            const S d = (z+(1<<29))>>30;
            assert(d==(z>=(1<<29))-(z<-(1<<29)));
        }
    }
    const S limit = S((5*I(q)>=R ? 12 : 15)*I(q)/8);
    const S bias = S((5*I(q)>=R ? 10 : 13)*I(q)/8);
    std::mt19937 rng(20261221u+q);
    std::array<int,3> faults{};
    for (int test=0; test<32; ++test) {
        const int slot = test<8 ? test : (test<16 ? deep-1-(test-8) : int(rng()%deep));
        const S jumps[] = {threshold-1, threshold, threshold+1, q/2, q/2+1, 1<<29,
                           (1<<29)-1, 0};
        Lane x, reverse;
        I term = 1;
        for (int i=0; i<16; ++i) {
            if (test<2) x[i] = test ? -limit : limit;
            else if (test<4) x[i] = ((i+test)&1) ? -limit : limit;
            else if (test<8) x[i] = (i<8 ? 1 : -1)*jumps[(i+test)%8];
            else if (test<10) {
                x[i] = S(term);
                if (test==9 && (i==0 || i==7 || i==15)) x[i] -= q;
                term = term*17%q;
            } else x[i] = S(I(rng())%(2*I(limit)+1)-limit);
            reverse[i] = test<8 ? (((i+test)&1) ? bias : q-bias)
                                : S(I(rng())%(2*I(bias)-q+1)+q-bias);
            const S d = (x[i]>threshold)-(x[i]<-threshold);
            assert(tr::center7(x[i],q)==x[i]-d*q);
        }
        compare_layers<false,512>(x,q,bank,slot,faults[2]);
        compare_layers<false,8192>(x,q,bank,slot,faults[2]);
        compare_layers<false,deep>(x,q,bank,slot,faults[2]);
        compare_layers<true,8192>(reverse,q,bank,slot,faults[2]);
        compare_layers<true,512>(reverse,q,bank,slot,faults[2]);
        verify_terminal(x,q,bank,slot,generator,inv,faults);
    }
    for (int hits : faults) assert(hits>=10);
}

S fourth(S x, S q) {
    return S(x-((I(x)+(I(1)<<29))>>30)*q);
}

void sparse(const Bank* bank) {
    constexpr S q = 1226309633;
    assert(bank->first[0].value==q);
    // Two column blocks suffice. All blocks after the first have zero input.
    std::array<U,16384> first{}, empty{}, first_out{}, empty_out{};
    for (int i=0; i<16; ++i) first[i] = U(i<8 ? 755470519-q : 316968819);
    column_pair<false,32>(first_out.data(),first.data(),bank);
    column_pair<false,32>(empty_out.data(),empty.data(),bank);
    const int physical = tr::physical_row(0);
    const int row = tr::row_start(physical);
    assert(row==512 && physical==0);
    std::array<Lane,256> x;
    for (int lane=0; lane<256; ++lane) {
        const int outer = tr::outer_lane(lane);
        for (int i=0; i<16; ++i) {
            const int offset = outer+256*(i^tr::forward_mask(row));
            x[lane][i] = S((offset<16 ? first_out : empty_out)[offset%16]);
        }
        tr::run<false,4,512>(x[lane].data(),q,bank,row);
    }
    vector_transpose<256,16,true>(x);
    for (int lane=0; lane<256; ++lane)
        tr::run<false,4,8192>(x[lane].data(),q,bank,row*16+lane/16);
    vector_transpose<16,1,true>(x);
    Lane& v = x[1];
    tr::run<false,1,deep>(v.data(),q,bank,deep+1);
    for (int i=0; i<8; ++i) assert(v[i]==536871053 && v[i+8]==-252239648);
    const I a = fourth(v[0],q), b = fourth(v[8],q);
    const S c = oriented::finish(8*a*a,q), d = oriented::finish(8*b*b,q);
    const I delta = I(c)-fourth(d,q);
    assert(delta==2154903495 && delta>INT32_MAX);
    const U generator = dither_ntt::detail::root_of_order(2*length,q);
    const S inv = S(dither_ntt::detail::power(U(R%q),q-2,q));
    std::array<int,3> faults{};
    verify_terminal(v,q,bank,1,generator,inv,faults);
    std::cout << "Sparse row 7, constant-four raw, folded second and widened difference "
              << c << ' ' << d << ' ' << fourth(d,q) << ' ' << delta << '\n';
}
} // namespace

int main() {
    check_exchange<256,16>();
    check_exchange<16,1>();
    check_exchange<1,16>();
    check_exchange<16,256>();
    std::vector<Bank> bank(1);
    int count = 0;
    for (S q; std::cin>>q; ++count) exercise(q,bank.data());
    assert(count==121);
    sparse(bank.data());
    std::cout << "Fields, terminal panels, signed layer words, ordered products "
              << count << ' ' << count*32 << ' ' << count*32*5*16
              << ' ' << count*32*128 << '\n';
}
