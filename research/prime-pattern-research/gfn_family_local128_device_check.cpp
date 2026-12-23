// Differential check of the signed middle boundary, without GPU execution.
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <numeric>
#include <random>
#include <gfn_pair_transform.cuh>
#include <oracle_transform.cuh>

namespace {
using namespace pair_transform;
namespace tr = pair_transform::detail;
constexpr int lanes = 1024, height = 128, columns = 16384;
using Registers = std::array<std::array<S,16>,lanes>;
using Image = std::unique_ptr<U[]>;

namespace reference {
using oracle_transform::Bank;
namespace tr = oracle_transform::detail;
namespace transform {
namespace detail = oracle_transform::detail;
#include <mask.hpp>
}
#include <reference.hpp>
}

// Unroll time instead of launching 32 host threads. Each pass reads only
// the previous pass's sends. The longest dependent path has two shuffles.
using Sends = std::array<std::array<S,16>,32>;
Sends prior{}, current{};
int local, site;

S shuffle(U mask, S word, int distance) {
    assert(mask==0xffffffffu && site<16);
    assert(distance==8 || distance==16 || distance==24);
    current[local][site] = word;
    return prior[local^distance][site++];
}

template<class Function>
void warps(int sites, Function apply) {
    for (int base=0; base<lanes; base+=32) {
        prior = {};
        for (int pass=0; pass<3; ++pass) {
            for (local=0; local<32; ++local) {
                site = 0;
                apply(base+local);
                assert(site==sites);
            }
            if (pass==2) assert(prior==current);
            prior = current;
        }
    }
}
}

#define __shfl_xor_sync shuffle
#include <gfn_family_local128_device.cuh>
#undef __shfl_xor_sync

namespace {
namespace lm = local_middle;

struct Counts {
    int roots = 0, ties = 0, cases = 0;
    int address = 0, forward_root = 0, inverse_root = 0, port = 0;
};

void packet(const Bank* bank, const lm::Packet& packed, Counts& counts) {
    const S q = bank->first[0].value;
    auto check = [&](Root actual, Root expected, bool negate=false) {
        const int sign = negate ? -1 : 1;
        assert(actual.value==sign*expected.value && actual.quotient==sign*expected.quotient);
        ++counts.roots;
    };
    for (int p=0; p<height; ++p) {
        const int start = 32+p/4;
        const auto forward7 = tr::layer_roots<false,32,2>(bank,start);
        const auto forward8 = tr::layer_roots<false,32,3>(bank,start);
        const auto inverse7 = tr::layer_roots<true,32,2>(bank,start);
        const auto inverse8 = tr::layer_roots<true,32,3>(bank,start);
        check(packed.forward7[p],forward7.group[p%4]);
        for (int a=0; a<2; ++a) {
            const int child = 2*(p%4)+a;
            const auto pair = packed.forward8[p][a];
            const Root w = forward8.group[child];
            check(pair.a,w);
            check(pair.b,forward8.group[child^1]);
            check(packed.inverse7[p][a],inverse7.group[p%4],a==p%2);
            for (int v=0; v<2; ++v)
                check(packed.inverse8[p][2*a+v],inverse8.group[child],v==a);
            if (!(child&2)) continue;
            const W tie = (W(1)<<31)/std::gcd(W(1)<<32,W(std::abs(w.quotient)));
            if (tie>=U(q)) continue;
            for (S input : {S(tie),-S(tie)}) {
                S left = input, right = 17;
                tr::split(left,right,w,q,-q,true,true);
                const auto low = lm::eighth<true>(17,input,pair.a,q,0);
                const auto high = lm::eighth<true>(17,input,pair.a,q,1);
                assert(low.stay==left && low.send==right);
                assert(high.stay==right && high.send==left);
                const Root opposite{-w.value,-w.quotient};
                const S wrong = 17+oriented::times(input,opposite,q);
                assert(std::abs(oriented::I(wrong)-left)==q);
                ++counts.ties;
            }
        }
    }
}

void addresses() {
    // The numeric replay reuses field zero's pages. Check all field bases,
    // row prefixes and packed input lines independently of the arithmetic.
    for (int f=0; f<fields; ++f) {
        for (int p=0; p<height; ++p) {
            for (int lane=0; lane<lanes; ++lane) {
                const reference::Outer owner(lane);
                const int base = lm::origin(f,p,lane);
                for (int s=0; s<4; ++s) {
                    for (int j=0; j<4; ++j) {
                        const int column = owner.column(s,4*owner.u+j);
                        const int at = base+s*lm::strip+j*lm::step+lane%32;
                        assert(at==reference::offset(f,p,column));
                        assert(at>=0 && at<words);
                    }
                }
            }
        }
    }
}

// Name shared values by their logical coordinates, bypassing the physical
// pitch and word rotations used by both participants in a transfer.
template<int Stride>
S tag(int lane, int i) {
    const reference::Outer owner(lane);
    if constexpr (Stride==256) return owner.column(owner.u,i)+1;
    if constexpr (Stride==16) return (lane/16)*256+16*i+lane%16+1;
    return 16*lane+i+1;
}

template<int From, int To>
void transfer(Registers& x, int fault=0) {
    constexpr bool boundary = From==256 || To==256;
    lm::TileWord memory[4096]{};
    for (int lane=0; lane<lanes; ++lane) {
        const int put = To==256 ? tr::inverse_mask(lane/16) : 0;
        lm::port<From,true,boundary>(x[lane].data(),memory,lane,put);
    }
    for (int lane=0; lane<lanes; ++lane) {
        const int get = From==256 ? tr::forward_mask(lane/16) : (To==1 ? (lane&2)*4 : 0);
        lm::port<To,false,boundary>(x[lane].data(),memory,lane,get^fault);
    }
}

template<int From, int To>
void ports(Counts& counts) {
    Registers x;
    for (int lane=0; lane<lanes; ++lane) {
        const int mask = To==256 ? 8*(lane/16%2) : 0;
        for (int i=0; i<16; ++i) x[lane][i] = tag<From>(lane,i^mask);
    }
    auto bad = x;
    transfer<From,To>(x);
    transfer<From,To>(bad,4);
    for (int lane=0; lane<lanes; ++lane) {
        const int mask = From==256 ? 4*(lane/16%4) : (To==1 ? 8*(lane/2%2) : 0);
        for (int i=0; i<16; ++i) {
            const S expected = tag<To>(lane,i^mask);
            assert(x[lane][i]==expected);
            counts.port += bad[lane][i]!=expected;
        }
    }
}

void inner(Registers& x, const Bank* table, int p) {
    const S q = table->first[0].value;
    const int first = 512+4*p;
    for (int l=0; l<lanes; ++l) tr::run<false,4,512>(x[l].data(),q,table,first+(l/8)%4);
    transfer<256,16>(x);
    for (int l=0; l<lanes; ++l) tr::run<false,4,8192>(x[l].data(),q,table,16*first+l/16);
    transfer<16,1>(x);
    for (int l=0; l<lanes; ++l) {
        const int start = 256*first+l;
        tr::run<false,1,131072>(x[l].data(),q,table,start);
        tr::terminal(x[l].data(),q,table,start);
    }
    transfer<1,16>(x);
    for (int l=0; l<lanes; ++l) tr::run<true,4,8192>(x[l].data(),q,table,16*first+l/16);
    transfer<16,256>(x);
    for (int l=0; l<lanes; ++l) tr::run<true,4,512>(x[l].data(),q,table,first+(l/8)%4);
}

template<int Order>
void boundary(Image& work, Image& expected, const reference::Weights& roots,
              const lm::Packet& packed, const Bank* bank, const reference::Bank* oracle,
              int p, std::mt19937& draw, Counts& counts) {
    assert(p%4==Order);
    const S q = roots.node[0].value;
    Registers actual, want;
    for (int i=0; i<columns; ++i)
        work[reference::offset(0,p,i)] = U(draw()%(2*U(q)))-U(q);
    reference::enter(want,work,0,p,roots);
    auto forward = [&](bool direct, const lm::Packet& table, int damage) {
        warps(direct ? 12 : 16,[&](int lane) {
            const U* input = work.get()+lm::origin(0,p,lane)+((lane%32)^damage);
            S* x = actual[lane].data();
            if (direct) lm::front<Order,true>(x,input,table,p,lane,q);
            else lm::front<Order,false>(x,input,table,p,lane,q);
        });
        int differences = 0;
        for (int lane=0; lane<lanes; ++lane)
            for (int i=0; i<16; ++i) differences += actual[lane][i]!=want[lane][i];
        return differences;
    };
    auto broken = packed;
    broken.forward7[p] = lm::oriented_root(packed.forward7[p],true);
    counts.address += forward(true,packed,8);
    counts.forward_root += forward(false,broken,0);
    assert(forward(true,packed,0)==0);
    assert(forward(false,packed,0)==0);
    inner(actual,bank,p);
    reference::inner(want,oracle,p);
    assert(actual==want);
    reference::leave(want,expected,0,p,roots);
    auto backward = [&](const lm::Packet& table) {
        for (int i=0; i<columns; ++i) work[reference::offset(0,p,i)] = 0x80000000u;
        warps(16,[&](int lane) {
            lm::back(work.get()+lm::origin(0,p,lane),actual[lane].data(),table,p,lane,q);
        });
        int differences = 0;
        for (int i=0; i<columns; ++i) {
            const int index = reference::offset(0,p,i);
            differences += work[index]!=expected[index];
        }
        return differences;
    };
    assert(backward(packed)==0);
    broken.inverse7[p][0] = lm::oriented_root(packed.inverse7[p][0],true);
    counts.inverse_root += backward(broken);
    ++counts.cases;
}
}

int main() {
    Counts counts;
    addresses();
    ports<256,16>(counts);
    ports<16,1>(counts);
    ports<1,16>(counts);
    ports<16,256>(counts);
    Image work(new U[words]), expected(new U[words]);
    std::mt19937 draw(128);
    auto bank = std::make_unique<Bank>();
    auto oracle = std::make_unique<reference::Bank>();
    for (int f=0; f<fields; ++f) {
        reference::Weights roots;
        roots.prepare(primes[f]);
        tr::make_roots(bank.get(),primes[f]);
        reference::tr::make_roots(oracle.get(),primes[f]);
        const lm::Packet packed = lm::pack(roots.node);
        packet(bank.get(),packed,counts);
        const int base = 4*(31*f/(fields-1));
        boundary<0>(work,expected,roots,packed,bank.get(),oracle.get(),base,draw,counts);
        boundary<1>(work,expected,roots,packed,bank.get(),oracle.get(),base+1,draw,counts);
        boundary<2>(work,expected,roots,packed,bank.get(),oracle.get(),base+2,draw,counts);
        boundary<3>(work,expected,roots,packed,bank.get(),oracle.get(),base+3,draw,counts);
    }
    assert(counts.cases==4*fields && counts.roots==11*height*fields);
    assert(counts.ties==1188 && counts.port==4*columns);
    assert(counts.address>0 && counts.forward_root>0 && counts.inverse_root>0);
    std::printf("Addresses %d, roots %d, signed ties %d, words per route %d\n",
                words,counts.roots,counts.ties,counts.cases*columns);
    std::printf("Fault mismatches: address %d, forward root %d, inverse root %d, port %d\n",
                counts.address,counts.forward_root,counts.inverse_root,counts.port);
}
