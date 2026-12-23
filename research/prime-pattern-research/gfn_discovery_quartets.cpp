// Sample the physical K functions. The Python reader recovers the affine maps.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <random>
#include <gfn_pair_transform.cuh>

namespace {
using namespace pair_transform;
using namespace pair_transform::detail;
using Row = std::array<S,4>;
constexpr int samples = 64;

S quotient(S y, Root w, bool skip) {
    return skip ? oriented::rounded_high(y,w.quotient) : oriented::high(y,w.quotient);
}

template<int Base, int Depth, int Group, bool Back>
void block(const Bank* bank, S q, int slot, std::mt19937& rng) {
    constexpr int child = 2*Group;
    constexpr bool first_skip = Depth == 1;
    constexpr bool second_skip = !first_skip;
    constexpr bool biased = first_skip || (Base == 8192 && Depth == 2);
    constexpr bool parent_reverse = !Back && Depth == 2 && (Group & 2);
    constexpr bool child_reverse = Depth > 0 && (Group & 1);
    constexpr bool parent_swap = Depth > 0 && (Group & 1);
    constexpr bool parent_direct = Depth < 2 || parent_swap;
    const Root w = layer_roots<Back,Base,Depth>(bank,slot).group[Group];
    const auto roots = layer_roots<Back,Base,Depth+1>(bank,slot);
    const Root u = roots.group[child], v = roots.group[child+1];
    const Row tag{q,w.value,parent_reverse ? v.value : u.value,
                  parent_reverse ? u.value : v.value};
    std::fwrite(tag.data(),sizeof(S),tag.size(),stdout);

    auto parent = [&](S& x, S& y) {
        column_pair<Back,Base,Depth,Group>(x,y,q,bank,w);
    };
    auto children = [&](Row& x) {
        column_pair<Back,Base,Depth+1,child>(x[0],x[1],q,bank,u);
        column_pair<Back,Base,Depth+1,child+1>(x[2],x[3],q,bank,v);
    };

    const S low = Back && biased ? 0 : -q/2;
    std::uniform_int_distribution<S> draw(low,low+q-1);
    for (int test=0; test<samples; ++test) {
        const Row x{draw(rng),draw(rng),draw(rng),draw(rng)};
        Row middle{}, out{};
        std::array<S,6> aux{};
        if constexpr (!Back) {
            constexpr int mask = 2*int(parent_reverse)+int(child_reverse);
            Row run{};
            for (int j=0; j<4; ++j) run[j^mask] = x[j];
            parent(run[0],run[2]);
            parent(run[1],run[3]);
            const Row pre = run;
            children(run);
            aux[0] = quotient(x[2],w,first_skip);
            aux[1] = quotient(x[3],w,first_skip);
            for (int j=0; j<2; ++j) {
                const int branch = j^int(parent_reverse);
                const int i = 2*branch;
                const S sign = parent_reverse && !j ? -1 : 1;
                const S p = pre[i+int(child_reverse)];
                const S y = pre[i+int(!child_reverse)];
                middle[j] = sign*p;
                middle[j+2] = sign*y;
                aux[2+j] = first_skip ? sign*(p>>30) : x[j]>>30;
                aux[4+j] = sign*quotient(y,branch ? v : u,second_skip);
                out[2*j] = sign*(child_reverse ? -run[i+1] : run[i]);
                out[2*j+1] = sign*(child_reverse ? run[i] : run[i+1]);
            }
        } else {
            Row run = x;
            children(run);
            const S delta = Depth == 0 ? x[0]-x[1] : x[1]-x[0];
            aux[0] = quotient(delta,u,first_skip);
            aux[1] = quotient(x[2]-x[3],v,first_skip);
            for (int j=0; j<2; ++j) {
                const S a = run[j], b = run[j+2];
                const S sum = S(U(a)+U(b)-(second_skip ? U(q) : 0u));
                const S diff = parent_direct ? a-b : b-a;
                middle[j] = sum;
                middle[j+2] = diff;
                const S initial = S(U(x[2*j])+U(x[2*j+1])-(biased ? U(q) : 0u));
                aux[2+j] = (first_skip ? sum : initial)>>30;
                aux[4+j] = quotient(diff,w,second_skip);
                parent(run[j],run[j+2]);
                out[j] = run[j+2*int(parent_swap)];
                out[j+2] = run[j+2*int(!parent_swap)];
            }
            if constexpr (Depth == 1) {
                Row fused = x;
                cross_inverse<parent_swap>(fused[0],fused[1],fused[2],fused[3],q,-q,u,v,w);
                assert(run == fused);
            }
        }
        std::fwrite(x.data(),sizeof(S),x.size(),stdout);
        std::fwrite(aux.data(),sizeof(S),aux.size(),stdout);
        std::fwrite(middle.data(),sizeof(S),middle.size(),stdout);
        std::fwrite(out.data(),sizeof(S),out.size(),stdout);
    }
}

template<int Base, int Depth, int Group=0>
void planes(const Bank* bank, S q, std::mt19937& rng) {
    for (int i=0; i<std::min(16,Base); ++i) {
        block<Base,Depth,Group,false>(bank,q,Base+i,rng);
        block<Base,Depth,Group,true>(bank,q,Base+i,rng);
    }
    if constexpr (Group+1 < (1<<Depth)) planes<Base,Depth,Group+1>(bank,q,rng);
}

template<int Base>
void run(const Bank* bank, S q, std::mt19937& rng) {
    planes<Base,0>(bank,q,rng);
    planes<Base,1>(bank,q,rng);
    planes<Base,2>(bank,q,rng);
}
}

int main() {
    std::mt19937 rng(20261222);
    auto bank = std::make_unique<Bank>();
    for (int field=5; field<11; ++field) {
        const S q = primes[field];
        make_roots(bank.get(),q);
        run<2>(bank.get(),q,rng);
        run<32>(bank.get(),q,rng);
        run<512>(bank.get(),q,rng);
        run<8192>(bank.get(),q,rng);
    }
    return std::ferror(stdout) ? 1 : 0;
}
