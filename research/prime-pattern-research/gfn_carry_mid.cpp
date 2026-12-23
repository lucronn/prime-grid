#include <gfn_pair_transform.cuh>
#include <centered.cuh>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>

namespace ref = pair_transform::detail;
namespace now = centered::detail;
using oriented::I;
using oriented::Root;
using oriented::S;
using Words = std::array<S,16>;
using Bounds = std::array<I,10>;
constexpr I R = I(1)<<32;
constexpr I K = R/4;

struct Caps {
    S q;
    Bounds peaks;
};
constexpr Caps caps[] = {
#include <bounds.h>
};

struct Counts {
    int nodes = 0, words = 0, changed = 0, terminal = 0;
    int ties = 0, wrong = 0, bad_seams = 0;
};

// Give every outgoing register the label of its parent node. Read it using
// the actual lane and stride formulas of the next four-level transform.
void seam(Counts& counts) {
    now::TileWord scratch[1088]{};
    for (int lane=0; lane<256; ++lane) {
        Words labels{};
        for (int i=0; i<16; ++i) labels[i] = 1+i/2;
        now::store_middle<256>(labels.data(),scratch,lane,0);
    }
    for (int lane=0; lane<256; ++lane) {
        Words out{};
        int index = lane/16;
        now::load_middle<16>(out.data(),scratch,lane,now::forward_mask(index));
        for (S label: out) {
            assert(label == 1+index/2);
            counts.bad_seams += label != 1+(index^2)/2;
        }
    }
    // The terminal lane receives the same parent register from 16 lanes.
    for (int lane=0; lane<256; ++lane) {
        Words labels{};
        for (int i=0; i<16; ++i) labels[i] = 16*(lane/16)+i;
        now::store_middle<16>(labels.data(),scratch,lane,0);
    }
    for (int lane=0; lane<256; ++lane) {
        Words labels{};
        now::load_middle<1>(labels.data(),scratch,lane,(lane&2)*4);
        for (S label: labels) assert(label==lane);
    }
    std::array<bool,512> seen{};
    for (int block=0; block<512; ++block) {
        int row = now::row_start(now::physical_row(block))-512;
        assert(0 <= row && row < 512 && !seen[row]);
        seen[row] = true;
    }
}

I weighted(I y, Root w, S q) {
    return y*w.value-q*((y*w.quotient+R/2)>>32);
}

void relaxed(const centered::Bank& bank) {
    // Actual encoded roots. Magnitudes are allowed by a reset, but these
    // two independent inputs are excluded by the connected range proof.
    const S q = bank.first[0].value;
    if (q != 1103626241) return;
    const auto bad = [&](Root parent, Root child, I y, I gap, I peak) {
        I a = -3*K/2-1+2*I(q)-weighted(y,parent,q);
        I b = a-gap;
        assert(a < R/2 && b < R/2);
        assert(a-weighted(b,child,q)==peak && peak >= R/2);
    };
    const int first = 512+129/2, second = 8192+6177/2;
    bad(now::layer_roots<false,512,0>(&bank,first).group[0],
        now::layer_roots<false,512,1>(&bank,first).group[1],
        -2141280035,1044,2148047197);
    bad(now::layer_roots<false,8192,0>(&bank,second).group[0],
        now::layer_roots<false,8192,1>(&bank,second).group[1],
        2121271551,4058,2153601413LL);
#ifdef STAGGERED_FOLDS
    // Move the depth-14 fold from offset 0 to 3. The latter has zero inputs.
    // This is a local input to depth 13, with no claim of earlier reachability.
    const Root a = now::layer_roots<false,8192,0>(&bank,8192).group[0];
    const Root b = now::layer_roots<false,8192,1>(&bank,8192).group[0];
    const Root c = now::layer_roots<false,8192,2>(&bank,8192).group[0];
    const I first_sum = K/2-1+weighted(20,a,q);
    const I tail = weighted(56,b,q)+weighted(72,c,q);
    assert(first_sum+tail==2182668821LL && first_sum+tail>=R/2);
    assert(now::half_fold(S(first_sum),-q)+tail==1079042580);
#endif
}

template<int Base, int Depth>
void stage(const centered::Bank& bank, int start, S q, Words& oracle,
           Words& bounds, Bounds& peaks, Counts& counts) {
    constexpr int half = 8>>Depth;
    constexpr int index = (Base == 512 ? 1 : Base == 8192 ? 5 : 9)+Depth;
    auto root = [&](int group) {
        if constexpr (Base == 131072)
            return now::load<Base>(&bank,start,q);
        else
            return now::layer_roots<false,Base,Depth>(&bank,start).group[group];
    };
    for (int g=0; g<(1<<Depth); ++g) {
        Root w = root(g);
        I error = std::abs(R*w.value-I(q)*w.quotient);
        assert(error <= q/2);
        ++counts.nodes;
        for (int pos=0; pos<half; ++pos) {
            const int i = 2*g*half+pos, j = i+half;
            const bool reverse = g&2;
            const int first = reverse ? j : i, second = reverse ? i : j;
            bool fold = Depth%2==0;
#ifdef STAGGERED_FOLDS
            if constexpr (Base==8192)
                fold = Depth==0 || Depth==3 || (Depth==1 && (i==0 || i==1 || i==10 || i==11));
            if constexpr (Base==131072) fold = false;
#endif
            const I plain = fold ? K/2+2*std::abs(q-K) : bounds[first];
            const I limit = plain+(q*(R/2)+I(bounds[second])*error)/R;
            assert(limit < R/2);
            peaks[index] = std::max(peaks[index],limit);
            bounds[i] = bounds[j] = S(limit);
            I x = oracle[first], y = oracle[second];
            if (fold) x -= q*((x+K/2)>>30);
            I z = weighted(y,w,q);
            I a = reverse ? x-z : x+z;
            I b = reverse ? -x-z : x-z;
            assert(std::abs(a) <= limit && std::abs(b) <= limit);
            oracle[i] = S(a);
            oracle[j] = S(b);
        }
    }
    if constexpr (Depth<3 && Base!=131072)
        stage<Base,Depth+1>(bank,start,q,oracle,bounds,peaks,counts);
}

template<int Base>
Words replay(const pair_transform::Bank& old, const centered::Bank& bank,
             int start, S q, S limit, Bounds& peaks, Counts& counts, std::mt19937& rng) {
    Words a{}, b{}, bounds{};
    bounds.fill(limit);
    constexpr S h = K/2;
    const S edge[] = {0,1,-1,limit,-limit,limit-1,1-limit,h,-h,h-1,-h-1,3*h,-3*h,3*h-1,-3*h-1};
    for (int i=0; i<16; ++i) {
        S value = edge[(start+i)%15];
        if (i%3==0 || std::abs(I(value)) > limit)
            value = S(I(rng())%(2*I(limit)+1)-limit);
        b[i] = value;
        a[i] = value%q;
        if (std::abs(I(value))%K == h) {
            I d = (I(value)+h)>>30;
            assert(now::half_fold(value,-q)==I(value)-d*q);
            ++counts.ties;
            counts.wrong += (I(now::half_fold(value,1-q))-now::half_fold(value,-q))%q!=0;
        }
    }
    Words oracle = b;
    stage<Base,0>(bank,start,q,oracle,bounds,peaks,counts);
    constexpr int levels = Base==131072 ? 1 : 4;
    ref::run<false,levels,Base>(a.data(),q,&old,start);
    now::run<false,levels,Base>(b.data(),q,&bank,start);
    assert(b==oracle);
    for (int j=0; j<16; ++j) {
        assert((I(b[j])-a[j])%q == 0);
        counts.changed += b[j]!=a[j];
        ++counts.words;
    }
    if constexpr (Base==131072) {
        ref::terminal(a.data(),q,&old,start);
        now::terminal(b.data(),q,&bank,start);
        for (int j=0; j<16; ++j) {
            assert((I(b[j])-a[j])%q == 0);
            ++counts.terminal;
        }
    }
    return bounds;
}

int main() {
    auto old = std::make_unique<pair_transform::Bank>();
    auto trial = std::make_unique<centered::Bank>();
    std::mt19937 rng(20261221);
    Counts counts;
    seam(counts);
    for (const auto& cap: caps) {
        S q = cap.q;
        ref::make_roots(old.get(),q);
        static_assert(sizeof(*old)==sizeof(*trial));
        std::memcpy(trial.get(),old.get(),sizeof(*trial));
        relaxed(*trial);
        Bounds peaks{cap.peaks[0]};
        for (int row=512; row<1024; ++row) {
            Words limits = replay<512>(*old,*trial,row,q,S(peaks[0]),peaks,counts,rng);
            for (int child=0; child<16; ++child) {
                const int start = 16*row+child;
                [[maybe_unused]] Words next = replay<8192>(*old,*trial,start,q,limits[child],peaks,counts,rng);
#ifdef STAGGERED_FOLDS
                for (int i=0; i<16; ++i)
                    replay<131072>(*old,*trial,16*start+i,q,next[i],peaks,counts,rng);
#endif
            }
        }
#ifndef STAGGERED_FOLDS
        for (int start=131072; start<262144; ++start)
            replay<131072>(*old,*trial,start,q,S(peaks[8]),peaks,counts,rng);
#endif
        assert(peaks==cap.peaks);
    }
    assert(counts.nodes==11*(262144-512) && counts.wrong>0 && counts.bad_seams==4096);
    assert(counts.words==11*(512+8192+131072)*16 && counts.terminal==11*131072*16);
    assert(counts.changed>0);
    std::printf("Nodes %d, words %d, changed %d, terminal %d, ties %d, damaged %d, bad seams %d\n",
                counts.nodes,counts.words,counts.changed,counts.terminal,
                counts.ties,counts.wrong,counts.bad_seams);
}
