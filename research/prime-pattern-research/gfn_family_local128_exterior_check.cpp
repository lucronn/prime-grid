// Host differential for the actual 128-row CUDA helper bodies.
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <numeric>
#include <vector>
#include <gfn_discovery_direct_exit.cuh>
#include <gfn_pair_transform.cuh>

namespace {
struct Index { int x, y; };
Index threadIdx{}, blockIdx{};
bool capture, wrong_shuffle;
int ready, site;
int messages[1024][7];

// First collect the six independent transfers. The next pass can form h.
// Only the final pass consumes all seven messages and commits output.
int __shfl_sync(unsigned mask, int value, int src) {
    assert(mask==~0u && site<7 && 0<=src && src<32);
    const int lane = threadIdx.x;
    const int j = site++;
    if (j>=ready) {
        messages[lane][j] = value;
        return 0;
    }
    assert(messages[lane][j]==value);
    if (wrong_shuffle) src = (lane+31)%32;
    return messages[(lane&~31)+src][j];
}

unsigned __shfl_xor_sync(unsigned mask, unsigned value, int delta) {
    return unsigned(__shfl_sync(mask,int(value),(threadIdx.x%32)^delta));
}

void __syncwarp(unsigned mask) { assert(mask==~0u); }
} // namespace

// The standalone kernels have a single fence. Fill the shared array, then
// repeat those identical writes while reading from the completed array.
#define __device__
#define __forceinline__ inline
#define __global__
#define __launch_bounds__(...)
#define __shared__ static
#define __syncthreads() do { if (capture) return; } while (false)
#include "exterior.hpp"

namespace {
using namespace local_exterior;
namespace ref {
using oriented::W;
constexpr int height = rows, columns = columns_per_row;
#include "reference.hpp"
}

Storage state;
uint8_t bits[length], packed_bits[length], next_bits[length];
uint16_t draws[length], packed_draws[length];
// The backing arrays are sparse. Touch only the selected strips in each field.
U source[fields*length], result[fields*length];

U mix(U x) {
    x = (x^(x>>16))*0x7feb352du;
    x = (x^(x>>15))*0x846ca68bu;
    return x^(x>>16);
}

template<int Lanes, class F>
void fenced(F action) {
    for (bool first : {true,false}) {
        capture = first;
        for (threadIdx.x=0; threadIdx.x<Lanes; ++threadIdx.x) action();
    }
}

void addresses() {
    for (int b=0; b<=blocks; ++b) assert(begin_strip(b)==ref::begin_strip(b));
    int unswapped = 0;
    for (int i=0; i<length; ++i) {
        // Rebuild the 32-column tile from the original bit groups.
        const int f = i%fields, r = i/columns_per_row, c = i%columns_per_row;
        const int tile = 128*(c/4096)+32*((c/8)%4)+(c/32)%32;
        const int within = 8*((c/1024)%4)+c%8;
        const int actual = offset(f,r,c);
        assert(actual==((tile*fields+f)*rows+r)*32+within);
        unswapped += actual!=((c/32*fields+f)*rows+r)*32+c%32;
        assert(side(i)==ref::side(i));
    }
    assert(unswapped==length*3/4);
    for (int f=0; f<fields; ++f) {
        for (int row=0; row<rows; ++row) {
            assert(edge_slot(row)==ref::edge_slot(row));
            for (int c=0; c<8; ++c) {
                assert(handoff<8>(f,row,c)==ref::handoff<8>(f,row,c));
                assert(scratch<8>(f,row/8,row%8,c)==ref::scratch<8>(f,row/8,row%8,c));
                if (c<2) {
                    assert(handoff<2>(f,row,c)==ref::handoff<2>(f,row,c));
                    assert(scratch<2>(f,row/8,row%8,c)==ref::scratch<2>(f,row/8,row%8,c));
                }
            }
        }
    }
    std::printf("Work addresses, unswapped mismatches %d %d\n",length,unswapped);
}

void sidecars() {
    for (int i=0; i<length; ++i) {
        bits[i] = mix(i)&1;
        draws[i] = uint16_t(8*(mix(i+length)%8192)+4);
    }
    for (blockIdx.y=0; blockIdx.y<32; ++blockIdx.y) {
        for (blockIdx.x=0; blockIdx.x<512; ++blockIdx.x) {
            fenced<128>([] { convert<false>(packed_bits,bits); });
            fenced<128>([] { convert<false>(packed_draws,draws); });
            fenced<128>([] { convert<true>(next_bits,packed_bits); });
        }
    }
    int missing_half = 0;
    for (int i=0; i<length; ++i) {
        const int p = ref::side(i);
        assert(packed_bits[p]==bits[i] && packed_draws[p]==draws[i] && next_bits[i]==bits[i]);
        const U want = (i&1) ? 0 : bits[i/2]^bits[(i+length)/2];
        assert(diagonal(packed_bits,i)==want);
        missing_half += !(i&1) && want!=bits[i/2];
    }
    assert(missing_half>0);
    std::printf("Sidecar entries, mismatches omitting upper parity %d %d\n",length,missing_half);
}

template<bool Back, int Depth=0>
int compare_roots(const Table& table, const ref::Weights& reference) {
    int differences = 0;
    for (int p=0; p<(1<<Depth); ++p) {
        const Root a = table.weight<Back,Depth>(p);
        const Root b = reference.get(Depth,p,Back);
        differences += a.value!=b.value || a.quotient!=b.quotient;
    }
    if constexpr (Depth<6) differences += compare_roots<Back,Depth+1>(table,reference);
    return differences;
}

// A scalar column has no shared-memory transpose. Use the reference's
// natural roots and apply the physical masks only at the layer boundary.
template<bool Back>
void scalar(S* x, const ref::Weights& reference) {
    const auto outer = [&] {
        for (int a=0; a<8; ++a) {
            S v[16];
            for (int i=0; i<16; ++i) v[i] = x[8*i+a];
            reference.levels<Back,0,4>(v,0);
            for (int i=0; i<16; ++i) x[8*i+a] = v[i];
        }
    };
    if (!Back) outer();
    for (int p=0; p<16; ++p) {
        S v[8];
        for (int j=0; j<8; ++j) v[j] = x[8*p+(Back ? j : j^(2*(p&3)))];
        reference.levels<Back,4,3>(v,p);
        for (int j=0; j<8; ++j) x[8*p+(Back ? j^(4*(p&1)) : j)] = v[j];
    }
    if (Back) outer();
}

template<bool Back>
void endpoints(int f, int first, const ref::Weights& reference) {
    S expected[8][rows];
    for (int c=0; c<8; ++c) {
        for (int r=0; r<rows; ++r) {
            const int i = r*columns_per_row+first+c;
            const int loc = Back ? ref::offset(f,r,first+c) : f*length+i;
            expected[c][r] = S(mix(loc)%3001)-1500;
            source[loc] = U(expected[c][r]);
        }
        scalar<Back>(expected[c],reference);
    }
    blockIdx = {first/8,f};
    fenced<64>([] { columns<Back>(result,source,state.roots); });
    for (int c=0; c<8; ++c) {
        for (int r=0; r<rows; ++r) {
            const int i = r*columns_per_row+first+c;
            const int out = Back ? direct_exit::Layout<>::source(i)+f*16384 : ref::offset(f,r,first+c);
            assert(S(result[out])==expected[c][r]);
            result[out] = ~result[out];
            if (!Back) state.data[ref::handoff<8>(f,r,c)] = source[f*length+i];
        }
    }
    // Separate arrays model all reads completing before a warp overwrite.
    U scratch[fields*group] = {};
    for (int lane=0; lane<64; ++lane) {
        if (Back) three<true,8>(scratch,source,state.roots,f,lane,first);
        else four<false,8>(scratch,state.data,state.roots,f,lane,first);
    }
    for (int lane=0; lane<64; ++lane) {
        if (Back) four<true,8>(state.data,scratch,state.roots,f,lane,first);
        else three<false,8>(result,scratch,state.roots,f,lane,first);
    }
    for (int c=0; c<8; ++c) {
        for (int r=0; r<rows; ++r) {
            const U x = Back ? state.data[ref::handoff<8>(f,r,c)] : result[ref::offset(f,r,first+c)];
            assert(S(x)==expected[c][r]);
        }
    }
    if (Back) {
        for (int l=0; l<16; ++l) three<true,2>(state.data,source,state.roots,f,l,first+6);
        for (int l=0; l<16; ++l) four<true,2>(state.data,state.data,state.roots,f,l,first+6);
        for (int c=0; c<2; ++c)
            for (int r=0; r<rows; ++r) assert(S(state.data[ref::handoff<2>(f,r,c)])==expected[c+6][r]);
    }
}

void transforms() {
    int damaged = 0, ties = 0;
    for (int f=0; f<fields; ++f) {
        ref::Weights reference;
        const S q = direct::parameters<1>().q[f];
        reference.prepare(q);
        const int* slots = ref::slot+f*rows;
        for (int n=0; n<rows; ++n) state.roots[slots[n]] = reference.node[n];
        const Table table(state.roots,f);
        assert(!compare_roots<false>(table,reference) && !compare_roots<true>(table,reference));
        std::swap(state.roots[slots[1]],state.roots[slots[2]]);
        damaged += compare_roots<false>(table,reference)+compare_roots<true>(table,reference);
        std::swap(state.roots[slots[1]],state.roots[slots[2]]);
        for (int p=0; p<16; ++p) {
            if (!(p&2)) continue;
            const auto w = table.weight<false,4>(p);
            const auto tie = (1LL<<31)/std::gcd(1LL<<32,std::abs(w.quotient));
            if (tie>=q) continue;
            for (S input : {S(tie),-S(tie)}) {
                S a = 0, b = input, left = input, right = 0;
                butterfly<false,4>(a,b,q,w,p);
                tr::split(left,right,w,q,-q,true,true);
                assert(a==left && b==right);
                assert(std::abs(oriented::I(a)-oriented::times(input,{-w.value,-w.quotient},q))==q);
                ++ties;
            }
        }
        for (int first : {0,1048,16376}) {
            endpoints<false>(f,first,reference);
            endpoints<true>(f,first,reference);
        }
    }
    assert(damaged>0 && ties>0);
    std::printf("Roots, damaged root differences, half ties %d %d %d\n",2*127*fields,damaged,ties);
    std::printf("Signed endpoint, interior and halo words %d %d %d\n",
                6*group*fields,6*group*fields,3*2*rows*fields);
}

template<int Width>
void load(int first) {
    for (int r=0; r<rows; ++r) {
        for (int c=0; c<Width; ++c) {
            const int i = r*columns_per_row+first+c;
            if (Width==8) next_bits[ref::side(i)] = 255;
            for (int f=0; f<fields; ++f)
                state.data[ref::handoff<Width>(f,r,c)] = mix(i+f*length)%65536-32768;
        }
    }
}

template<int A>
direct::First recover(int i) {
    U words[fields];
    for (int f=0; f<fields; ++f) words[f] = mix(i+f*length)%65536-32768;
    return direct::recover<A>(words,1,bits,i);
}

template<bool Halo, int A>
void exchange(int first) {
    const Storage original = state;
    for (int pass : {0,6,7}) {
        if (Halo && pass==7) break;
        ready = pass;
        state = original;
        for (threadIdx.x=0; threadIdx.x<(Halo ? 2*rows : threads); ++threadIdx.x) {
            site = 0;
            if constexpr (Halo) bootstrap<A>(state,first,packed_draws,packed_bits);
            else advance<A>(state,first,packed_draws,packed_bits,next_bits);
            assert(site==(Halo ? 6 : 7));
        }
    }
}

template<int A>
int carry(int first, bool damage) {
    load<2>((first-2)&(columns_per_row-1));
    exchange<true,A>(first);
    std::vector<ref::Edge> edges;
    edges.reserve(rows);
    for (int r=0; r<rows; ++r) {
        const int k = ref::edge_slot(r);
        const int last = (r*columns_per_row+first-1)&(length-1);
        const auto x = recover<A>(last);
        const S h = direct::project<A>(x,recover<A>(last-1).sent,draws[last]).h;
        edges.emplace_back(x,h,last==length-1);
        for (int j=0; j<6; ++j) assert(state.edge[j][k]==edges[r].sent[j]);
        assert(state.edge[6][k]==edges[r].h);
    }
    wrong_shuffle = damage;
    int mismatches = 0;
    for (int start : {first,first+8}) {
        load<8>(start);
        exchange<false,A>(start);
        for (int r=0; r<rows; ++r) {
            auto& prev = edges[r];
            for (int c=0; c<8; ++c) {
                const int i = r*columns_per_row+start+c;
                const auto x = recover<A>(i);
                auto y = direct::project<A>(x,prev.sent,draws[i]);
                U output[fields];
                const auto bit = direct::emit<A>(y,prev.h,output,1);
                mismatches += next_bits[ref::side(i)]!=bit;
                for (int f=0; f<fields; ++f)
                    mismatches += state.data[ref::handoff<8>(f,r,c)]!=output[f];
                prev = ref::Edge(x,y.h);
            }
            const int k = ref::edge_slot(r);
            for (int j=0; j<6; ++j) mismatches += state.edge[j][k]!=prev.sent[j];
            mismatches += state.edge[6][k]!=prev.h;
        }
    }
    wrong_shuffle = false;
    return mismatches;
}
} // namespace

int main() {
    addresses();
    transforms();
    sidecars();
    for (int b : {0,7,8,39}) {
        assert(carry<1>(begin_strip(b),false)==0);
        assert(carry<3>(begin_strip(b),false)==0);
    }
    const int bad = carry<1>(0,true);
    assert(bad>0);
    std::printf("Seed records, carry positions, wrong shuffle mismatches %d %d %d\n",
                8*rows,16*group,bad);
}
