// Execute the three signed passes one block at a time on a single CPU thread.
#include "gfn_pair_transform.cuh"
#include <array>
#include <cassert>
#include <iostream>
#include <random>

namespace {
using namespace pair_transform;
using Lane = std::array<S,16>;

template<int Stride, bool Forward>
int mask(int lane) {
    const int t = lane/Stride;
    return Forward ? detail::forward_mask(t) : detail::inverse_mask(t);
}

// Use the same factored XOR as the device. Check the permutation and
// bank degree separately before using these maps for full-length squares.
template<int Stride>
int address(int lane, int index, int exchange) {
    return detail::slot<Stride>(lane,exchange)^detail::slot<Stride>(0,index);
}

template<int Stride, int Lanes, bool Forward>
void check_side(bool exchange) {
    std::array<int,Lanes*16> count{};
    for (int i=0; i<16; ++i) {
        for (int warp=0; warp<Lanes; warp+=32) {
            U used = 0;
            for (int lane=warp; lane<warp+32; ++lane) {
                const int m = exchange ? mask<Stride,Forward>(lane) : 0;
                const int offset = address<Stride>(lane,i,m);
                assert(offset == detail::slot<Stride>(lane,i^m));
                assert(offset>=0 && offset<Lanes*16);
                ++count[offset];
                used |= 1u<<(offset%32);
            }
            assert(used == ~0u);
        }
    }
    for (int x : count) assert(x==1);
}

template<int From, int To, bool Forward, std::size_t Lanes>
void transpose(std::array<Lane,Lanes>& x) {
    std::array<S,16*Lanes> scratch;
    for (int lane=0; lane<int(Lanes); ++lane) {
        const int m = Forward ? 0 : mask<From,false>(lane);
        for (int i=0; i<16; ++i) scratch[address<From>(lane,i,m)] = x[lane][i];
    }
    for (int lane=0; lane<int(Lanes); ++lane) {
        const int m = Forward ? mask<To,true>(lane) : 0;
        for (int i=0; i<16; ++i) x[lane][i] = scratch[address<To>(lane,i,m)];
    }
}

template<int From, int To, int Lanes>
void verify_transpose() {
    check_side<From,Lanes,true>(false);
    check_side<To,Lanes,true>(true);
    check_side<To,Lanes,false>(true);
    check_side<From,Lanes,false>(false);
}

template<bool Inverse>
void columns(U* data, const Root* w) {
    const S q = w[0].value;
    for (int first=0; first<4096; first+=16) {
        std::array<Lane,512> x;
        for (int lane=0; lane<512; ++lane) {
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i) x[lane][i] = S(data[pos+i*32*4096]);
        }
        if constexpr (!Inverse) {
            for (auto& a : x) detail::run<false,1,1>(a.data(),q,w,1);
            transpose<512,256,true>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<false,4,2>(x[lane].data(),q,w,2+lane/256);
            transpose<256,16,true>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<false,4,32>(x[lane].data(),q,w,32+lane/16);
        } else {
            for (int lane=0; lane<512; ++lane)
                detail::run<true,4,32>(x[lane].data(),q,w,32+lane/16);
            transpose<16,256,false>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<true,4,2>(x[lane].data(),q,w,2+lane/256);
            transpose<256,512,false>(x);
            for (auto& a : x) detail::run<true,1,1>(a.data(),q,w,1);
        }
        for (int lane=0; lane<512; ++lane) {
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i) data[pos+i*32*4096] = U(x[lane][i]);
        }
    }
}

void replay(U* data, const Root* w) {
    const S q = w[0].value;
    columns<false>(data,w);
    for (int block=0; block<512; ++block) {
        const int physical = detail::physical_row(block);
        const int row = detail::row_start(physical);
        U* line = data+4096*physical;
        std::array<Lane,256> x;
        for (int lane=0; lane<256; ++lane) {
            for (int i=0; i<16; ++i)
                x[lane][i] = S(line[lane+(i^detail::forward_mask(row))*256]);
            detail::run<false,4,512>(x[lane].data(),q,w,row);
        }
        transpose<256,16,true>(x);
        for (int lane=0; lane<256; ++lane)
            detail::run<false,4,8192>(x[lane].data(),q,w,row*16+lane/16);
        transpose<16,1,true>(x);
        for (int lane=0; lane<256; ++lane) {
            const int start = row*256+lane;
            detail::run<false,2,131072>(x[lane].data(),q,w,start);
            detail::terminal(x[lane].data(),q,w,start);
            detail::run<true,2,131072>(x[lane].data(),q,w,start);
        }
        transpose<1,16,false>(x);
        for (int lane=0; lane<256; ++lane)
            detail::run<true,4,8192>(x[lane].data(),q,w,row*16+lane/16);
        transpose<16,256,false>(x);
        for (int lane=0; lane<256; ++lane) {
            detail::run<true,4,512>(x[lane].data(),q,w,row);
            for (int i=0; i<16; ++i)
                line[lane+(i^detail::inverse_mask(row))*256] = U(x[lane][i]);
        }
    }
    columns<true>(data,w);
}
} // namespace

#ifdef DITHER_COMBINED
void pair_replay_square(uint32_t* data) {
    using namespace pair_transform;
    std::vector<Root> w(pitch);
    for (int j=0; j<fields; ++j) {
        detail::make_roots(w.data(),primes[j]);
        replay(data+j*size,w.data());
    }
}
#else
int main() {
    using namespace pair_transform;
    verify_transpose<512,256,512>();
    verify_transpose<256,16,512>();
    verify_transpose<256,16,256>();
    verify_transpose<16,1,256>();
    const auto table = roots();
    std::vector<U> source(size), input(size), work(size);
    std::mt19937 rng(20261221009ULL & 0xffffffffu);
    for (int field=0; field<fields; ++field) {
        const U q = primes[field];
        const Root* w = table.data()+field*pitch;
        assert(w[0].value==S(q));
        const W scale = W(length)*dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q)%q;
        for (int i=0; i<size; ++i) {
            U x = rng()%q;
            if (i%32==0) x = 0;
            if (i%32==1) x = 1;
            if (i%32==2) x = q-1;
            source[i] = x;
            input[i] = x && (rng()&1) ? x-q : x;
        }
        dither_ntt::square(source.data(),q,21);
        work = input;
        replay(work.data(),w);
        for (int i=0; i<size; ++i) {
            const S result = S(work[i]);
            assert(-S(q)<=result && result<=S(q));
            const U canonical = U((int64_t(result)+q)%q);
            if (canonical != scale*source[i]%q) {
                std::cerr << "Mismatch in field " << field << " at " << i << '\n';
                return 1;
            }
        }
        if (field == 0) {
            std::vector<Root> damaged(w,w+pitch);
            // Corrupt one of the reciprocals used after a quarter exchange.
            damaged[7] = damaged[6];
            assert(w[7].value!=w[6].value);
            replay(input.data(),damaged.data());
            int differences = 0;
            for (int i=0; i<size; ++i)
                differences += (int64_t(S(input[i]))-S(work[i]))%q != 0;
            assert(differences>0);
            std::cout << "Wrong root differences " << differences << '\n';
        }
    }
    std::cout << "Verified " << words << " signed outputs, table bytes "
              << table.size()*sizeof(Root) << '\n';
}
#endif
