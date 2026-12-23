// Factor B^(2^22)+1 for B=79200457*2^53 above the existing 46-bit sieve.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "quartet_tf_power.cuh"

namespace {
using U = uint32_t;
using W = uint64_t;
using Big = unsigned __int128;
using Clock = std::chrono::steady_clock;
constexpr int width = 8192;
constexpr int limit = 8192;
constexpr int batch = 65536;
constexpr U target = 79200457;
constexpr U control = 3698911957;
constexpr W lower = W(1)<<23;
constexpr W upper = W(1)<<38;

void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

void check(cudaError_t err) {
    require(err == cudaSuccess, cudaGetErrorString(err));
}

template<class T>
T* alloc(size_t count) {
    T* p;
    check(cudaMalloc(&p,count*sizeof(T)));
    return p;
}

W power(W x, U exponent, W q) {
    W result = 1;
    while (exponent) {
        if (exponent&1) result = Big(x)*result%q;
        x = Big(x)*x%q;
        exponent >>= 1;
    }
    return result;
}

// Store one character mask for each possible starting k mod p. The
// character of 2 is +1 at every trial prime q = 2^23 k+1.
__device__ U characters[4][449];

void build_characters(bool positive) {
    U masks[4][449] = {};
    constexpr U actual[4] = {7,113,223,449};
    constexpr U small[4] = {13,13,23,59}; // control has an extra factor 127^2
    for (U i=0; i<4; ++i) {
        U p = positive ? small[i] : actual[i];
        for (U k=0; k<p; ++k) {
            for (U j=0; j<32; ++j) {
                W q = (W(k+j)<<23)+1;
                if (power(q%p,(p-1)/2,p) == p-1) masks[i][k] |= 1u<<j;
            }
        }
    }
    check(cudaMemcpyToSymbol(characters,masks,sizeof(masks)));
}

// q prime and B^(2^22) = -1 imply (B/q) = (-1)^k. Each bit with
// disagreeing signs can be excluded. Zero symbols are already struck.
template<int Mode>
__device__ U reject(W k) {
    if (Mode == 0) return 0;
    if (Mode == 2) return 0xaaaaaaaau ^ characters[2][k%23] ^ characters[3][k%59];
    return 0xaaaaaaaau ^ characters[0][k%7] ^ characters[1][k%113]
            ^ characters[2][k%223] ^ characters[3][k%449];
}

__device__ U reduce(U n, U p, U reciprocal) {
    U x = n - __umulhi(n,reciprocal)*p;
    return x < p ? x : x-p;
}

struct Sample { W value, minus; };

template<int Mode>
__global__ void screen(const uint4* rows, U nrows, W start, U odd, U* counts, U* hits,
                       W* found, Sample* sample) {
    __shared__ U marked[256], used;
    __shared__ unsigned short offsets[width];
    U lane = threadIdx.x;
    W first = start+W(blockIdx.x)*width;
    marked[lane] = reject<Mode>(first+32*lane);
    if (lane == 0) used = 0;
    __syncthreads();
    for (U i=lane; i<nrows; i+=256) {
        const uint4 r = rows[i];
        U low = reduce(U(first),r.x,r.y);
        U radix = 0u-r.y*r.x;
        U base = reduce(low + U(first>>32)*radix,r.x,r.y);
        // z contains the first strike for a zero-origin block, plus
        // a multiple of p when several lanes split a small prime.
        U j = r.z + (base > reduce(r.z,r.x,r.y) ? r.x : 0) - base;
        for (; j<width; j+=r.w) atomicOr(&marked[j>>5],1u<<(j&31));
    }
    __syncthreads();
    U keep = ~marked[lane];
    if (keep) {
        U pos = atomicAdd(&used,__popc(keep));
        while (keep) {
            offsets[pos++] = lane*32+__ffs(keep)-1;
            keep &= keep-1;
        }
    }
    __syncthreads();
    if (lane == 0) counts[blockIdx.x] = used;
    for (U n=lane; n<used; n+=256) {
        U j = offsets[n];
        W k = first+j;
        W x = tf_power(k,odd,53);
        W minus = tf_minus_one(k);
        if (sample) sample[j] = {x,minus};
        if (x == minus) {
            U pos = atomicAdd(hits,1u);
            if (pos < 32) found[pos] = k;
        }
    }
}

int jacobi(W a, W b) {
    int sign = 1;
    a %= b;
    while (a) {
        while (!(a&1)) {
            if (b%8 == 3 || b%8 == 5) sign = -sign;
            a >>= 1;
        }
        if (a%4 == 3 && b%4 == 3) sign = -sign;
        std::swap(a,b);
        a %= b;
    }
    return b == 1 ? sign : 0;
}

struct Scan {
    std::vector<U> primes;
    uint4* rows;
    U nrows;
    U* counts = alloc<U>(batch);
    U* hits = alloc<U>(1);
    W* found = alloc<W>(32);
    Sample* sample = alloc<Sample>(width);

    Scan() {
        std::vector<uint4> host;
        for (U p=3; p<limit; p+=2) {
            bool prime = true;
            for (U d=3; d*d<=p; d+=2) if (p%d == 0) { prime = false; break; }
            if (!prime) continue;
            primes.push_back(p);
            U first = p-power(1<<23,p-2,p);
            require(((W(first)<<23)+1)%p == 0, "bad initial strike");
            U parts = (width+8*p-1)/(8*p);
            for (U i=0; i<parts; ++i)
                host.push_back(make_uint4(p,UINT32_MAX/p,first+i*p,parts*p));
        }
        require(primes.size() == 1027,"sieve prime count");
        nrows = host.size();
        rows = alloc<uint4>(nrows);
        check(cudaMemcpy(rows,host.data(),nrows*sizeof(uint4),cudaMemcpyHostToDevice));
    }

    struct Result { W powers; std::vector<W> matches; };

    template<int Mode>
    Result run(W start, U blocks, U odd, bool audit=false) {
        require(start%32 == 0 && blocks && blocks <= batch && start+W(blocks)*width <= upper,
                "invalid launch interval");
        check(cudaMemset(hits,0,sizeof(U)));
        if (audit) {
            require(blocks == 1,"single sample expected");
            check(cudaMemset(sample,255,width*sizeof(Sample)));
        }
        screen<Mode><<<blocks,256>>>(rows,nrows,start,odd,counts,hits,found,audit?sample:nullptr);
        check(cudaGetLastError());
        std::vector<U> data(blocks);
        check(cudaMemcpy(data.data(),counts,blocks*sizeof(U),cudaMemcpyDeviceToHost));
        Result result{};
        for (U v : data) {
            require(v<=width,"invalid survivor count");
            result.powers += v;
        }
        U count;
        check(cudaMemcpy(&count,hits,sizeof(count),cudaMemcpyDeviceToHost));
        require(count<=32,"unexpected hit count");
        if (count) {
            result.matches.resize(count);
            check(cudaMemcpy(result.matches.data(),found,count*sizeof(W),cudaMemcpyDeviceToHost));
            std::sort(result.matches.begin(),result.matches.end());
            for (W k : result.matches) {
                W q = (k<<23)+1;
                require(start<=k && k<start+W(blocks)*width &&
                        power((Big(odd)<<53)%q,1<<22,q) == q-1,"incorrect divisor");
            }
        }
        if (audit) verify(start,odd,Mode!=0,result.powers);
        return result;
    }

    void verify(W start, U odd, bool filter, W count) {
        std::vector<Sample> host(width);
        check(cudaMemcpy(host.data(),sample,width*sizeof(Sample),cudaMemcpyDeviceToHost));
        W powers = 0;
        for (U j=0; j<width; ++j) {
            W k = start+j, q = (k<<23)+1;
            bool keep = !filter || jacobi(q,odd) == (k%2 ? -1 : 1);
            if (keep) for (U p : primes) if (q%p == 0) { keep=false; break; }
            const auto item = host[j];
            if (!keep) {
                require(item.value == UINT64_MAX && item.minus == UINT64_MAX, "spurious power");
                continue;
            }
            W value = power((Big(odd)<<53)%q,1<<22,q);
            W unit = (Big(1)<<64)%q;
            require(item.value == Big(value)*unit%q && item.minus == q-unit, "sample mismatch");
            ++powers;
        }
        require(powers == count,"sample count mismatch");
    }
};

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

void controls(Scan& s) {
    constexpr W ks[] = {8388632,8388629,4294967189,4294967202,4294967357,4294967414,
                        4294967804,4294968029,34359741075,34359738644};
    constexpr U ds[] = {control,3685102795,1453603409,2951261773,3742046665,264042433,
                        4157927881,1737372835,1427631485,2970385231};
    build_characters(true);
    for (int i=0; i<10; ++i) {
        W base = (ks[i] & ~W(31))-4096;
        auto r = i == 0 ? s.run<2>(base,1,ds[i],true) : s.run<0>(base,1,ds[i],true);
        require(std::count(r.matches.begin(),r.matches.end(),ks[i]) == 1,"positive control missed");
    }
    build_characters(false);
    std::puts("CONTROLS 10");
}

void compare(Scan& s) {
    constexpr W first = W(1)<<32;
    constexpr U blocks = 8192;
    for (int pass=0; pass<2; ++pass) {
        Scan::Result results[2];
        double times[2];
        for (int mode : {pass,1-pass}) {
            auto start = Clock::now();
            results[mode] = mode ? s.run<1>(first,blocks,target) : s.run<0>(first,blocks,target);
            times[mode] = elapsed(start);
        }
        require(results[0].matches == results[1].matches,"filter disagreement");
        std::printf("COMPARE %llu %llu %.8f %.8f\n",(unsigned long long)results[0].powers,
                    (unsigned long long)results[1].powers,times[0],times[1]);
    }
}
}

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    Scan s;
    controls(s);
    compare(s);
    for (W lo=lower; lo<upper; lo*=2) {
        const W hi = 2*lo;
        W checked = 0;
        for (W sample : {lo,(lo+hi)/2,hi-width})
            checked += s.run<1>(sample,1,target,true).powers;
        W powers = 0;
        auto start = Clock::now();
        for (W k=lo; k<hi; k+=W(batch)*width) {
            U blocks = std::min<W>(batch,(hi-k)/width);
            auto r = s.run<1>(k,blocks,target);
            powers += r.powers;
            if (!r.matches.empty()) {
                std::printf("FACTOR %llu\n",(unsigned long long)r.matches[0]);
                return 0;
            }
        }
        std::printf("BAND %llu %llu %llu %llu %.8f\n",(unsigned long long)lo,
                    (unsigned long long)hi,(unsigned long long)powers,
                    (unsigned long long)checked,elapsed(start));
    }
    std::puts("PASS 61");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
