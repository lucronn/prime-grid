// Share the progression sieve for B^(2^22)+1, B=D*2^53, above 46 bits.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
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
constexpr U control = 3698911957;
constexpr W lower = W(1)<<23;
constexpr W upper = W(1)<<38;

struct Candidate {
    U rank, p, r;
    constexpr U odd() const { return 7*113*p*r; }
};
constexpr Candidate targets[] = {
    {0,223,449}, {8,227,449}, {331,223,463}, {49,227,457},
    {1366,223,467}, {1004,233,449}, {224,227,461}, {109,229,457}
};
constexpr U capacity = sizeof(targets)/sizeof(targets[0]);
using Group = std::vector<U>;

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
__device__ U characters[capacity+1][2][512];
__constant__ uint4 specs[capacity];

void build_characters(bool positive) {
    U masks[capacity+1][2][512] = {};
    uint4 lookup[capacity];
    auto fill = [&](U slot, U column, U p) {
        require(p <= 512, "Jacobi index out of bounds");
        for (U k=0; k<p; ++k) {
            for (U j=0; j<32; ++j) {
                W q = (W(k+j)<<23)+1;
                if (power(q%p,(p-1)/2,p) == p-1) masks[slot][column][k] |= 1u<<j;
            }
        }
    };
    if (positive) {
        // The square factors of the control have character +1 after sieving.
        fill(0,0,23);
        fill(0,1,59);
    } else {
        fill(0,0,7);
        fill(0,1,113);
        for (U i=0; i<capacity; ++i) {
            Candidate c = targets[i];
            fill(i+1,0,c.p);
            fill(i+1,1,c.r);
            lookup[i] = make_uint4(c.p,c.r,c.odd(),c.rank);
        }
        check(cudaMemcpyToSymbol(specs,lookup,sizeof(lookup)));
    }
    check(cudaMemcpyToSymbol(characters,masks,sizeof(masks)));
}

// q prime and B^(2^22) = -1 imply (B/q) = (-1)^k. Each bit with
// disagreeing signs can be excluded. Zero symbols are already struck.
__device__ U reject(W k, U index, uint4 spec) {
    return 0xaaaaaaaau ^ characters[0][0][k%7] ^ characters[0][1][k%113]
            ^ characters[index+1][0][k%spec.x] ^ characters[index+1][1][k%spec.y];
}

__device__ U reduce(U n, U p, U reciprocal) {
    U x = n - __umulhi(n,reciprocal)*p;
    return x < p ? x : x-p;
}

struct Sample { W value, minus; };
struct Selection { U count, slots[capacity]; };

template<int Mode>
__global__ void screen(const uint4* rows, U nrows, W start, Selection group, U control_odd,
                       U* counts, U* hits, W* found, Sample* sample) {
    __shared__ U marked[256], used;
    __shared__ unsigned short offsets[width];
    U lane = threadIdx.x;
    W first = start+W(blockIdx.x)*width;
    marked[lane] = 0;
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
    const U available = ~marked[lane];
    const W origin = first+32*lane;
    for (U t=0; t<group.count; ++t) {
        U keep = available, odd = control_odd;
        if (Mode == 1) {
            U index = group.slots[t];
            uint4 spec = specs[index];
            keep &= ~reject(origin,index,spec);
            odd = spec.z;
        } else if (Mode == 2) {
            keep &= ~(0xaaaaaaaau ^ characters[0][0][origin%23] ^ characters[0][1][origin%59]);
        }
        if (lane == 0) used = 0;
        __syncthreads();
        if (keep) {
            U pos = atomicAdd(&used,__popc(keep));
            while (keep) {
                offsets[pos++] = lane*32+__ffs(keep)-1;
                keep &= keep-1;
            }
        }
        __syncthreads();
        if (lane == 0) counts[t*gridDim.x+blockIdx.x] = used;
        for (U n=lane; n<used; n+=256) {
            U j = offsets[n];
            W k = first+j;
            W x = tf_power(k,odd,53);
            W minus = tf_minus_one(k);
            if (sample) sample[t*width+j] = {x,minus};
            if (x == minus) {
                U pos = atomicAdd(hits+t,1u);
                if (pos < 32) found[32*t+pos] = k;
            }
        }
        __syncthreads();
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
    U* counts = alloc<U>(batch*capacity);
    U* hits = alloc<U>(capacity);
    W* found = alloc<W>(32*capacity);
    Sample* sample = alloc<Sample>(width*capacity);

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

    struct Result { W powers = 0; std::vector<W> matches; };

    template<int Mode=1>
    std::vector<Result> run(W start, U blocks, const Group& group, bool audit=false, U control_odd=0) {
        require(start%32 == 0 && blocks && blocks <= batch && start+W(blocks)*width <= upper,
                "invalid launch interval");
        U count = group.size();
        require(count && count<=capacity,"invalid group size");
        Selection selection{count,{}};
        std::copy(group.begin(),group.end(),selection.slots);
        check(cudaMemset(hits,0,count*sizeof(U)));
        if (audit) {
            require(blocks == 1,"single sample expected");
            check(cudaMemset(sample,255,count*width*sizeof(Sample)));
        }
        screen<Mode><<<blocks,256>>>(rows,nrows,start,selection,control_odd,counts,hits,found,
                                    audit?sample:nullptr);
        check(cudaGetLastError());
        std::vector<U> data(count*blocks), sizes(count);
        check(cudaMemcpy(data.data(),counts,data.size()*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(sizes.data(),hits,count*sizeof(U),cudaMemcpyDeviceToHost));
        std::vector<Result> results(count);
        for (U t=0; t<count; ++t) {
            U odd = Mode == 1 ? targets[group[t]].odd() : control_odd;
            auto& result = results[t];
            for (U i=0; i<blocks; ++i) {
                U v = data[t*blocks+i];
                require(v<=width,"invalid survivor count");
                result.powers += v;
            }
            if (audit) verify(start,odd,Mode!=0,result.powers,t);
            require(sizes[t]<=32,"unexpected hit count");
            if (!sizes[t]) continue;
            result.matches.resize(sizes[t]);
            check(cudaMemcpy(result.matches.data(),found+32*t,sizes[t]*sizeof(W),cudaMemcpyDeviceToHost));
            std::sort(result.matches.begin(),result.matches.end());
            for (W k : result.matches) {
                W q = (k<<23)+1;
                require(start<=k && k<start+W(blocks)*width &&
                        power((Big(odd)<<53)%q,1<<22,q) == q-1,"incorrect divisor");
            }
        }
        return results;
    }

    void verify(W start, U odd, bool filter, W count, U t) {
        std::vector<Sample> host(width);
        check(cudaMemcpy(host.data(),sample+t*width,width*sizeof(Sample),cudaMemcpyDeviceToHost));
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
        auto r = i == 0 ? s.run<2>(base,1,{0},true,ds[i])[0] : s.run<0>(base,1,{0},true,ds[i])[0];
        require(std::count(r.matches.begin(),r.matches.end(),ks[i]) == 1,"positive control missed");
    }
    build_characters(false);
    auto replay = s.run(14258336-4096,1,{1,0,2},true);
    require(replay[1].matches == std::vector<W>{14258339},"rank-zero regression");
    std::puts("CONTROLS 11");
}

bool compare(Scan& s, const Group& group) {
    constexpr W first = W(1)<<32;
    constexpr U blocks = 16384;
    double total[2] = {};
    for (int pass=0; pass<2; ++pass) {
        std::vector<Scan::Result> separate, shared;
        double times[2];
        for (int mode : {pass,1-pass}) {
            auto start = Clock::now();
            if (mode) shared = s.run(first,blocks,group);
            else for (U index : group) separate.push_back(s.run(first,blocks,{index})[0]);
            times[mode] = elapsed(start);
            total[mode] += times[mode];
        }
        W powers = 0;
        for (U i=0; i<group.size(); ++i) {
            require(shared[i].matches == separate[i].matches &&
                    shared[i].powers == separate[i].powers,"shared sieve disagreement");
            powers += shared[i].powers;
        }
        std::printf("COMPARE %llu %.8f %.8f\n",(unsigned long long)powers,times[0],times[1]);
    }
    return total[1] < total[0];
}

Group band(Scan& s, W lo, const Group& group, bool shared) {
    const W hi = 2*lo;
    std::vector<W> powers(group.size()), checked(group.size()), hit(group.size());
    for (W sample : {lo,(lo+hi)/2,hi-width}) {
        auto samples = s.run(sample,1,group,true);
        for (U i=0; i<group.size(); ++i) checked[i] += samples[i].powers;
    }
    auto start = Clock::now();
    for (W k=lo; k<hi; k+=W(batch)*width) {
        U blocks = std::min<W>(batch,(hi-k)/width);
        std::vector<Scan::Result> results;
        if (shared) results = s.run(k,blocks,group);
        else for (U index : group) results.push_back(s.run(k,blocks,{index})[0]);
        for (U i=0; i<group.size(); ++i) {
            powers[i] += results[i].powers;
            if (!results[i].matches.empty() && !hit[i]) hit[i] = results[i].matches[0];
        }
        if (group.size() == 1 && hit[0]) break;
    }
    std::printf("BAND %llu %llu %.8f\n",(unsigned long long)lo,(unsigned long long)hi,elapsed(start));
    Group next;
    for (U i=0; i<group.size(); ++i) {
        Candidate c = targets[group[i]];
        std::printf("BASE %u %u %llu %llu %llu\n",c.rank,c.odd(),(unsigned long long)powers[i],
                    (unsigned long long)checked[i],(unsigned long long)hit[i]);
        if (!hit[i]) next.push_back(group[i]);
    }
    return next;
}
}

int main(int argc, char** argv) try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    auto start = Clock::now();
    require(argc == 2,"expected time limit in seconds");
    int seconds = std::atoi(argv[1]);
    require(seconds >= 15 && seconds <= 185,"invalid time limit");
    Scan s;
    controls(s);
    Group group;
    for (U i=1; i<capacity; ++i) group.push_back(i);
    bool shared = compare(s,group);
    std::puts(shared ? "SHARED" : "SEPARATE");
    constexpr W split = W(1)<<34;  // all seven through 57 bits, then one at a time
    for (W lo=lower; lo<split && !group.empty(); lo*=2) {
        if (elapsed(start)+10 > seconds) { std::puts("LIMIT"); return 0; }
        group = band(s,lo,group,shared);
    }
    for (U i : group) {
        Group current{i};
        for (W lo=split; lo<upper && !current.empty(); lo*=2) {
            if (elapsed(start)+15 > seconds) { std::puts("LIMIT"); return 0; }
            current = band(s,lo,current,true);
        }
        if (!current.empty()) {
            std::printf("PASS %u 61\n",targets[i].rank);
            return 0;
        }
    }
    std::puts("EXHAUSTED");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
