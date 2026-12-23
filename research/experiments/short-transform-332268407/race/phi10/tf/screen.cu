// Prime divisors q have order 10*2^20 for B. The resulting progression
// is shared across bases, then the quadratic characters halve each list.
#include "phi10_power.cuh"
#include <numeric>
#include "common.cuh"

struct Input {
    U rank;
    W odd;
    U shift;
    U prime[4];
    W control;
};
#include "inputs.h"

constexpr W stride = 10ULL << 20;
constexpr U capacity = sizeof(inputs)/sizeof(Input);
constexpr W start_at(U bits) { return ((1ULL<<bits)-2)/stride+1; }
using Group = std::vector<U>;
using Count = unsigned long long;

struct Selection { U count, slots[capacity]; };
struct Sample { W value, minus; };
__constant__ Input specs[capacity];
__device__ U characters[capacity][4][1024];

void build_characters() {
    std::vector<U> masks(capacity*4*1024);
    for (U i=0; i<capacity; ++i) {
        W odd = 1;
        for (U column=0; column<4; ++column) {
            const U p = inputs[i].prime[column];
            require(p<1024 && stride%p, "bad character prime");
            odd *= p;
            for (U k=0; k<p; ++k) {
                U bits = 0;
                for (U j=0; j<32; ++j) {
                    W q = (k+j)*stride+1;
                    if (power(q%p,(p-1)/2,p)==p-1) bits |= 1u<<j;
                }
                masks[(i*4+column)*1024+k] = bits;
            }
        }
        require(odd==inputs[i].odd && odd<(1ULL<<40), "incorrect prime decomposition");
    }
    check(cudaMemcpyToSymbol(specs,inputs,sizeof(inputs)));
    check(cudaMemcpyToSymbol(characters,masks.data(),masks.size()*sizeof(U)));
}

__global__ void screen(const uint4* rows, U nrows, W start, W lo, W hi,
                       Selection group, U* counts, U* hits, W* found, Sample* sample) {
    __shared__ U marked[256], used;
    __shared__ unsigned short offsets[width];
    const U lane = threadIdx.x;
    const W first = start+W(blockIdx.x)*width;
    strike(rows,nrows,first,lane,marked);
    const W origin = first+32*lane;
    U available = ~marked[lane];
    if (origin+32<=lo || origin>=hi) available = 0;
    else {
        if (origin<lo) available &= UINT32_MAX << (lo-origin);
        if (origin+32>hi) available &= UINT32_MAX >> (origin+32-hi);
    }
    for (U t=0; t<group.count; ++t) {
        const U slot = group.slots[t];
        // q=1 mod 8. Euler's criterion requires (B/q)=(-1)^k.
        // All primes in odd are below the sieve limit, so no zeros remain.
        U reject = 0xaaaaaaaau;
        #pragma unroll
        for (U j=0; j<4; ++j)
            reject ^= characters[slot][j][origin%specs[slot].prime[j]];
        U keep = available & ~reject;
        if (lane==0) used=0;
        __syncthreads();
        if (keep) {
            U pos = atomicAdd(&used,__popc(keep));
            while (keep) {
                offsets[pos++] = lane*32+__ffs(keep)-1;
                keep &= keep-1;
            }
        }
        __syncthreads();
        if (lane==0) counts[t*gridDim.x+blockIdx.x] = used;
        for (U n=lane; n<used; n+=256) {
            const U j = offsets[n];
            const W k = first+j;
            const W value = phi_power(k,specs[slot].odd,specs[slot].shift);
            const W minus = phi_minus_one(k);
            if (sample) sample[t*width+j] = {value,minus};
            if (value==minus) {
                const U pos = atomicAdd(hits+t,1u);
                if (pos<32) found[32*t+pos]=k;
            }
        }
        __syncthreads();
    }
}

W base(const Input& input, W q) {
    return (Big(input.odd)<<input.shift)%q;
}

W factor(const Input& input, W k) {
    const W q = stride*k+1;
    const W x = power(base(input,q),1<<20,q);
    const W x2 = Big(x)*x%q;
    require(Big(x2)*x2%q*x%q==q-1, "invalid power hit");
    const W pair = Big(x)*(x+q-1)%q;
    const W residue = (Big(pair)*(x2+1)+1)%q;
    return std::gcd(q,residue);
}

struct Result {
    W powers=0, audited=0;
    std::vector<W> hits;
};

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
            for (U d=3; d*d<=p; d+=2) if (p%d==0) { prime=false; break; }
            if (!prime || stride%p==0) continue;
            primes.push_back(p);
            const U first = p-power(stride,p-2,p);
            require((first*stride+1)%p==0,"bad strike");
            const U parts = (width+8*p-1)/(8*p);
            for (U i=0; i<parts; ++i)
                host.push_back(make_uint4(p,UINT32_MAX/p,first+i*p,parts*p));
        }
        require(primes.size()==1026,"sieve prime count");
        nrows = host.size();
        rows = alloc<uint4>(nrows);
        check(cudaMemcpy(rows,host.data(),nrows*sizeof(uint4),cudaMemcpyHostToDevice));
        build_characters();
    }

    void verify(W start, W lo, W hi, const Input& input, U t, U expected) {
        std::vector<Sample> values(width);
        check(cudaMemcpy(values.data(),sample+t*width,width*sizeof(Sample),cudaMemcpyDeviceToHost));
        U checked = 0;
        for (U j=0; j<width; ++j) {
            W k=start+j, q=stride*k+1;
            bool keep = k>=lo && k<hi && jacobi(q,input.odd)==(k%2 ? -1 : 1);
            if (keep) for (U p : primes) if (q%p==0) { keep=false; break; }
            const auto item = values[j];
            if (!keep) {
                require(item.value==UINT64_MAX && item.minus==UINT64_MAX,"unexpected power");
                continue;
            }
            const W value = power(base(input,q),stride/2,q);
            const W unit = (Big(1)<<64)%q;
            require(item.value==Big(value)*unit%q && item.minus==q-unit,"wrong modular power");
            ++checked;
        }
        require(checked==expected,"wrong sample count");
    }

    void run(W start, U blocks, W lo, W hi, const Group& group, std::vector<Result>& out, bool audit) {
        require(start%width==0 && blocks && blocks<=batch && lo<hi &&
                start<hi && start+W(blocks)*width>lo && hi<=start_at(62) && lo>=start_at(44),
                "invalid launch interval");
        const U n = group.size();
        require(n && n<=capacity && out.size()==n,"invalid group");
        Selection selected{n,{}};
        std::copy(group.begin(),group.end(),selected.slots);
        check(cudaMemset(hits,0,n*sizeof(U)));
        if (audit) {
            require(blocks==1,"audit must be one block");
            check(cudaMemset(sample,255,n*width*sizeof(Sample)));
        }
        screen<<<blocks,256>>>(rows,nrows,start,lo,hi,selected,counts,hits,found,audit?sample:nullptr);
        check(cudaGetLastError());
        std::vector<U> sizes(n), data(n*blocks);
        check(cudaMemcpy(data.data(),counts,data.size()*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(sizes.data(),hits,n*sizeof(U),cudaMemcpyDeviceToHost));
        for (U t=0; t<n; ++t) {
            const auto& input = inputs[group[t]];
            if (audit) {
                verify(start,lo,hi,input,t,data[t]);
                out[t].audited += data[t];
            } else {
                for (U i=0; i<blocks; ++i) {
                    const U count = data[t*blocks+i];
                    require(count<=width,"bad count");
                    out[t].powers += count;
                }
            }
            require(sizes[t]<=32,"hit buffer full");
            if (!sizes[t]) continue;
            W positions[32];
            check(cudaMemcpy(positions,found+32*t,sizes[t]*sizeof(W),cudaMemcpyDeviceToHost));
            std::sort(positions,positions+sizes[t]);
            for (U j=0; j<sizes[t]; ++j) {
                const W k=positions[j];
                require(k>=lo && k<hi && k>=start && k<start+W(blocks)*width,"hit outside band");
                factor(input,k);
                if (!audit) out[t].hits.push_back(k);
            }
        }
    }

    void controls() {
        for (U i=active_count; i<capacity; ++i) {
            W k=inputs[i].control;
            const W start=k/width*width;
            std::vector<Result> out(1);
            run(start,1,start,start+width,{i},out,true);
            run(start,1,start,start+width,{i},out,false);
            require(std::count(out[0].hits.begin(),out[0].hits.end(),k)==1 &&
                    factor(inputs[i],k)==stride*k+1,"known factor missed");
            std::printf("control %u %llu %llu\n",inputs[i].rank,Count(k),Count(out[0].audited));
        }
    }

    Group band(const Group& group, U bits) {
        const W lo=start_at(bits-1), hi=start_at(bits);
        const W start=lo/width*width, stop=((hi+width-1)/width)*width;
        std::vector<Result> out(group.size());
        for (W sample_start : {start, (lo+(hi-lo)/2)/width*width, stop-width})
            run(sample_start,1,lo,hi,group,out,true);
        const auto begin=Clock::now();
        for (W k=start; k<stop; k+=W(batch)*width) {
            const U blocks=std::min<W>(batch,(stop-k)/width);
            run(k,blocks,lo,hi,group,out,false);
        }
        const double elapsed=std::chrono::duration<double>(Clock::now()-begin).count();
        Group next;
        for (U t=0; t<group.size(); ++t) {
            const auto& input=inputs[group[t]];
            const auto& result=out[t];
            bool excluded=false;
            for (W k:result.hits) {
                W divisor=factor(input,k);
                std::printf("hit %u %llu %llu\n",input.rank,Count(k),Count(divisor));
                if (divisor>1) excluded=true;
            }
            std::printf("count %u %llu %llu\n",input.rank,Count(result.powers),Count(result.audited));
            if (!excluded) next.push_back(group[t]);
        }
        std::printf("done %u %llu %llu %zu %zu %.8f\n",bits,Count(lo),Count(hi),
                    group.size(),next.size(),elapsed);
        return next;
    }
};
}

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    Scan scan;
    scan.controls();
    Group group;
    for (U i=0; i<active_count; ++i) group.push_back(i);
    for (U b=52; b<=56 && !group.empty(); ++b) group=scan.band(group,b);
    for (U i:group) {
        Group current{i};
        for (U b=57; b<=62 && !current.empty(); ++b) current=scan.band(current,b);
        if (!current.empty()) {
            std::printf("survivor %u 62\nPASS\n",inputs[i].rank);
            return 0;
        }
    }
    std::puts("exhausted\nPASS");
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
