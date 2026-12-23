// Shared screen of 16xy to the 2^23 power, for q = 1 + 2^24 k.
#include "gfn_progression_gate.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <set>
#include <tuple>

namespace {
using namespace progression;
using Clock = std::chrono::steady_clock;
using Print = unsigned long long;
constexpr U buckets = 2048, end = 4095, capacity = 1u << 19;
constexpr U width = gate_detail::width, large = 1u << 22;
constexpr U threads = 416;

struct Fixture {
    W k, low;
    U high;
};
#include "gfn_progression_plan.h"

struct Hit {
    W k;
    U x, y;
};
struct Output {
    unsigned long long hits, confirmations, errors;
};
static_assert(W(large)*axes*axes < (W(1)<<45));
struct Workspace {
    Digits cache[1024];
    U heads[buckets], links[axes];
};
static_assert(sizeof(Workspace) <= 32768);

template<bool Reverse>
__device__ void build(const Position& p, W k, const Axis& axis, Digits* cache) {
    const U lane = threadIdx.x;
    for (U i=lane+1; i<=axis.seeds; i+=threads)
        cache[i] = p.seed(k,axis.code[i],Reverse);
    U first = axis.seeds+1;
    for (int level=0; level<5; ++level) {
        __syncthreads();
        const U stop = axis.ends[level];
        for (U i=first+lane; i<stop; i+=threads)
            cache[i] = p.assemble(axis.code[i],cache);
        first = stop;
    }
    __syncthreads();
}

__device__ bool confirm(const Position& p, Big x, U y, bool synthetic) {
    // The ordinary product is below 2^40. Synthetic inputs can be full width.
    Digits result;
    if (synthetic) result = p.multiply(p.power(x),p.power(y << 4));
    else result = p.power((x*y) << 4);
    return result.value() == p.q-p.one.value();
}

__global__ void __launch_bounds__(threads) join(
        const W* positions, const Axis* plans, const U* parameters,
        Output* out, Hit* records, Fixture control, Digits* audit) {
    __shared__ Workspace table;
    const U lane = threadIdx.x;
    const W k = positions[blockIdx.x];
    const Position p(k);
    const Index index(k,parameters);
    const bool sample = k == control.k;
    for (U i=lane; i<buckets; i+=threads) table.heads[i] = end;
    build<true>(p,k,plans[1],table.cache);
    for (U j=lane; j<axes; j+=threads) {
        const Digits inverse = p.assemble(plans[1].output[j],table.cache);
        const Digits key(p.q-inverse.value());
        if (sample) audit[axes+j] = key;
        const U tag = index.tag(key);
        const U previous = atomicExch(&table.heads[tag&(buckets-1)],j);
        table.links[j] = ((tag >> 11) << 12) | previous;
    }
    // Finish all inserts and link writes before any probe or cache reuse.
    __syncthreads();
    build<false>(p,k,plans[0],table.cache);
    for (U i=lane; i<axes; i+=threads) {
        const Digits key = p.assemble(plans[0].output[i],table.cache);
        if (sample) audit[i] = key;
        Big x = plans[0].value[i];
        U tag = index.tag(key);
        if (sample && i<3) {
            // Two positives and a deliberately wrong tag on a negative.
            Big injected = (Big(control.high) << 64) | control.low;
            if (i==1) injected = p.q-injected;
            tag = index.tag(p.power(injected));
            if (i<2) x = injected;
        }
        U j = table.heads[tag&(buckets-1)];
        U walked = 0;
        while (j != end) {
            if (j>=axes || ++walked>axes) {
                atomicAdd(&out->errors,1ULL);
                break;
            }
            const U link = table.links[j];
            if (link >> 12 == tag >> 11) {
                atomicAdd(&out->confirmations,1ULL);
                if (confirm(p,x,plans[1].value[j],sample && i<2)) {
                    const auto at = atomicAdd(&out->hits,1ULL);
                    if (at<capacity) records[at] = {k,i,j};
                }
            }
            j = link&end;
        }
    }
}

void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

template<typename T>
T* allocate(U count) {
    T* data;
    check(cudaMalloc(&data,count*sizeof(T)));
    return data;
}

// Independent ordinary arithmetic for all reported positives.
Big ordinary(Big x, Big q) {
    x %= q;
    for (int i=0; i<23; ++i) {
        Big product = 0;
        for (Big y=x; y; y>>=1) {
            if (y&1) {
                product += x;
                if (product >= q) product -= q;
            }
            x += x;
            if (x >= q) x -= q;
        }
        x = product;
    }
    return x;
}

W fold(W state, W item) {
    return (state^item)*1099511628211ULL;
}

struct Screen {
    Axis* plans = allocate<Axis>(2);
    U* parameters = allocate<U>(16);
    U* counts = allocate<U>(large/width);
    U* used = allocate<U>(1);
    W* positions = allocate<W>(large);
    Digits* audit = allocate<Digits>(2*axes);
    Output* out = allocate<Output>(1);
    Hit* records = allocate<Hit>(capacity);
    uint4* rows;
    U row_count;

    Screen() {
        const std::vector<uint4> strikes = mask_rows();
        row_count = U(strikes.size());
        rows = allocate<uint4>(row_count);
        check(cudaMemcpy(rows,strikes.data(),row_count*sizeof(uint4),cudaMemcpyHostToDevice));
        check(cudaMemcpy(plans,host_axes,sizeof(host_axes),cudaMemcpyHostToDevice));
        check(cudaMemcpy(parameters,host_parameters,sizeof(host_parameters),cudaMemcpyHostToDevice));
    }

    void run(U b, W start, U length, Fixture control={}) {
        const W first = W(1) << (b-25);
        require(start>=first && start+length<=2*first && length<=large && length%width==0,
                "outside band");
        const U blocks = length/width;
        const auto begin = Clock::now();
        check(cudaMemset(used,0,sizeof(U)));
        check(cudaMemset(out,0,sizeof(Output)));
        if (control.k) check(cudaMemset(audit,255,2*axes*sizeof(Digits)));
        gate<<<blocks,256>>>(rows,row_count,start,counts,used,positions,length);
        check(cudaGetLastError());
        U n;
        check(cudaMemcpy(&n,used,sizeof(U),cudaMemcpyDeviceToHost));
        require(n<=length,"gate size");
        if (n) {
            join<<<n,threads>>>(positions,plans,parameters,out,records,control,audit);
            check(cudaGetLastError());
        }
        Output result;
        check(cudaMemcpy(&result,out,sizeof(Output),cudaMemcpyDeviceToHost));
        std::vector<U> kept(blocks);
        check(cudaMemcpy(kept.data(),counts,blocks*sizeof(U),cudaMemcpyDeviceToHost));
        require(!result.errors && result.hits<=capacity,"chain or hit overflow");
        U masked = 0;
        for (U count : kept) {
            require(count<=width,"mask count");
            masked += count;
        }
        require(n<=masked && result.hits<=result.confirmations &&
                result.confirmations<=W(n)*axes*axes,"inconsistent totals");
        std::vector<Hit> hits(result.hits);
        if (result.hits)
            check(cudaMemcpy(hits.data(),records,result.hits*sizeof(Hit),cudaMemcpyDeviceToHost));
        std::set<std::tuple<W,U,U>> seen;
        const bool transfer = b==41 || b==42;
        for (const Hit& hit : hits) {
            require(hit.k>=start && hit.k<start+length && hit.x<axes && hit.y<axes,
                    "hit out of range");
            require(seen.emplace(hit.k,hit.x,hit.y).second,"duplicate hit");
            const Big q = (Big(hit.k)<<24)+1;
            Big x = host_axes[0].value[hit.x];
            if (hit.k==control.k && hit.x<2) {
                x = (Big(control.high)<<64) | control.low;
                if (hit.x) x = q-x;
            }
            require(ordinary((x*host_axes[1].value[hit.y])<<4,q)==q-1,"spurious hit");
            if (!control.k && !transfer)
                std::printf("HIT %llu %u %u\n",Print(hit.k),hit.x,hit.y);
        }
        if (transfer) {
            W hash = 0;
            for (const auto& [k,i,j] : seen)
                hash = fold(fold(fold(hash,k),i),j);
            std::printf("TRANSFER %u %llu %016llx\n",b,result.hits,Print(hash));
        } else if (control.k) {
            require(result.hits==2 && result.confirmations>=3 &&
                    seen.count({control.k,0,0}) && seen.count({control.k,1,0}),"injected hits");
            std::vector<W> accepted(n);
            std::vector<Digits> keys(2*axes);
            check(cudaMemcpy(accepted.data(),positions,n*sizeof(W),cudaMemcpyDeviceToHost));
            check(cudaMemcpy(keys.data(),audit,2*axes*sizeof(Digits),cudaMemcpyDeviceToHost));
            std::sort(accepted.begin(),accepted.end());
            W gate_hash = 0, key_hash = 0;
            for (W k : accepted) gate_hash = fold(gate_hash,k);
            for (Digits key : keys)
                key_hash = fold(fold(fold(key_hash,key.a),key.b),key.c);
            std::printf("AUDIT %u %llu %u %u %016llx %016llx %llu %llu\n",b,Print(control.k),
                        masked,n,Print(gate_hash),Print(key_hash),result.confirmations,result.hits);
        } else {
            const double time = std::chrono::duration<double>(Clock::now()-begin).count();
            std::printf("WINDOW %u %llu %u %u %u %llu %llu %.9f\n",b,Print(start),length,
                        masked,n,result.confirmations,result.hits,time);
        }
    }
};

template<typename Kernel>
void resources(const char* name, Kernel kernel, int size) {
    cudaFuncAttributes info{};
    int active;
    check(cudaFuncGetAttributes(&info,kernel));
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,size,0));
    require(active>0,"kernel does not fit");
    std::printf("KERNEL %s %d %d %zu %zu %d\n",name,size,info.numRegs,
                info.localSizeBytes,info.sharedSizeBytes,active);
}

void trial() {
    const auto begin = Clock::now();
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    resources("gate",gate,256);
    resources("join",join,threads);
    Screen screen;
    std::printf("SETUP %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
    for (U b=73; b<=86; ++b)
        screen.run(b,W(1)<<(b-25),width,fixtures[b-73]);
    for (U b : {41u,42u}) screen.run(b,W(1)<<(b-25),U(1)<<(b-25));
    for (U b=73; b<=86; ++b) screen.run(b,W(5)<<(b-27),large);
    for (U i=0; i<64; ++i) screen.run(83,(W(7)<<(83-27))+W(i)*large,large);
    std::printf("WALL %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
}
} // namespace

int main() {
    try {
        trial();
        std::puts("PASS PROGRESSION");
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
