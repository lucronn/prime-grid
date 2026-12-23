// Common 5,350-key parity grid, with and without cached pair products.
#include "gfn_progression_gate.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <tuple>

namespace {
using namespace progression;
using Print = unsigned long long;
using Clock = std::chrono::steady_clock;
constexpr U side = 2675, buckets = 2048, end = 4095;
constexpr U threads = 320, width = 8192, large = 1u<<22, capacity = 1u<<19;
constexpr U stride = (side+7)/8;
struct Control {
    U bits;
    W k, low;
    U high, a, b, c;
};
struct Window { U bits; W start; U first; };
#include "gfn_discovery_grid_plan.h"

struct Grid {
    U parameters[16], seeds[119], slots[119], stops[levels], steps[220], pairs[859];
    U direct[2*side], cached[2*side], values[2*side][3];
    unsigned char inside[side][stride];

    __host__ __device__ Big value(U i) const {
        return Big(values[i][0]) | (Big(values[i][1])<<32) | (Big(values[i][2])<<64);
    }
    __host__ __device__ bool eligible(U i, U j) const {
        return (inside[j][i/8] >> (i%8)) & 1u;
    }
};
static_assert(sizeof(Grid)==table_bytes);
struct Workspace {
    Digits cache[438];
    U heads[buckets], links[side], bitmap[buckets];
};
static_assert(sizeof(Workspace)==32340);
struct Hit { W k; U i, j; };
struct Output { Print hits, checks, errors; };
static_assert(W(large)*side*side < (W(1)<<45));

__host__ __device__ Big original(const Grid& grid, U i, const Control& control, W k, Big q) {
    if (control.bits==41 || control.k!=k || i>=2) return grid.value(i);
    const Big x = (Big(control.high)<<64) | control.low;
    return i ? q-x : x;
}

// Only the rare tag matches take this path. An axis fits in 96 bits.
// Split at R=2^87 before converting to the Montgomery representation.
__device__ Digits convert(const Position& p, Big x) {
    const Digits low = p.multiply(Digits(x&((Big(1)<<87)-1)),p.scale);
    const Digits high = p.multiply(Digits(x>>87),p.scale);
    const Big sum = low.value()+p.multiply(high,p.scale).value();
    return Digits(sum>=p.q ? sum-p.q : sum);
}

__device__ bool confirm(const Position& p, Big x, Big y) {
    Digits z = p.multiply(convert(p,x),convert(p,y));
    for (int s=0; s<21; ++s) z = p.multiply(z,z);
    return z.value()==p.q-p.one.value();
}

__device__ __forceinline__ Digits pair_product(const Position& p, const Workspace& w, U code) {
    return p.multiply(w.cache[code&1023],w.cache[(code>>10)&1023]);
}

__device__ __forceinline__ void build_pairs(const Position& p, Workspace& w, const U* codes,
                                            U count, U dest) {
    __syncthreads();
    if (threadIdx.x<count)
        w.cache[dest+threadIdx.x] = pair_product(p,w,codes[threadIdx.x]);
    __syncthreads();
}

template<bool Cached>
__global__ void __launch_bounds__(threads,2) join(
    const W* positions, const Grid* data, Control control, Output* out, Hit* records, Digits* audit) {
    __shared__ Workspace w;
    const Grid& grid = *data;
    const U lane = threadIdx.x;
    const W k = positions[blockIdx.x];
    const Position p(k);
    const Index index(k,grid.parameters);
    const bool sample = control.k==k;
    const U multiplier = control.bits==41 ? 1 : 5;
    for (U j=lane; j<buckets; j+=threads) {
        w.heads[j] = end;
        w.bitmap[j] = 0;
    }
    if (lane<119) {
        const W base = grid.seeds[lane]*(lane<58 ? 1 : multiplier);
        Digits z = p.multiply(Digits(base*base),p.scale);
        #pragma unroll 1
        for (U n=0; n<20; ++n) z = inverse_gate::square(z,p.modulus,0);
        const Big v = z.value();
        w.cache[grid.slots[lane]] = Digits(v>=p.q ? v-p.q : v);
    }
    U first = 0;
    for (U level=0; level<levels; ++level) {
        __syncthreads();
        const U stop = grid.stops[level];
        if (first+lane<stop) {
            const U code = grid.steps[first+lane];
            w.cache[code>>20] = pair_product(p,w,code);
        }
        first = stop;
    }
    if constexpr (Cached) build_pairs(p,w,grid.pairs,223,174);
    else __syncthreads();
    for (U i=lane; i<side; i+=threads) {
        const Digits z = Cached ? pair_product(p,w,grid.cached[i]) :
                                  p.assemble(grid.direct[i],w.cache);
        if (sample) audit[i] = z;
        Digits lookup = z;
        if (sample && multiplier==5 && i<3) {
            lookup.a = control.a;
            lookup.b = control.b;
            lookup.c = control.c;
        }
        const U tag = index.tag(lookup);
        const U bucket = tag&2047;
        atomicOr(&w.bitmap[bucket],1u<<((tag>>11)&31));
        const U prior = atomicExch(&w.heads[bucket],i);
        w.links[i] = ((tag>>11)<<12) | prior;
    }
    // Finish every insert before probing. When the left keys have been
    // consumed, slots 120..437 can hold one half of the right pair table.
    for (U batch=0; batch<(Cached ? 2u : 1u); ++batch) {
        if constexpr (Cached) build_pairs(p,w,grid.pairs+223+318*batch,318,120);
        else __syncthreads();
        const U stop = Cached && !batch ? split : side;
        for (U pos=(batch ? split : 0)+lane; pos<stop; pos+=threads) {
            const U code = Cached ? grid.cached[side+pos] : grid.direct[side+pos];
            const U j = Cached ? code>>20 : pos;
            const Digits v = Cached ? pair_product(p,w,code) : p.assemble(code,w.cache);
            const Digits z(v.value() ? p.q-v.value() : 0);
            if (sample) audit[side+j] = z;
            const U tag = index.tag(z), bucket = tag&2047;
            if (!(w.bitmap[bucket] & (1u<<((tag>>11)&31)))) continue;
            U walked = 0;
            for (U i=w.heads[bucket]; i!=end;) {
                if (i>=side || ++walked>side) {
                    atomicAdd(&out->errors,1ULL);
                    break;
                }
                const U link = w.links[i];
                if ((link>>12)==(tag>>11)) {
                    const bool plant = sample && multiplier==5 && !j && i<3;
                    if (plant || grid.eligible(i,j)) {
                        atomicAdd(&out->checks,1ULL);
                        const Big x = original(grid,i,control,k,p.q);
                        if (confirm(p,x,multiplier*grid.value(side+j))) {
                            const auto at = atomicAdd(&out->hits,1ULL);
                            if (at<capacity) records[at] = {k,i,j};
                        }
                    }
                }
                i = link&end;
            }
        }
    }
}

void require(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}
void check(cudaError_t status) {
    require(status==cudaSuccess,cudaGetErrorString(status));
}
template<class T>
T* allocate(U count) {
    T* ptr;
    check(cudaMalloc(&ptr,count*sizeof(T)));
    return ptr;
}
W fold(W hash, W item) { return (hash^item)*1099511628211ULL; }

void load(Grid& data) {
    std::ifstream stream("grid.hex");
    std::string raw;
    stream >> raw;
    require(raw.size()==2*sizeof(Grid),"wrong grid size");
    auto nibble = [](char c) {
        if ('0'<=c && c<='9') return c-'0';
        require('a'<=c && c<='f',"invalid grid encoding");
        return c-'a'+10;
    };
    auto* bytes = reinterpret_cast<unsigned char*>(&data);
    W digest = 0;
    for (U i=0; i<sizeof(Grid); ++i) {
        bytes[i] = (nibble(raw[2*i])<<4) | nibble(raw[2*i+1]);
        if (i%4==3) {
            U v;
            std::memcpy(&v,bytes+i-3,4);
            digest = fold(digest,v);
        }
    }
    require(digest==table_hash,"bad grid checksum");
}

Big multiply(Big x, Big y, Big q) {
    Big result = 0;
    for (x%=q; y; y>>=1) {
        if (y&1) {
            result += x;
            if (result>=q) result -= q;
        }
        x += x;
        if (x>=q) x -= q;
    }
    return result;
}

struct Result {
    std::vector<W> passes;
    std::vector<std::tuple<W,U,U>> hits;
    U masked = 0;
    W checks = 0, keys = 0;
    bool operator==(const Result& other) const {
        return masked==other.masked && checks==other.checks && keys==other.keys &&
               passes==other.passes && hits==other.hits;
    }
};

struct Screen {
    Grid grid;
    Grid* data = allocate<Grid>(1);
    uint4* rows = allocate<uint4>(2696);
    U* counts = allocate<U>(large/width);
    U* used = allocate<U>(1);
    W* positions = allocate<W>(large);
    Output* out = allocate<Output>(1);
    Hit* records = allocate<Hit>(capacity);
    Digits* audit = allocate<Digits>(2*side);

    Screen() {
        load(grid);
        const auto strikes = mask_rows();
        require(strikes.size()==2696,"unexpected sieve size");
        check(cudaMemcpy(rows,strikes.data(),2696*sizeof(uint4),cudaMemcpyHostToDevice));
        check(cudaMemcpy(data,&grid,sizeof(grid),cudaMemcpyHostToDevice));
    }

    Result run(U bits, W start, U length, U arm, Control control={}) {
        const W low = W(1)<<(bits-23);
        require(start>=low && start+length<=2*low && length<=large && length%width==0,
                "invalid interval");
        require((bits==41 && start==(W(1)<<18) && length==width && control.bits==41) ||
                (bits>=71 && bits<=83 && control.bits!=41 && start+length<=(W(5)<<58)),
                "unsupported band");
        const U blocks = length/width;
        const auto begin = Clock::now();
        check(cudaMemset(used,0,sizeof(U)));
        check(cudaMemset(out,0,sizeof(Output)));
        if (control.k) check(cudaMemset(audit,255,2*side*sizeof(Digits)));
        gate<<<blocks,256>>>(rows,2696,start,counts,used,positions,length);
        check(cudaGetLastError());
        U n;
        check(cudaMemcpy(&n,used,sizeof(U),cudaMemcpyDeviceToHost));
        require(n<=length,"position overflow");
        if (n) {
            if (arm) join<true><<<n,threads>>>(positions,data,control,out,records,audit);
            else join<false><<<n,threads>>>(positions,data,control,out,records,audit);
            check(cudaGetLastError());
        }
        Output result;
        check(cudaMemcpy(&result,out,sizeof(Output),cudaMemcpyDeviceToHost));
        std::vector<U> kept(blocks);
        check(cudaMemcpy(kept.data(),counts,blocks*sizeof(U),cudaMemcpyDeviceToHost));
        require(!result.errors && result.hits<=capacity,"chain or hit overflow");
        Result r;
        for (U count : kept) {
            require(count<=width,"invalid survivor count");
            r.masked += count;
        }
        r.checks = result.checks;
        require(n<=r.masked && result.hits<=result.checks && result.checks<=W(n)*side*side,
                "invalid totals");
        std::vector<Hit> triples(result.hits);
        if (result.hits)
            check(cudaMemcpy(triples.data(),records,result.hits*sizeof(Hit),cudaMemcpyDeviceToHost));
        for (const auto& hit : triples) {
            const U i = hit.i, j = hit.j;
            const W k = hit.k;
            require(k>=start && k<start+length && i<side && j<side,"hit range");
            const bool planted = control.bits!=41 && k==control.k && i<2 && !j;
            require(planted || grid.eligible(i,j),"ineligible hit");
            const Big q = (Big(k)<<22)+1;
            const Big x = original(grid,i,control,k,q);
            Big z = multiply(x,grid.value(side+j)*(bits==41 ? 1 : 5),q);
            for (U s=0; s<21; ++s) z = multiply(z,z,q);
            require(z==q-1,"unverified result");
            r.hits.emplace_back(k,i,j);
        }
        std::sort(r.hits.begin(),r.hits.end());
        require(std::adjacent_find(r.hits.begin(),r.hits.end())==r.hits.end(),"duplicate hit");
        const double seconds = std::chrono::duration<double>(Clock::now()-begin).count();

        // Full pass lists and audit fingerprints are controls outside the timer.
        r.passes.resize(n);
        if (n) check(cudaMemcpy(r.passes.data(),positions,n*sizeof(W),cudaMemcpyDeviceToHost));
        std::sort(r.passes.begin(),r.passes.end());
        W pass_hash = 0, hit_hash = 0, previous = start-1;
        for (W k : r.passes) {
            require(previous<k && k<start+length,"duplicate or invalid pass");
            pass_hash = fold(pass_hash,k);
            previous = k;
        }
        for (auto [k,i,j] : r.hits) hit_hash = fold(fold(fold(hit_hash,k),i),j);
        if (control.k) {
            std::vector<Digits> keys(2*side);
            check(cudaMemcpy(keys.data(),audit,2*side*sizeof(Digits),cudaMemcpyDeviceToHost));
            for (auto key : keys) {
                require(key.value()<(Big(control.k)<<22)+1,"invalid key");
                r.keys = fold(fold(fold(r.keys,key.a),key.b),key.c);
            }
            if (bits!=41) {
                require(result.hits==2 && result.checks>=3 &&
                        r.hits[0]==std::make_tuple(control.k,0u,0u) &&
                        r.hits[1]==std::make_tuple(control.k,1u,0u),"plant check failed");
            }
        }
        std::printf("TRIAL %u %llu %u %u %u %u %llu %llu %016llx %016llx %016llx %.9f\n",
                    bits,Print(start),length,arm,r.masked,n,result.checks,result.hits,
                    Print(pass_hash),Print(hit_hash),Print(r.keys),seconds);
        return r;
    }

    void compare(U bits, W start, U length, U first, Control control={}) {
        const Result a = run(bits,start,length,first,control);
        const Result b = run(bits,start,length,1-first,control);
        require(a==b,"paired screen disagreement");
        if (!control.k && start!=(W(3)<<57)) {
            require(run(bits,start,length,1-first)==a,"first repeat disagreement");
            require(run(bits,start,length,first)==a,"second repeat disagreement");
        }
    }
};

template<class Kernel>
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
    resources("direct",join<false>,threads);
    resources("cached",join<true>,threads);
    Screen screen;
    std::printf("SETUP %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
    for (const Control& control : controls)
        screen.compare(control.bits,W(1)<<(control.bits-23),width,0,control);
    screen.compare(81,W(3)<<57,large,0);
    for (const Window& window : windows)
        screen.compare(window.bits,window.start,large,window.first);
    std::printf("WALL %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
}
} // namespace

int main() {
    try {
        trial();
        std::puts("PASS GRID");
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
