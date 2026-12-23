// Out-of-place middle stage only. Reuse the exact same prepared inputs on every pass.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <exception>
#include <stdexcept>
#include <vector>
#include "gfn_skipped_pair_transform.cuh"
#include "gfn_discovery_float_roots.h"

namespace {
using U = uint32_t;
using I = int64_t;
using float_pack::Split;
namespace k = folded_transform;
namespace integer = folded_transform::detail;
namespace fp = float_ntt;
using Clock = std::chrono::steady_clock;
constexpr int n = 1<<21;
constexpr int moduli[] = {5767169,7340033,13631489,14155777};
constexpr int shared = 8192*sizeof(float)+1088*sizeof(integer::TileWord);
static_assert(shared == 50176 && k::size == n && k::fields == 11);

void require(bool good, const char* reason) {
    if (!good) throw std::runtime_error(reason);
}

void check(cudaError_t result) {
    require(result==cudaSuccess,cudaGetErrorString(result));
}

#include "gfn_warp_sensor.cuh"
#include "gfn_discovery_float_order.h"

template<class T>
T* allocate(size_t count) {
    T* p = nullptr;
    check(cudaMalloc(&p,count*sizeof(T)));
    return p;
}

template<class T>
T* upload(const std::vector<T>& input) {
    T* p = allocate<T>(input.size());
    check(cudaMemcpy(p,input.data(),input.size()*sizeof(T),cudaMemcpyHostToDevice));
    return p;
}

// The input is a geometric progression with two extra impulses.
// Compute its negacyclic square independently of both transforms.
struct Sequence {
    int q;
    std::vector<int> powers;
    static constexpr int at[] = {17,n-3};
    static constexpr int change[] = {12345,-67123};

    explicit Sequence(int modulus) : q(modulus), powers(n+1) {
        powers[0] = 1;
        for (int i=0; i<n; ++i)
            powers[i+1] = int(I(powers[i])*(20261223+q%103)%q);
    }

    int input(int i) const {
        int value = powers[i];
        for (int j=0; j<2; ++j) if (i==at[j]) value += change[j];
        return fp::centered(value,q);
    }

    void verify(int i, int observed) const {
        const I wrap = I(powers[n])*powers[i]%q;
        I raw = I(i+1)*powers[i]-(n-1-i)*wrap;
        for (int j=0; j<2; ++j) {
            const int offset = i-at[j];
            raw += 2*I(change[j])*(offset<0 ? -powers[n+offset] : powers[offset]);
            for (int h=0; h<2; ++h) {
                const int pos = at[j]+at[h];
                if (pos%n==i) raw += I(change[j])*(pos<n ? change[h] : -change[h]);
            }
        }
        require(-q<observed && observed<q && (I(observed)*(1<<14)-raw)%q==0,
                "square disagrees with integer formula");
    }
};

int packed_slot(int field, int i) {
    return (i%4096/16*4+field)*float_pack::span+float_pack::position<false>(i/4096,i%16);
}

struct Images {
    U* words;
    Split packed;
};

struct Tables {
    const k::Bank* ordinary;
    const fp::Bank* small;
};

template<bool Small>
__global__ void __launch_bounds__(512,1) pair_only(Split dst, Split src, const fp::Bank* banks) {
    __shared__ float scratch[8192];
    fp::row_pair<Small>(dst,src,banks,scratch);
}

// Mode 1 runs just the FP pair. Mode 2 runs just the integer rows.
// Mode 3 runs both on identical addresses with the same resident kernel.
template<bool Small>
__global__ void __launch_bounds__(768,1) together(Images dst, Images src, Tables tables,
                                                  int mode, int first, int rows) {
    extern __shared__ __align__(16) unsigned char storage[];
    const int t = threadIdx.x;
    if (t<512) {
        if (mode&1)
            fp::row_pair<Small>(dst.packed,src.packed,tables.small,reinterpret_cast<float*>(storage));
    } else if (mode&2) {
        auto* scratch = reinterpret_cast<integer::TileWord*>(storage+8192*sizeof(float));
        // In a 256 x 2 grid the integer subgroup occupies lanes 512..767.
        // Expose both ranges to the compiler to avoid signed divisions and spills.
        const int block = (blockIdx.y*256+blockIdx.x)&511;
        const int lane = t&255;
        #pragma unroll 1
        for (int i=0; i<rows; ++i) {
            integer::integer_row(dst.words,src.words,tables.ordinary,first+i,block,lane,scratch);
            // The last read of a row must finish before any reuse.
            asm volatile("barrier.sync 2, 256;" ::: "memory");
        }
    }
}

template<class T>
__global__ void compare(const T* current, const T* reference, int count, U* fault) {
    const int i = int(blockIdx.x)*256+threadIdx.x;
    if (i>=count) return;
    const T expected = reference ? reference[i] : T(0xa5a5a5a5u);
    if (current[i]!=expected) atomicOr(fault,1u);
}

template<class Kernel>
void stats(const char* name, Kernel fn, int threads, int dynamic) {
    if (dynamic) check(cudaFuncSetAttribute(fn,cudaFuncAttributeMaxDynamicSharedMemorySize,dynamic));
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,fn));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,fn,threads,dynamic));
    require(active>0 && attr.binaryVersion==75,"unexpected residency or target");
    std::printf("KERNEL %s %d %zu %zu %d\n",name,attr.numRegs,attr.sharedSizeBytes+dynamic,
                attr.localSizeBytes,active);
}

void compact(U* dst, const U* src) {
    constexpr size_t tile = sizeof(U)*16384;
    check(cudaMemcpy2D(dst,8*tile,src,11*tile,8*tile,128,cudaMemcpyDeviceToDevice));
}

template<bool Inverse>
void columns(Split image, const fp::Bank* roots) {
    fp::columns<Inverse,true><<<dim3(256,2),512>>>(image,roots);
    fp::columns<Inverse,false><<<dim3(256,2),512>>>(image,roots);
    check(cudaGetLastError());
}

struct Experiment {
    Tables tables{};
    U* full = allocate<U>(11*n);
    U* full_gold = allocate<U>(11*n);
    Images src{allocate<U>(8*n), {allocate<uint16_t>(4*n),allocate<int8_t>(4*n)}};
    Images gold{allocate<U>(8*n), {allocate<uint16_t>(4*n),allocate<int8_t>(4*n)}};
    Images dst{allocate<U>(11*n), {allocate<uint16_t>(4*n),allocate<int8_t>(4*n)}};
    U* fault = allocate<U>(1);

    void prepare_integer() {
        tables.ordinary = upload(k::roots());
        std::vector<U> input(11*n);
        for (int j=0; j<11; ++j) {
            const Sequence seq(k::primes[j]);
            for (int i=0; i<n; ++i) input[j*n+i] = U(seq.input(i));
        }
        check(cudaMemcpy(dst.words,input.data(),input.size()*sizeof(U),cudaMemcpyHostToDevice));
        integer::columns<false><<<dim3(256,11),512>>>(full,dst.words,tables.ordinary);
        integer::middle<<<dim3(512,11),256>>>(full_gold,full,tables.ordinary);
        check(cudaGetLastError());
        compact(src.words,full);
        compact(gold.words,full_gold);
        integer::columns<true><<<dim3(256,11),512>>>(dst.words,full_gold,tables.ordinary);
        check(cudaGetLastError());
        check(cudaMemcpy(input.data(),dst.words,input.size()*sizeof(U),cudaMemcpyDeviceToHost));
        for (int j=0; j<11; ++j) {
            const Sequence seq(k::primes[j]);
            for (int i=0; i<n; ++i) {
                const int at = (i%4096/32*11+j)*16384+i/4096*32+i%32;
                seq.verify(i,int32_t(input[at]));
            }
        }
        std::printf("ORACLE K %d\n",11*n);
    }

    void prepare_fp() {
        std::vector<fp::Bank> banks(4);
        std::vector<uint16_t> low(4*n);
        std::vector<int8_t> high(4*n);
        const Split input{low.data(),high.data()};
        for (int j=0; j<4; ++j) {
            const int q = moduli[j];
            fp::fill_bank(banks[j],fp::roots(q,n/8),{float(q),1.0f/q});
            const Sequence seq(q);
            for (int i=0; i<n; ++i) input.store(packed_slot(j,i),seq.input(i));
        }
        tables.small = upload(banks);
        check(cudaMemcpy(src.packed.low,low.data(),8*n,cudaMemcpyHostToDevice));
        check(cudaMemcpy(src.packed.high,high.data(),4*n,cudaMemcpyHostToDevice));
        columns<false>(src.packed,tables.small);
        pair_only<true><<<dim3(256,2),512>>>(gold.packed,src.packed,tables.small);
        pair_only<false><<<dim3(256,2),512>>>(gold.packed,src.packed,tables.small);
        check(cudaGetLastError());
        check(cudaMemcpy(dst.packed.low,gold.packed.low,8*n,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(dst.packed.high,gold.packed.high,4*n,cudaMemcpyDeviceToDevice));
        columns<true>(dst.packed,tables.small);
        check(cudaMemcpy(low.data(),dst.packed.low,8*n,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(high.data(),dst.packed.high,4*n,cudaMemcpyDeviceToHost));
        for (int j=0; j<4; ++j) {
            const Sequence seq(moduli[j]);
            for (int i=0; i<n; ++i) seq.verify(i,input.load(packed_slot(j,i)));
        }
        std::printf("ORACLE FP %d\n",4*n);
    }

    void launch(char arm) {
        if (arm=='K') {
            integer::middle<<<dim3(512,11),256>>>(dst.words,full,tables.ordinary);
        } else if (arm=='S') {
            integer::eight<<<dim3(512,8),256>>>(dst.words,src.words,tables.ordinary);
            pair_only<true><<<dim3(256,2),512>>>(dst.packed,src.packed,tables.small);
            pair_only<false><<<dim3(256,2),512>>>(dst.packed,src.packed,tables.small);
        } else {
            const bool partial = arm=='T';
            const int mode = arm=='F' ? 1 : arm=='I' ? 2 : 3;
            if (partial)
                integer::eight<<<dim3(512,3),256>>>(dst.words,src.words,tables.ordinary);
            together<true><<<dim3(256,2),768,shared>>>(dst,src,tables,mode,partial?3:0,partial?2:4);
            together<false><<<dim3(256,2),768,shared>>>(dst,src,tables,mode,partial?5:4,partial?3:4);
        }
    }

    bool matches(char arm, bool guard_unused=false) {
        check(cudaMemset(fault,0,sizeof(U)));
        const int count = (arm=='K'?11:arm=='F'?0:8)*n;
        if (count) {
            compare<<<count/256,256>>>(dst.words,arm=='K'?full_gold:gold.words,count,fault);
        }
        if (guard_unused && count<11*n) {
            const int unused = 11*n-count;
            compare<U><<<unused/256,256>>>(dst.words+count,nullptr,unused,fault);
        }
        const bool packed = arm!='K' && arm!='I';
        if (packed || guard_unused) {
            compare<<<4*n/256,256>>>(dst.packed.low,packed?gold.packed.low:nullptr,4*n,fault);
            compare<<<4*n/256,256>>>(dst.packed.high,packed?gold.packed.high:nullptr,4*n,fault);
        }
        check(cudaGetLastError());
        U bad = 0;
        check(cudaMemcpy(&bad,fault,sizeof(bad),cudaMemcpyDeviceToHost));
        return bad==0;
    }

    void damage_checks() {
        launch('B');
        require(matches('B'),"initial combined comparison");
        auto corrupt = [](auto* data) {
            uint8_t byte;
            check(cudaMemcpy(&byte,data,1,cudaMemcpyDeviceToHost));
            byte ^= 1;
            check(cudaMemcpy(data,&byte,1,cudaMemcpyHostToDevice));
        };
        corrupt(dst.words+8*n-1);
        require(!matches('I') && matches('F'),"missed integer fault");
        corrupt(dst.packed.high+4*n-1);
        require(!matches('F'),"missed high byte fault");
        corrupt(dst.packed.high+4*n-1);
        corrupt(dst.packed.low);
        require(!matches('F'),"missed low word fault");
        std::puts("DAMAGE 3");
    }

    void measure() {
        GpuSensor sensor;
        cudaEvent_t start, stop;
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
        constexpr int repeats = 32;
        for (int round=0; round<14; ++round) {
            for (int slot=0; slot<6; ++slot) {
                const char arm = orders[round][slot];
                check(cudaMemset(dst.words,0xa5,sizeof(U)*11*n));
                check(cudaMemset(dst.packed.low,0xa5,8*n));
                check(cudaMemset(dst.packed.high,0xa5,4*n));
                check(cudaDeviceSynchronize());
                sensor.sample(round,slot);
                const auto before = Clock::now();
                check(cudaEventRecord(start));
                for (int i=0; i<repeats; ++i) launch(arm);
                check(cudaEventRecord(stop));
                check(cudaGetLastError());
                check(cudaEventSynchronize(stop));
                const double wall = std::chrono::duration<double,std::milli>(Clock::now()-before).count();
                float ms = 0;
                check(cudaEventElapsedTime(&ms,start,stop));
                require(matches(arm,true),"incorrect timed output or inactive region changed");
                std::printf("SAMPLE %d %d %c %d %.9f %.9f\n",round,slot,arm,repeats,ms,wall);
            }
        }
        check(cudaEventDestroy(start));
        check(cudaEventDestroy(stop));
    }
};

void trial() {
    cudaDeviceProp prop{};
    check(cudaGetDeviceProperties(&prop,0));
    require(prop.major==7 && prop.minor==5 && prop.multiProcessorCount==40 &&
            std::strstr(prop.name,"T4"),"expected T4");
    stats("K",integer::middle,256,0);
    stats("E",integer::eight,256,0);
    stats("FS",pair_only<true>,512,0);
    stats("FL",pair_only<false>,512,0);
    stats("BS",together<true>,768,shared);
    stats("BL",together<false>,768,shared);
    Experiment bench;
    bench.prepare_integer();
    bench.prepare_fp();
    bench.damage_checks();
    bench.measure();
}
} // namespace

int main() {
    try {
        trial();
        check(cudaDeviceReset());
        std::puts("PASS FLOAT MIDDLE");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
