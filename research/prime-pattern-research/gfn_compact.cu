// Full-width comparison with the same independently checked exponent for four engines.
#define QUARTET_LAZY
#define main archived_quartet_main
#include "quartet_bench.cu"
#undef main
#define GFN_EMBED_ENGINES
#include "gfn_tail.cu"
#include "gfn_compact.cuh"
#include "gfn_compact_carry.cuh"
#ifdef GFN_SIGNED_CARRY
#include "gfn_signed_kernel.cuh"
#endif
#ifdef GFN_BOUNDARY
#include "gfn_boundary.cuh"
#endif
#ifdef GFN_STRIP
#include "gfn_strip.cuh"
#endif

namespace compact {
using quartet_schedule::prefix;
using quartet_schedule::witness;
using tail_trial::require;
using transform::check;
using transform::fields;
constexpr int block_bits = 48;
static_assert(witness == 3 || witness == 5);
static_assert(quartet_radix::D % witness != 0);
static_assert(sizeof(Field::Root) == sizeof(uint2)/2);

#ifdef GFN_STRIP
template<bool Fuse>
struct Engine : tail_trial::Reference {};

template<bool Fuse>
void apply_bits(Engine<Fuse>& engine, W bits, int count) {
    require(count > 0 && count <= block_bits,"invalid strip length");
    gfn_strip::advance<Fuse>(engine,bits,count);
}
#elif defined(GFN_SIGNED_CARRY)
template<bool Aligned>
struct Engine : tail_trial::Variant<2> {};

template<bool Aligned>
void apply_bits(Engine<Aligned>& engine, W bits, int count) {
    require(count > 0 && count <= block_bits,"invalid signed carry block length");
    constexpr unsigned halo = Aligned ? 8 : 2;
    for (int bit = count-1; bit > 0; --bit) {
        const unsigned multiplier = (bits >> bit)&1 ? witness : 1;
        lazy::columns<lazy::Shoup,false><<<dim3(512,fields),512>>>(engine.work,engine.input,engine.table);
        tail_trial::middle<2><<<dim3(1024,fields),256>>>(engine.work,engine.table);
        lazy::columns<lazy::Shoup,true><<<dim3(512,fields),512>>>(engine.work,engine.work,engine.table);
        carry_signed<halo>(engine.work,engine.input,engine.parity,engine.next,multiplier);
        std::swap(engine.parity,engine.next);
        check(cudaGetLastError());
    }
    // The last square always restores the ordinary canonical representation.
    engine.step(bits&1 ? witness : 1);
}
#elif defined(GFN_CARRY_ONLY) || defined(GFN_DEFER_ONLY) || defined(GFN_BOUNDARY)
struct Deferred : lazy::Shoup {
    explicit __device__ Deferred(U p) : lazy::Shoup(p) {}
    __device__ __forceinline__ U canonical(U value) const { return value; }
};

#ifdef GFN_BOUNDARY
template<bool Delay>
struct Engine : tail_trial::Reference {};

template<bool Delay>
void apply_bits(Engine<Delay>& engine, W bits, int count) {
    // Enter and leave each measured block with ordinary unscaled digits.
    // Within the block the output of each fused call is already transformed.
    using Inverse = std::conditional_t<Delay,Deferred,lazy::Shoup>;
    auto& input = engine.input;
    auto& work = engine.work;
    auto* table = engine.table;
    require(count > 0 && count <= block_bits,"invalid fused block length");
    lazy::columns<lazy::Shoup,false><<<dim3(512,fields),512>>>(work,input,table);
    for (int bit = count-1; bit >= 0; --bit) {
        const unsigned multiplier = (bits >> bit)&1 ? witness : 1;
        tail_trial::middle<2><<<dim3(1024,fields),256>>>(work,table);
        lazy::columns<Inverse,true><<<dim3(512,fields),512>>>(work,work,table);
        if (bit) {
            gfn_boundary::launch(work,input,engine.parity,engine.next,table,multiplier);
            std::swap(input,work);
        } else {
            carry_lazy(work,input,engine.parity,engine.next,multiplier);
        }
        std::swap(engine.parity,engine.next);
        check(cudaGetLastError());
    }
}

template<unsigned Multiplier>
void report_kernel() {
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,gfn_boundary::carry_forward<Multiplier>));
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
        &active,gfn_boundary::carry_forward<Multiplier>,gfn_boundary::threads,0));
    std::printf("BOUNDARY %u %d %zu %zu %d\n",Multiplier,attr.numRegs,
                attr.localSizeBytes,attr.sharedSizeBytes,active);
}
#else
// The two column trials keep the original forward and middle kernels.
template<bool Extra>
struct Engine : tail_trial::Reference {
    void step(unsigned multiplier) {
        lazy::columns<lazy::Shoup,false><<<dim3(512,fields),512>>>(work,input,table);
        tail_trial::middle<2><<<dim3(1024,fields),256>>>(work,table);
#ifdef GFN_DEFER_ONLY
        lazy::columns<Deferred,true,Extra><<<dim3(512,fields),512>>>(work,work,table);
        carry_lazy(work,input,parity,next,multiplier);
#else
        using Inverse = std::conditional_t<Extra,Deferred,lazy::Shoup>;
        lazy::columns<Inverse,true><<<dim3(512,fields),512>>>(work,work,table);
        carry_compact(work,input,parity,next,multiplier);
#endif
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};
#endif
#else
template<bool FastCarry>
struct Engine : lazy::Engine<Field,true,3> {
    void step(unsigned multiplier) {
        lazy::columns<Field,false><<<dim3(512,fields),512>>>(work,input,table);
        tail_trial::middle<2,Field><<<dim3(1024,fields),256>>>(work,table);
        lazy::columns<Field,true><<<dim3(512,fields),512>>>(work,work,table);
        if constexpr (FastCarry)
            carry_compact(work,input,parity,next,multiplier);
        else
            carry_lazy(work,input,parity,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};
#endif

template<class Prefix>
W pattern(int i, const Prefix& source) {
    W word = 0;
    for (int j=3*i; j<3*i+3; ++j) {
        const U chunk = (source.blocks[j/4] >> (48-16*(j%4))) & 0xffffu;
        word = (word << 16)+chunk;
    }
    return word;
}

template<class Arithmetic>
void apply_bits(Arithmetic& engine, W bits, int count) {
    for (int bit=count-1; bit>=0; --bit)
        engine.step((bits>>bit)&1 ? witness : 1);
}

template<class Arithmetic>
double measure(Arithmetic& engine, W bits) {
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    check(cudaEventRecord(begin));
    apply_bits(engine,bits,block_bits);
    check(cudaEventRecord(end));
    check(cudaEventSynchronize(end));
    float ms;
    check(cudaEventElapsedTime(&ms,begin,end));
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    return ms/block_bits;
}

struct Trial {
    tail_trial::Reference paired;
    tail_trial::Variant<2> two;
    Engine<false> small;
    Engine<true> fast;
    transform::Engine<true> wide;
    tail_trial::Image control, observed;
    std::vector<U> regular = std::vector<U>(transform::words);

    void compare(int step, bool independent) {
        control.read(paired);
        observed.read(two);
        require(observed.matches(control),"two-term mismatch");
        observed.read(small);
        require(observed.matches(control),"third engine mismatch");
        observed.read(fast);
        require(observed.matches(control),"fourth engine mismatch");
        if (independent) {
            wide.read(regular);
            require(verify_equivalent(regular.data(),control.residues.data(),control.parity.data()),
                    "wide reference differs");
        }
        std::printf("MATCH %d %d\n",step,int(independent));
    }

    void advance_all(W bits, int count) {
        apply_bits(wide,bits,count);
        apply_bits(paired,bits,count);
        apply_bits(two,bits,count);
        apply_bits(small,bits,count);
        apply_bits(fast,bits,count);
    }

    void start() {
        wide.seed();
        compare(0,true);
        for (int f=0; f<fields; ++f)
            require(control.residues[f*transform::size] == witness,"bad initial witness");
        require(control.parity[0] == 1,"bad seed parity");
        advance_all(prefix.first >> 1,27);
        compare(27,true);
        const auto before = regular;
        advance_all(prefix.first,1);
        compare(28,true);
        require(verify_prefix(before.data(),regular.data()),"GMP prefix mismatch");
        observed.residues.back() ^= 1;
        require(!control.matches(observed),"field mutation accepted");
        observed.residues.back() ^= 1;
        observed.parity.back() ^= 1;
        require(!control.matches(observed),"parity mutation accepted");
        std::puts("PASS GMP field parity");
    }

    void run() {
        start();
        // Each four-block half balances position and all directed adjacencies.
        constexpr int orders[4][4] = {{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
        for (int phase=0; phase<2; ++phase) {
            for (int i=0; i<8; ++i) {
                const W bits = phase ? 0 : pattern(i,prefix);
                double times[4] = {};
                const double ordinary = measure(wide,bits);
                int order = 0;
                for (int j=0; j<4; ++j) {
                    const int position = (phase ^ (i/4) ^ COMPACT_REVERSE) ? 3-j : j;
                    const int mode = orders[i%4][position];
                    order = 10*order+mode;
                    switch (mode) {
                    case 0: times[mode] = measure(paired,bits); break;
                    case 1: times[mode] = measure(two,bits); break;
                    case 2: times[mode] = measure(small,bits); break;
                    case 3: times[mode] = measure(fast,bits); break;
                    }
                }
                std::printf("%s %d %04d %012llX %.7f %.7f %.7f %.7f %.7f\n",
                            phase ? "PLAIN" : "MIXED",i,order,(unsigned long long)bits,
                            times[0],times[1],times[2],times[3],ordinary);
                compare(28+block_bits*(8*phase+i+1), i == 0 || i == 3 || i == 7);
            }
        }
    }
};
} // namespace compact

#ifndef GFN_GRID_PAIR
int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W %u\n",device.name,device.major,device.minor,
                quartet_radix::D,quartet_schedule::witness);
#ifdef GFN_BOUNDARY
    compact::report_kernel<1>();
    compact::report_kernel<quartet_schedule::witness>();
#endif
#ifdef GFN_STRIP
    gfn_strip::report("middle",gfn_strip::middle,256);
    gfn_strip::report("one",gfn_strip::boundary<1>,512);
    gfn_strip::report("three",gfn_strip::boundary<3>,512);
#endif
    compact::Trial trial;
    trial.run();
    std::puts("PASS COMPACT");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
#endif
