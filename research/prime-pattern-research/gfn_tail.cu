// Compare folded polynomial squares at the full GFN width.
#ifndef GFN_EMBED_ENGINES
#define QUARTET_LAZY
#define main archived_quartet_main
#include "quartet_bench.cu"
#undef main
#endif
#include "gfn_tail.cuh"
#include <type_traits>

namespace tail_trial {
using transform::U;
using transform::W;
using transform::check;
using transform::fields;
using transform::reorder;
using transform::size;
using transform::words;
using lazy::Shoup;
using lazy::run;
using Reference = lazy::Engine<Shoup,true,3>;
using quartet_schedule::prefix;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

// Keep the same row permutation, paired scheduling and two outer
// radix-16 sections as the reference. Change only the final 16 entries.
template<int Degree, class Field=Shoup>
__global__ void __launch_bounds__(256,3) middle(U* data, const typename Field::Root* table) {
    __shared__ U temp[4096];
    const int lane = threadIdx.x;
    const int block = (blockIdx.x >> 1) ^ ((blockIdx.x & 1) ? 1023 : 0);
    const int pos = blockIdx.y*size + block*4096 + lane;
    const int row = 1024+(block%64)*16+block/64;
    const Field f(lazy::moduli[blockIdx.y]);
    const auto* w = table+blockIdx.y*lazy::length;
    U x[16];
    #pragma unroll
    for (int i=0; i<16; ++i) x[i] = data[pos+i*256];
    run<4,false,1024>(x,f,w,row);
    reorder<256,16,1>(x,temp,lane);
    run<4,false,16384>(x,f,w,row*16+lane/16);
    reorder<16,1,1>(x,temp,lane);

    constexpr int levels = Degree == 4 ? 2 : 3;
    constexpr int base = 262144;
    const int start = row*256+lane;
    run<levels,false,base>(x,f,w,start);
    #pragma unroll
    for (int group=0; group<16/Degree; ++group) {
        const auto entry = w[start+(8/Degree-1+group/2)*base];
        uint2 t;
        if constexpr (std::is_same_v<Field,Shoup>) t = entry;
        else t = make_uint2(f.root(entry),entry-1);
        gfn_tail::square<Degree>(x+group*Degree,f.q,t.x,t.y,group&1);
    }
    run<levels,true,base>(x,f,w,start);
    reorder<1,16,1>(x,temp,lane);
    run<4,true,16384>(x,f,w,row*16+lane/16);
    reorder<16,256,1>(x,temp,lane);
    run<4,true,1024>(x,f,w,row);
    #pragma unroll
    for (int i=0; i<16; ++i) data[pos+i*256] = x[i];
}

template<int Degree>
struct Variant : Reference {
    void step(unsigned multiplier) {
        lazy::columns<Shoup,false><<<dim3(512,fields),512>>>(work,input,table);
        middle<Degree><<<dim3(1024,fields),256>>>(work,table);
        lazy::columns<Shoup,true><<<dim3(512,fields),512>>>(work,work,table);
        carry_lazy(work,input,parity,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};

template<class Engine>
void advance(Engine& engine, W pattern, int count) {
    for (int bit=count-1; bit>=0; --bit) engine.step((pattern>>bit)&1 ? 3 : 1);
}

struct Image {
    std::vector<U> residues = std::vector<U>(words);
    std::vector<uint8_t> parity = std::vector<uint8_t>(size);

    template<class Engine>
    void read(const Engine& engine) {
        check(cudaMemcpy(residues.data(),engine.input,words*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(parity.data(),engine.parity,size,cudaMemcpyDeviceToHost));
    }

    bool matches(const Image& other) const {
        return residues == other.residues && parity == other.parity;
    }
};

struct Trial {
    Reference paired;
    Variant<2> two;
    Variant<4> four;
    transform::Engine<true> wide;
    Image control, sample;
    std::vector<U> regular = std::vector<U>(words);

    void compare(int step, bool crosscheck) {
        control.read(paired);
        sample.read(two);
        require(control.matches(sample),"two-term mismatch");
        sample.read(four);
        require(control.matches(sample),"four-term mismatch");
        if (crosscheck) {
            wide.read(regular);
            require(verify_equivalent(regular.data(),control.residues.data(),control.parity.data()),
                    "31-bit reference mismatch");
        }
        std::printf("MATCH %d %d\n",step,int(crosscheck));
    }

    void seed() {
        wide.seed();
        const W initial = prefix.first >> 1;
        advance(wide,initial,27);
        advance(paired,initial,27);
        advance(two,initial,27);
        advance(four,initial,27);
        compare(27,true);
        const auto before = regular;
        const U multiplier = quartet_schedule::multiplier;
        wide.step(multiplier);
        paired.step(multiplier);
        two.step(multiplier);
        four.step(multiplier);
        compare(28,true);
        require(verify_prefix(before.data(),regular.data()),"GMP mismatch");
        sample.residues.back() ^= 1;
        require(!control.matches(sample),"field control accepted");
        sample.residues.back() ^= 1;
        sample.parity.back() ^= 1;
        require(!control.matches(sample),"parity control accepted");
        std::puts("PASS GMP field parity");
    }

    void measure() {
        // Each engine occupies each timing position twice per workload.
        constexpr int orders[6][3] = {{0,1,2},{1,2,0},{2,0,1},{2,1,0},{1,0,2},{0,2,1}};
        for (int phase=0; phase<2; ++phase) {
            for (int i=0; i<6; ++i) {
                const int step = 28+64*(phase*6+i+1);
                const W pattern = phase ? 0 : prefix.blocks[i];
                advance(wide,pattern,64);
                double ms[3] = {};
                for (int j=0; j<3; ++j) {
#ifdef REVERSE_BLOCK_ORDERS
                    const int mode = orders[phase ? 5-i : i][2-j];
#else
                    const int mode = orders[phase ? 5-i : i][j];
#endif
                    if (mode == 0) ms[mode] = transform::timed(paired,pattern);
                    if (mode == 1) ms[mode] = transform::timed(two,pattern);
                    if (mode == 2) ms[mode] = transform::timed(four,pattern);
                }
                std::printf("%s %d %.7f %.7f %.7f\n",phase ? "PLAIN" : "MIXED",
                            i,ms[0],ms[1],ms[2]);
                compare(step,i == 0 || i == 5);
            }
        }
    }
};
} // namespace tail_trial

#ifndef GFN_EMBED_ENGINES
int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u\n",device.name,device.major,device.minor,quartet_radix::D);
    tail_trial::Trial trial;
    trial.seed();
    trial.measure();
    std::puts("PASS TAIL");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
#endif
