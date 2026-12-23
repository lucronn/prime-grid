// Rank-zero Phi_10 benchmark for the two twiddle representations.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>
#include "arithmetic.cuh"
#include "schedule.h"
#include "packed_carry.cuh"

void verify_prefix(const uint32_t*,const uint32_t*);
void verify_square(const uint32_t*,const uint32_t*,unsigned);

namespace transform {
// CUDA_HELPERS
__constant__ U moduli[fields];
__constant__ Coefficients fifth_weights[fields];

template<class Field,bool Inverse>
__global__ void __launch_bounds__(512) columns(U* dst,const U* src,const typename Field::Root* table) {
    __shared__ U temp[8192];
    const int lane=threadIdx.x;
    const int pos=address(blockIdx.x,lane);
    const int base=blockIdx.y*size+pos;
    const Field f(moduli[blockIdx.y]);
    const auto* w=table+blockIdx.y*length;
    U x[16];
    #pragma unroll
    for (int i=0;i<16;++i) x[i]=src[base+i*pitch];
    if constexpr (Inverse) {
        upper<true>(x,f,w,lane);
        reorder<1,16,8>(x,temp,lane);
        run<4,true,1>(x,f,w,1);
        reorder<16,64,8>(x,temp,lane);
        twist<true>(x,pos,f.q,fifth_weights[blockIdx.y]);
    } else {
        twist<false>(x,pos,f.q,fifth_weights[blockIdx.y]);
        reorder<64,16,8>(x,temp,lane);
        run<4,false,1>(x,f,w,1);
        reorder<16,1,8>(x,temp,lane);
        upper<false>(x,f,w,lane);
    }
    #pragma unroll
    for (int i=0;i<16;++i) dst[base+i*pitch]=x[i];
}

template<class Field>
__global__ void __launch_bounds__(256,2) middle(U* data,const typename Field::Root* table) {
    __shared__ U temp[4096];
    const int lane=threadIdx.x;
    const int row=256+row_index(blockIdx.x);
    const int pos=blockIdx.y*size+physical(blockIdx.x)*width+lane;
    const Field f(moduli[blockIdx.y]);
    const auto* w=table+blockIdx.y*length;
    U x[16];
    #pragma unroll
    for (int i=0;i<16;++i) x[i]=data[pos+256*i];
    run<4,false,256>(x,f,w,row);
    reorder<256,16,1>(x,temp,lane);
    run<4,false,4096>(x,f,w,row*16+lane/16);
    reorder<16,1,1>(x,temp,lane);
    center(x,f,w,row,lane);
    reorder<1,16,1>(x,temp,lane);
    run<4,true,4096>(x,f,w,row*16+lane/16);
    reorder<16,256,1>(x,temp,lane);
    run<4,true,256>(x,f,w,row);
    #pragma unroll
    for (int i=0;i<16;++i) data[pos+256*i]=x[i];
}

struct Events {
    cudaEvent_t marks[5];
    Events() { for (auto& mark:marks) check(cudaEventCreate(&mark)); }
    ~Events() { for (auto& mark:marks) cudaEventDestroy(mark); }
    void mark(int index) { check(cudaEventRecord(marks[index])); }
    void sync(int index) { check(cudaEventSynchronize(marks[index])); }
    float ms(int start,int end) {
        float value;
        check(cudaEventElapsedTime(&value,marks[start],marks[end]));
        return value;
    }
};

template<class Field>
struct Engine {
    U* input = allocate(words);
    U* work = allocate(words);
    typename Field::Root* table;
    Events events;

    Engine() {
        using Root = typename Field::Root;
        check(cudaMalloc(&table,fields*length*sizeof(Root)));
        std::vector<Root> host(length);
        check(cudaMemset(input,0,words*sizeof(U)));
        U seed=11;
        for (int f=0;f<fields;++f) {
            prepare<Field>(host.data(),f);
            check(cudaMemcpy(table+f*length,host.data(),length*sizeof(Root),cudaMemcpyHostToDevice));
            check(cudaMemcpy(input+f*size,&seed,sizeof(U),cudaMemcpyHostToDevice));
        }
    }
    ~Engine() { cudaFree(table); cudaFree(input); cudaFree(work); }

    template<bool Profile=false>
    void step(bool bit) {
        if constexpr (Profile) events.mark(0);
        columns<Field,false><<<dim3(512,fields),512>>>(work,input,table);
        if constexpr (Profile) events.mark(1);
        middle<Field><<<dim3(1024,fields),256>>>(work,table);
        if constexpr (Profile) events.mark(2);
        columns<Field,true><<<dim3(512,fields),512>>>(work,work,table);
        if constexpr (Profile) events.mark(3);
        packed_carry(work,input,bit ? 11 : 1);
        if constexpr (Profile) events.mark(4);
        check(cudaGetLastError());
    }
    double measure(W bits) {
        events.mark(0);
        for (int i=63;i>=0;--i) step((bits>>i)&1);
        events.mark(4);
        events.sync(4);
        return events.ms(0,4)/64;
    }
    void profile(const char* name) {
        double totals[4]={};
        for (int i=0;i<32;++i) {
            step<true>(i&1);
            events.sync(4);
            for (int j=0;j<4;++j) totals[j]+=events.ms(j,j+1);
        }
        std::printf("profile %s",name);
        for (double total:totals) std::printf(" %.6f",total/32);
        std::puts("");
    }
};

void benchmark() {
    Coefficients weights[fields];
    for (int i=0;i<fields;++i) weights[i]=constants(primes[i],fifths[i]);
    check(cudaMemcpyToSymbol(moduli,primes,sizeof(primes)));
    check(cudaMemcpyToSymbol(fifth_weights,weights,sizeof(weights)));
    Engine<Shoup> normal;
    Engine<Compressed> small;
    std::vector<U> x(words),y(words),previous(words);
    auto compare=[&](unsigned index) {
        check(cudaMemcpy(x.data(),normal.input,words*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(y.data(),small.input,words*sizeof(U),cudaMemcpyDeviceToHost));
        if (x!=y) throw std::runtime_error("disagreement between root formats");
        std::printf("agree %u %u %u %u\n",index,x[0],x[size/2],x[words-1]);
    };
    auto next=[&](bool bit) { normal.step(bit); small.step(bit); };
    for (int i=27;i>=2;--i) next((head>>i)&1);
    compare(26);
    previous=x;
    next((head>>1)&1);
    compare(27);
    verify_prefix(previous.data(),x.data());
    std::puts("done prefix 26 27");
    next(head&1);
    compare(28);
    auto timed=[&](int round,const char* mode,W pattern) {
        double a,b;
        if (round%2) {
            b=small.measure(pattern);
            a=normal.measure(pattern);
        } else {
            a=normal.measure(pattern);
            b=small.measure(pattern);
        }
        std::printf("timed %s %d %.6f %.6f\n",mode,round,a,b);
    };
    for (int round=0;round<6;++round) {
        timed(round,"mixed",blocks[round]);
        if (round==0 || round==5) compare(28+64*(round+1));
    }
    previous=x;
    next(true);
    compare(413);
    verify_square(previous.data(),x.data(),11);
    std::puts("done dense 412 413");
    // All-zero bits sample the suffix cost. This departs from the proof prefix.
    for (int round=0;round<6;++round) timed(round,"plain",0);
    compare(797);
    std::puts("done plain 797");
    normal.profile("normal");
    small.profile("compressed");
    compare(829);
    std::puts("done profile 829");
}
}

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    transform::benchmark();
    std::puts("PASS");
    return 0;
} catch (const std::exception& e) {
    std::printf("ERROR %s\n",e.what());
    return 1;
}
