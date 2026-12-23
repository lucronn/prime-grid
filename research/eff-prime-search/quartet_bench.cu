// B=D*2^53, N=B^(2^22)+1. Exact negacyclic
// squaring over six fields, followed by CRT and base-B carry.
#include <cuda_runtime.h>
#include <stdint.h>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "quartet_carry.cuh"
#include "quartet_schedule.h"

bool verify_prefix(const uint32_t* before, const uint32_t* after);
bool verify_result(const uint32_t* before, const uint32_t* after, unsigned mult);

namespace transform {
using U = uint32_t;
using W = uint64_t;
constexpr int size = 1 << 22;
constexpr int fields = 6;
constexpr int words = fields*size;
constexpr U primes[] = {2130706433, 2113929217, 2088763393, 2013265921, 1811939329, 1711276033};
constexpr U roots[] = {1760025929, 192061449, 1367595012, 1468189886, 593951923, 1324262920};

void check(cudaError_t error) {
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}

U* allocate(size_t count) {
    U* memory;
    check(cudaMalloc(&memory, count*sizeof(U)));
    return memory;
}

U power(W a, U exponent, U q) {
    W result = 1;
    while (exponent) {
        if (exponent & 1) result = result*a % q;
        a = a*a % q;
        exponent >>= 1;
    }
    return U(result);
}

// W[j] = R psi^reverse22(j), where psi has order 2*size and R=2^32.
// All 22 levels share one table. W[0] holds R^2/size for normalization.
void make_table(U* w, U q, U psi) {
    if (power(psi, size, q) != q-1) throw std::runtime_error("wrong root order");
    w[0] = (W(1) << 32) % q;
    for (int span = 1; span < size; span *= 2) {
        const W fixed = power(psi, size/(2*span), q);
        for (int j = 0; j < span; ++j) w[span+j] = w[j]*fixed % q;
    }
    w[0] = (W(1) << 42) % q;
}

// In the last 12 levels, adjacent threads use adjacent starts. Transpose
// the roots within each four-level subtree so their loads are consecutive.
void pack(U* w) {
    std::vector<U> old(w,w+size);
    for (int base : {1024,16384,262144}) {
        for (int width = 2; width <= 8; width *= 2) {
            for (int group = 0; group < width; ++group) {
                for (int j = 0; j < base; ++j) {
                    w[(width+group)*base+j] = old[(base+j)*width+group];
                }
            }
        }
    }
}

struct Field {
    U q;

    __device__ __forceinline__ U add(U a, U b) const {
        U s = a+b;
        return min(s, s-q);
    }

    __device__ __forceinline__ U sub(U a, U b) const {
        U d = a-b;
        return min(d, d+q);
    }

    __device__ __forceinline__ U mul(U a, U b) const {
        // q == 1 modulo 2^23, hence q^-1 = 2-q modulo R.
        U m = (a*b)*(2u-q);
        return sub(__umulhi(a,b), __umulhi(m,q));
    }
};

// A thread holds 16 inputs at equal stride. In each level each group
// uses a single twiddle. The reversed opposite index gives -1/twiddle,
// so the inverse uses the opposite subtraction.
template<int Levels, bool Inverse, bool Packed = false>
__device__ __forceinline__ void butterfly(U* x, Field f, const U* w, int start, int base) {
    #pragma unroll
    for (int pass = 0; pass < Levels; ++pass) {
        int depth = Inverse ? Levels-1-pass : pass;
        int half = 8 >> depth;
        #pragma unroll
        for (int group = 0; group < (1 << depth); ++group) {
            int first = Inverse ? 3*base-1-start : start;
            int sub = Inverse ? (1 << depth)-1-group : group;
            int index = Packed ? first+((1 << depth)-1+sub)*base : (first << depth)+sub;
            U root = w[index];
            #pragma unroll
            for (int i = 0; i < half; ++i) {
                int j = group*2*half+i;
                U a = x[j], b = x[j+half];
                if (Inverse) {
                    x[j] = f.add(a,b);
                    x[j+half] = f.mul(f.sub(b,a), root);
                } else {
                    U t = f.mul(b,root);
                    x[j] = f.add(a,t);
                    x[j+half] = f.sub(a,t);
                }
            }
        }
    }
}

// Replace the last butterfly, both pointwise squares, and the first
// inverse butterfly by 2*(a^2+w^2*b^2), 4*a*b. Adjacent roots have
// opposite squares, available in the preceding level. The entire
// inverse now returns coefficients scaled by size/R = 1/1024.
__device__ __forceinline__ void fold(U* x, Field f, const U* w, int start) {
    #pragma unroll
    for (int pair = 0; pair < 8; ++pair) {
        const U a = x[2*pair], b = x[2*pair+1];
        const U parent = w[start+(3+pair/2)*262144];
        const U aa = f.mul(a,a);
        const U bb = f.mul(f.mul(b,b),parent);
        const U sum = pair%2 ? f.sub(aa,bb) : f.add(aa,bb);
        const U ab = f.mul(a,b);
        const U twice = f.add(ab,ab);
        x[2*pair] = f.add(sum,sum);
        x[2*pair+1] = f.add(twice,twice);
    }
}

template<int Stride, int Width>
__device__ __forceinline__ int slot(int lane, int digit) {
    int block = lane/(Width*Stride);
    int offset = lane%(Width*Stride);
    int i = (16*block+digit)*(Width*Stride)+offset;
    return i ^ (i >> 4);
}

template<int From, int To, int Width>
__device__ __forceinline__ void reorder(U* x, U* temp, int lane) {
    __syncthreads();
    #pragma unroll
    for (int i = 0; i < 16; ++i) temp[slot<From,Width>(lane,i)] = x[i];
    __syncthreads();
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = temp[slot<To,Width>(lane,i)];
}

__constant__ U moduli[fields];

// First 10 levels. Each block covers eight consecutive columns of
// a 1024 by 4096 matrix, with 16 elements per thread.
template<bool Inverse, bool Packed>
__global__ void __launch_bounds__(512) columns(U* dst, const U* src, const U* table) {
    __shared__ U temp[8192];
    const int lane = threadIdx.x;
    const int pos = blockIdx.y*size + blockIdx.x*8 + (lane/8)*4096 + lane%8;
    Field f{moduli[blockIdx.y]};
    const U* w = table+blockIdx.y*size;
    U x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = src[pos+i*64*4096];
    if (!Inverse) {
        butterfly<2,false>(x,f,w,1,1);
        reorder<64,16,8>(x,temp,lane);
        butterfly<4,false>(x,f,w,4+lane/128,4);
        reorder<16,1,8>(x,temp,lane);
        butterfly<4,false>(x,f,w,64+lane/8,64);
        if (!Packed) reorder<1,64,8>(x,temp,lane);
    } else {
        if (!Packed) reorder<64,1,8>(x,temp,lane);
        butterfly<4,true>(x,f,w,64+lane/8,64);
        reorder<1,16,8>(x,temp,lane);
        butterfly<4,true>(x,f,w,4+lane/128,4);
        reorder<16,64,8>(x,temp,lane);
        butterfly<2,true>(x,f,w,1,1);
    }
    #pragma unroll
    for (int i = 0; i < 16; ++i) dst[pos+i*64*4096] = x[i];
}

// Keep each 4096-point row on chip from the end of the forward transform
// through the square and the first 12 levels of the inverse.
template<bool Packed>
__global__ void middle(U* data, const U* table) {
    __shared__ U temp[4096];
    const int lane = threadIdx.x;
    const int pos = blockIdx.y*size + blockIdx.x*4096 + lane;
    // Read the row permutation left by the column kernel in place.
    const int row = 1024+(Packed ? (blockIdx.x%64)*16 + blockIdx.x/64 : blockIdx.x);
    Field f{moduli[blockIdx.y]};
    const U* w = table+blockIdx.y*size;
    U x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = data[pos+i*256];
    butterfly<4,false,Packed>(x,f,w,row,1024);
    reorder<256,16,1>(x,temp,lane);
    butterfly<4,false,Packed>(x,f,w,row*16+lane/16,16384);
    reorder<16,1,1>(x,temp,lane);
    if (Packed) {
        butterfly<3,false,true>(x,f,w,row*256+lane,262144);
        fold(x,f,w,row*256+lane);
        butterfly<3,true,true>(x,f,w,row*256+lane,262144);
    } else {
        butterfly<4,false>(x,f,w,row*256+lane,262144);
        const U normalization = w[0];
        #pragma unroll
        for (int i = 0; i < 16; ++i) x[i] = f.mul(f.mul(x[i],x[i]),normalization);
        butterfly<4,true>(x,f,w,row*256+lane,262144);
    }
    reorder<1,16,1>(x,temp,lane);
    butterfly<4,true,Packed>(x,f,w,row*16+lane/16,16384);
    reorder<16,256,1>(x,temp,lane);
    butterfly<4,true,Packed>(x,f,w,row,1024);
    #pragma unroll
    for (int i = 0; i < 16; ++i) data[pos+i*256] = x[i];
}

template<bool Packed>
struct Engine {
    U* input = allocate(words);
    U* work = allocate(words);
    U* table = allocate(words);

    Engine() {
        check(cudaMemcpyToSymbol(moduli,primes,sizeof(primes)));
        std::vector<U> host(size);
        for (int field = 0; field < fields; ++field) {
            make_table(host.data(),primes[field],roots[field]);
            if (Packed) pack(host.data());
            check(cudaMemcpy(table+field*size,host.data(),size*sizeof(U),cudaMemcpyHostToDevice));
        }
    }

    void seed() {
        check(cudaMemset(input,0,words*sizeof(U)));
        U three = 3;
        for (int i = 0; i < fields; ++i)
            check(cudaMemcpy(input+i*size,&three,sizeof(U),cudaMemcpyHostToDevice));
    }

    void step(unsigned multiplier, cudaEvent_t* marks = nullptr) {
        if (marks) check(cudaEventRecord(marks[0]));
        columns<false,Packed><<<dim3(512,fields),512>>>(work,input,table);
        if (marks) check(cudaEventRecord(marks[1]));
        middle<Packed><<<dim3(1024,fields),256>>>(work,table);
        if (marks) check(cudaEventRecord(marks[2]));
        columns<true,Packed><<<dim3(512,fields),512>>>(work,work,table);
        if (marks) check(cudaEventRecord(marks[3]));
        if (Packed) {
            constexpr unsigned threads = quartet_carry::threads;
            constexpr unsigned blocks = (size+threads-3)/(threads-2);
            if (multiplier == 1)
                quartet_carry::carry<1024><<<blocks,threads>>>(work,input);
            else
                quartet_carry::carry<3072><<<blocks,threads>>>(work,input);
        } else {
            carry_square(work,input,multiplier);
        }
        if (marks) check(cudaEventRecord(marks[4]));
        check(cudaGetLastError());
    }

    void read(std::vector<U>& dst) {
        check(cudaMemcpy(dst.data(),input,words*sizeof(U),cudaMemcpyDeviceToHost));
    }
};

template<class Arithmetic>
double timed(Arithmetic& engine, W pattern) {
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    check(cudaEventRecord(begin));
    for (int b = 63; b >= 0; --b) engine.step((pattern>>b)&1 ? 3 : 1);
    check(cudaEventRecord(end));
    check(cudaEventSynchronize(end));
    float elapsed;
    check(cudaEventElapsedTime(&elapsed,begin,end));
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    return elapsed/64;
}

#ifndef QUARTET_LAZY
void benchmark() {
    Engine<true> engine;
    Engine<false> control;
    engine.seed();
    std::vector<U> before(words), after(words);
    constexpr U prefix = quartet_schedule::prefix.first;
    for (int bit = 27; bit > 0; --bit) engine.step((prefix>>bit)&1 ? 3 : 1);
    engine.read(before);
    engine.step(quartet_schedule::multiplier);
    engine.read(after);
    if (!verify_prefix(before.data(),after.data())) throw std::runtime_error("prefix check failed");
    std::puts("PASS prefix 27 28");
    constexpr W mixed = quartet_schedule::prefix.blocks[0];
    check(cudaMemcpy(control.input,engine.input,words*sizeof(U),cudaMemcpyDeviceToDevice));
    double mixed1 = timed(engine,mixed);
    engine.read(before);
    double refMixed1 = timed(control,mixed);
    control.read(after);
    if (before != after) throw std::runtime_error("mixed block differs from baseline");
    std::printf("MIXED %.6f\n", mixed1);
    engine.step(1);
    engine.read(after);
    if (!verify_result(before.data(),after.data(),1)) throw std::runtime_error("dense check failed");
    std::puts("PASS dense 92");
    control.step(1);
    double refPlain1 = timed(control,0);
    double plain1 = timed(engine,0);
    double plain2 = timed(engine,0);
    double refPlain2 = timed(control,0);
    engine.read(after);
    std::vector<U> reference(words);
    control.read(reference);
    if (reference != after) throw std::runtime_error("plain blocks differ from baseline");
    std::puts("PASS matched baseline");
    // Replay the prefix and the mixed block to compare all six arrays.
    engine.seed();
    for (int bit = 27; bit >= 0; --bit) engine.step((prefix>>bit)&1 ? 3 : 1);
    check(cudaMemcpy(control.input,engine.input,words*sizeof(U),cudaMemcpyDeviceToDevice));
    double refMixed2 = timed(control,mixed);
    double mixed2 = timed(engine,mixed);
    engine.read(after);
    if (before != after) throw std::runtime_error("nonrepeatable computation");
    std::puts("PASS repeated 92");
    std::printf("REFERENCE %.6f %.6f %.6f %.6f\n", refMixed1,refPlain1,refPlain2,refMixed2);
    std::printf("MS %.6f %.6f %.6f %.6f\n", mixed1,plain1,plain2,mixed2);
    cudaEvent_t events[5];
    for (auto& e : events) check(cudaEventCreate(&e));
    double totals[4] = {};
    for (int i = 0; i < 16; ++i) {
        engine.step(1,events);
        check(cudaEventSynchronize(events[4]));
        for (int k = 0; k < 4; ++k) {
            float ms;
            check(cudaEventElapsedTime(&ms,events[k],events[k+1]));
            totals[k] += ms/16;
        }
    }
    for (auto& e : events) check(cudaEventDestroy(e));
    std::printf("PROFILE %.6f %.6f %.6f %.6f\n", totals[0],totals[1],totals[2],totals[3]);
}
#endif
}

#ifdef QUARTET_LAZY
#include "quartet_lazy.cuh"
#endif

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    std::printf("SCHEDULE %u %08X",quartet_radix::D,quartet_schedule::prefix.first);
    for (auto bits : quartet_schedule::prefix.blocks)
        std::printf(" %016llX",(unsigned long long)bits);
    std::puts("");
#ifdef QUARTET_LAZY
    lazy::benchmark();
#else
    transform::benchmark();
#endif
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
