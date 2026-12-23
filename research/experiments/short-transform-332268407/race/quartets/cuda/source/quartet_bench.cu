// B=713374297265545983033344, N=B^(2^22)+1. Exact negacyclic
// squaring over six fields, followed by CRT and base-B carry.
#include <cuda_runtime.h>
#include <stdint.h>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "quartet_carry.cuh"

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
template<int Levels, bool Inverse>
__device__ __forceinline__ void butterfly(U* x, Field f, const U* w, int start, int base) {
    #pragma unroll
    for (int pass = 0; pass < Levels; ++pass) {
        int depth = Inverse ? Levels-1-pass : pass;
        int half = 8 >> depth;
        #pragma unroll
        for (int group = 0; group < (1 << depth); ++group) {
            int index = (start << depth) + group;
            if (Inverse) index = ((3*base) << depth)-1-index;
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
template<bool Inverse>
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
        reorder<1,64,8>(x,temp,lane);
    } else {
        reorder<64,1,8>(x,temp,lane);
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
__global__ void middle(U* data, const U* table) {
    __shared__ U temp[4096];
    const int lane = threadIdx.x;
    const int pos = blockIdx.y*size + blockIdx.x*4096 + lane;
    const int row = 1024+blockIdx.x;
    Field f{moduli[blockIdx.y]};
    const U* w = table+blockIdx.y*size;
    U x[16];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = data[pos+i*256];
    butterfly<4,false>(x,f,w,row,1024);
    reorder<256,16,1>(x,temp,lane);
    butterfly<4,false>(x,f,w,row*16+lane/16,16384);
    reorder<16,1,1>(x,temp,lane);
    butterfly<4,false>(x,f,w,row*256+lane,262144);
    const U normalization = w[0];
    #pragma unroll
    for (int i = 0; i < 16; ++i) x[i] = f.mul(f.mul(x[i],x[i]),normalization);
    butterfly<4,true>(x,f,w,row*256+lane,262144);
    reorder<1,16,1>(x,temp,lane);
    butterfly<4,true>(x,f,w,row*16+lane/16,16384);
    reorder<16,256,1>(x,temp,lane);
    butterfly<4,true>(x,f,w,row,1024);
    #pragma unroll
    for (int i = 0; i < 16; ++i) data[pos+i*256] = x[i];
}

struct Engine {
    U* input = allocate(words);
    U* work = allocate(words);
    U* table = allocate(words);

    Engine() {
        check(cudaMemcpyToSymbol(moduli,primes,sizeof(primes)));
        std::vector<U> host(size);
        for (int field = 0; field < fields; ++field) {
            make_table(host.data(),primes[field],roots[field]);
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
        columns<false><<<dim3(512,fields),512>>>(work,input,table);
        if (marks) check(cudaEventRecord(marks[1]));
        middle<<<dim3(1024,fields),256>>>(work,table);
        if (marks) check(cudaEventRecord(marks[2]));
        columns<true><<<dim3(512,fields),512>>>(work,work,table);
        if (marks) check(cudaEventRecord(marks[3]));
        carry_square(work,input,multiplier);
        if (marks) check(cudaEventRecord(marks[4]));
        check(cudaGetLastError());
    }

    void read(std::vector<U>& dst) {
        check(cudaMemcpy(dst.data(),input,words*sizeof(U),cudaMemcpyDeviceToHost));
    }
};

double timed(Engine& engine, W pattern) {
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

void benchmark() {
    Engine engine;
    engine.seed();
    std::vector<U> before(words), after(words);
    constexpr U prefix = 0x14e6a47d;
    for (int bit = 27; bit > 0; --bit) engine.step((prefix>>bit)&1 ? 3 : 1);
    engine.read(before);
    engine.step(3);
    engine.read(after);
    if (!verify_prefix(before.data(),after.data())) throw std::runtime_error("prefix check failed");
    std::puts("PASS prefix 27 28");
    constexpr W mixed = 0x4faf1377953153c3ULL;
    double mixed1 = timed(engine,mixed);
    engine.read(before);
    std::printf("MIXED %.6f\n", mixed1);
    engine.step(1);
    engine.read(after);
    if (!verify_result(before.data(),after.data(),1)) throw std::runtime_error("dense check failed");
    std::puts("PASS dense 92");
    double plain1 = timed(engine,0);
    double plain2 = timed(engine,0);
    // Replay the prefix and the mixed block to compare all six arrays.
    engine.seed();
    for (int bit = 27; bit >= 0; --bit) engine.step((prefix>>bit)&1 ? 3 : 1);
    double mixed2 = timed(engine,mixed);
    engine.read(after);
    if (before != after) throw std::runtime_error("nonrepeatable computation");
    std::puts("PASS repeated 92");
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
}

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    transform::benchmark();
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}
