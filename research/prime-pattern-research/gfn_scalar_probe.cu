#include "gfn_columns_scalar.cuh"
#include "gfn_dither_ntt.h"

#include <algorithm>
#include <cstdio>
#include <random>

namespace scalar_probe {
using namespace dither_transform;
constexpr int repeats = 16;
constexpr size_t bytes = size_t(words)*sizeof(U);

void check(cudaError_t result) {
    if (result!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

template<class Kernel>
void resources(int arm, int stage, Kernel kernel) {
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int blocks = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&blocks,kernel,arm ? 256 : 512,0));
    std::printf("KERNEL %d %d %d %zu %zu %d\n",arm,stage,attr.numRegs,
                attr.localSizeBytes,attr.sharedSizeBytes,blocks);
}

template<bool Wide, bool Inverse>
void inspect(int stage) {
    constexpr bool lazy = !Wide && Inverse;
    resources(0,stage,detail::columns<Wide,Inverse,lazy>);
    resources(1,stage,dither_columns::columns<Wide,Inverse,lazy>);
    resources(2,stage,dither_shuffle::columns<Wide,Inverse,lazy>);
    resources(3,stage,gfn_columns_scalar::columns<Wide,Inverse>);
    resources(4,stage,gfn_shuffle_scalar::columns<Wide,Inverse,lazy>);
}

void square_arm(int arm, const U* input, U* work, const uint2* table) {
    switch (arm) {
    case 0: dither_transform::square<true>(input,work,table); break;
    case 1: dither_columns::square<true>(input,work,table); break;
    case 2: dither_shuffle::square<true>(input,work,table); break;
    case 3: gfn_columns_scalar::square(input,work,table); break;
    case 4: gfn_shuffle_scalar::square<true>(input,work,table); break;
    default: throw std::invalid_argument("unknown column arm");
    }
    check(cudaGetLastError());
}

__global__ void compare(const U* work, const U* reference, U* error) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    if (work[i]!=reference[i]) atomicOr(error,1u);
}

struct Probe {
    U *input, *work, *reference, *error;
    uint2* table;
    cudaEvent_t start, stop;

    Probe() {
        check(cudaMalloc(&input,bytes));
        check(cudaMalloc(&work,bytes));
        check(cudaMalloc(&reference,bytes));
        check(cudaMalloc(&error,sizeof(U)));
        check(cudaMalloc(&table,bytes));
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
        const auto host = roots();
        check(cudaMemcpy(table,host.data(),bytes,cudaMemcpyHostToDevice));
    }

    bool identical() {
        static_assert(words%256==0);
        check(cudaMemset(error,0,sizeof(U)));
        compare<<<words/256,256>>>(work,reference,error);
        check(cudaGetLastError());
        U bad = 1;
        check(cudaMemcpy(&bad,error,sizeof(U),cudaMemcpyDeviceToHost));
        return bad==0;
    }

    void verify() {
        std::mt19937 rng(202612215);
        std::vector<U> natural(words), device(size);
        for (int j=0; j<fields; ++j) {
            U* row = natural.data()+j*size;
            for (int i=0; i<size; ++i) {
                row[i] = rng()%primes[j];
                if (i%32==0) row[i] = 0;
                if (i%32==31) row[i] = primes[j]-1;
            }
        }
        check(cudaMemcpy(input,natural.data(),bytes,cudaMemcpyHostToDevice));
        square_arm(0,input,reference,table);
        for (int j=0; j<fields; ++j) {
            const U q = primes[j];
            U* row = natural.data()+j*size;
            dither_ntt::square(row,q,21);
            const W inverse = dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q);
            const W scale = length*inverse%q;
            check(cudaMemcpy(device.data(),reference+j*size,size*sizeof(U),cudaMemcpyDeviceToHost));
            for (int i=0; i<size; ++i) {
                if (device[i]>=(j<2 ? q : 2*q) || device[i]%q!=row[i]*scale%q)
                    throw std::runtime_error("natural square mismatch");
            }
        }
        for (int arm=1; arm<5; ++arm) {
            square_arm(arm,input,work,table);
            if (!identical()) throw std::runtime_error("raw square mismatch");
        }
        const U changed = device.back()^1u;
        check(cudaMemcpy(work+words-1,&changed,sizeof(U),cudaMemcpyHostToDevice));
        if (identical()) throw std::runtime_error("missed comparison fault");
        std::printf("VERIFIED %d DAMAGE 1\n",words);
    }

    double time(int arm) {
        check(cudaEventRecord(start));
        for (int k=0; k<repeats; ++k) square_arm(arm,input,work,table);
        check(cudaEventRecord(stop));
        check(cudaEventSynchronize(stop));
        float ms;
        check(cudaEventElapsedTime(&ms,start,stop));
        if (!identical()) throw std::runtime_error("timed endpoint mismatch");
        return double(ms)/repeats;
    }
};

void run() {
    inspect<true,false>(0);
    inspect<false,false>(1);
    inspect<true,true>(2);
    inspect<false,true>(3);
    Probe probe;
    probe.verify();
    constexpr int order[5] = {0,1,4,2,3};
    for (int block=0; block<10; ++block) {
        double ms[5] = {};
        int sequence = 0;
        for (int k=0; k<5; ++k) {
            const int arm = (order[block<5 ? k : 4-k]+block)%5;
            sequence = 10*sequence+arm;
            ms[arm] = probe.time(arm);
        }
        std::printf("MATCH %d %05d %d",block,sequence,repeats);
        for (double value : ms) std::printf(" %.7f",value);
        std::puts("");
    }
}
} // namespace scalar_probe

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    scalar_probe::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    scalar_probe::run();
    std::puts("PASS SCALAR");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
