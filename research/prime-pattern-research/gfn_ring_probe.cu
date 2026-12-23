// Resource gate, empty cooperative barriers and one exact boundary per multiplier.
#include <cuda_runtime.h>
#include <cooperative_groups.h>
#include "gfn_ring_kernel.cuh"
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace {
using ring::U;
using pair_transform::Bank;
using pair_transform::fields;
using pair_transform::words;
constexpr U n = pair_transform::size;
constexpr size_t bytes = sizeof(U)*words;
constexpr int sms = 40;
static_assert(ring::blocks == 76 && ring::threads == 512);
static_assert(n == (1u<<21) && fields == 11 && ring::scratch_words == 3*fields*512*32);

void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

void require(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}

template<class T>
T* allocate(size_t count) {
    T* ptr = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)));
    return ptr;
}

int occupancy(const void* kernel) {
    int active = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,ring::threads,0));
    return active;
}

template<int A>
bool resource() {
    const auto kernel = reinterpret_cast<const void*>(ring::pipeline<A>);
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    const int active = attr.maxThreadsPerBlock >= ring::threads ? occupancy(kernel) : 0;
    const bool fits = active*sms >= ring::blocks;
    std::printf("RESOURCE %d %d %d %zu %zu %d %d %d\n",A,attr.binaryVersion,attr.numRegs,
                attr.sharedSizeBytes,attr.localSizeBytes,attr.maxThreadsPerBlock,active,int(fits));
    require(attr.binaryVersion == 75,"expected native sm_75 code");
    return fits;
}

__global__ void empty_grid(int count) {
    auto grid = cooperative_groups::this_grid();
    for (int i=0; i<count; ++i) grid.sync();
}

void measure_sync() {
    const auto kernel = reinterpret_cast<const void*>(empty_grid);
    const int active = occupancy(kernel);
    int count = 129;
    if (active*sms < ring::blocks) {
        std::printf("SYNC %d 0 %d 0 0\n",active,count);
        return;
    }
    constexpr int launches = 8;
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    void* args[] = {&count};
    const auto run = [&] {
        check(cudaLaunchCooperativeKernel(kernel,ring::blocks,ring::threads,args,0,nullptr));
    };
    run();
    check(cudaEventRecord(begin));
    for (int i=0; i<launches; ++i) run();
    check(cudaEventRecord(end));
    check(cudaEventSynchronize(end));
    float ms = 0;
    check(cudaEventElapsedTime(&ms,begin,end));
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    require(ms>0 && std::isfinite(ms),"invalid grid timing");
    std::printf("SYNC %d %d %d %.9f %.9f\n",active,launches,count,ms,1000.0*ms/(count*launches));
}

U next_word(U& state) {
    state ^= state<<13;
    state ^= state>>17;
    state ^= state<<5;
    return state;
}

void seed(U* input) {
    // Each digit a*2^120 has |a| <= 2^31. Even n times the largest
    // squared magnitude is <= 2^323. Input words include the 2^-64 scale.
    std::vector<U> digit(n);
    for (int field=0; field<fields; ++field) {
        const int64_t q = oriented::primes[field];
        const int64_t scale = (int64_t(1)<<56)%q;
        U state = 0x86ad3197u;
        for (U& word : digit) {
            const int64_t a = int64_t(next_word(state))-(int64_t(1)<<31);
            word = U(a*scale%q);
        }
        check(cudaMemcpy(input+field*n,digit.data(),n*sizeof(U),cudaMemcpyHostToDevice));
    }
}

template<int A>
void check_wraps(const std::vector<U>& inverse, const std::vector<uint16_t>& draws,
                 std::vector<U>& carried) {
    namespace dc = dither_carry;
    // Reconstruct from physical predecessor positions, independent of the
    // block halo, ring slots and persisted row records.
    const auto quotient = [&](U i, dc::Lift& current) {
        dc::Lift previous;
        const auto slope = dc::lift<true,A>(inverse.data(),nullptr,n,(i-1)%n,previous);
        dc::lift<true,A>(inverse.data(),nullptr,n,i,current);
        return dc::quotient<true,A>(current,slope,i,draws[i]);
    };
    constexpr U probes[] = {0,1,31,32,4095,4096,4097,n-2,n-1};
    for (U i : probes) {
        dc::Lift x, neighbor;
        const auto z = quotient(i,x);
        const auto prev = quotient((i-1)%n,neighbor);
        U expected[fields];
        for (int j=0; j<fields; ++j) expected[j] = carried[j*n+i];
        const auto matches = [&](const dc::Quotient& incoming) {
            dc::emit<A>(x,z,incoming,carried.data(),nullptr,n,i);
            for (int j=0; j<fields; ++j)
                if (carried[j*n+i] != expected[j]) return false;
            return true;
        };
        require(matches(prev),"reference carry disagrees with physical predecessor");
        if (i==0) {
            auto wrong = prev;
            for (auto& value : wrong.z) value = -value;
            require(!matches(wrong),"undetected wrong wrap sign");
        }
        if (i==4096)
            require(!matches(quotient(n-1,neighbor)),"undetected stale row record");
    }
}

template<int A>
void boundary(U* trial, U* scratch, Bank* roots, uint16_t* draws, const U* middle,
              U* input, const U* inverse, const std::vector<U>& coefficients,
              const std::vector<uint16_t>& random) {
    std::vector<U> expected(words), actual(words);
    dither_carry::launch<true>(inverse,nullptr,draws,input,nullptr,A);
    check(cudaGetLastError());
    check(cudaMemcpy(expected.data(),input,bytes,cudaMemcpyDeviceToHost));
    check_wraps<A>(coefficients,random,expected);
    pair_transform::detail::columns<false><<<dim3(256,fields),512>>>(trial,input,roots);
    check(cudaGetLastError());
    check(cudaMemcpy(expected.data(),trial,bytes,cudaMemcpyDeviceToHost));

    check(cudaMemcpy(trial,middle,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemset(scratch,0xa5,ring::scratch_words*sizeof(U)));
    void* args[] = {&trial,&scratch,&roots,&draws};
    check(cudaLaunchCooperativeKernel(reinterpret_cast<const void*>(ring::pipeline<A>),
                                      ring::blocks,ring::threads,args,0,nullptr));
    check(cudaMemcpy(actual.data(),trial,bytes,cudaMemcpyDeviceToHost));
    require(actual==expected,"cooperative boundary mismatch");
    for (int pos : {0,words-1}) {
        actual[pos] ^= 1;
        require(actual!=expected,"missed output damage");
        actual[pos] ^= 1;
    }
    require(actual==expected,"failed output restoration");
    std::printf("CHECK %d %d 9 4\n",A,words);
}

void run(bool one, bool three) {
    namespace kernels = pair_transform::detail;
    auto* roots = allocate<Bank>(fields);
    {
        const auto table = pair_transform::roots();
        check(cudaMemcpy(roots,table.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    auto* draws = allocate<uint16_t>(n);
    std::vector<uint16_t> random(n);
    U state = 0x54e33f21u;
    for (auto& draw : random) draw = uint16_t(next_word(state)>>16);
    check(cudaMemcpy(draws,random.data(),n*sizeof(uint16_t),cudaMemcpyHostToDevice));
    auto* input = allocate<U>(words);
    auto* middle = allocate<U>(words);
    auto* inverse = allocate<U>(words);
    auto* trial = allocate<U>(words);
    auto* scratch = allocate<U>(ring::scratch_words);
    seed(input);
    kernels::columns<false><<<dim3(256,fields),512>>>(middle,input,roots);
    check(cudaGetLastError());
    kernels::middle<<<dim3(512,fields),256>>>(middle,roots);
    check(cudaGetLastError());
    kernels::columns<true><<<dim3(256,fields),512>>>(inverse,middle,roots);
    check(cudaGetLastError());
    std::vector<U> coefficients(words);
    check(cudaMemcpy(coefficients.data(),inverse,bytes,cudaMemcpyDeviceToHost));
    if (one) boundary<1>(trial,scratch,roots,draws,middle,input,inverse,coefficients,random);
    else std::puts("SKIP 1 RESIDENCY");
    if (three) boundary<3>(trial,scratch,roots,draws,middle,input,inverse,coefficients,random);
    else std::puts("SKIP 3 RESIDENCY");
    check(cudaFree(scratch));
    check(cudaFree(trial));
    check(cudaFree(inverse));
    check(cudaFree(middle));
    check(cudaFree(input));
    check(cudaFree(draws));
    check(cudaFree(roots));
}
} // namespace

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d %d %d\n",device.name,device.major,device.minor,
                device.multiProcessorCount,device.cooperativeLaunch);
    require(std::strcmp(device.name,"Tesla T4")==0 && device.major==7 && device.minor==5 &&
            device.multiProcessorCount==sms && device.cooperativeLaunch==1,
            "expected a cooperative 40-SM Tesla T4");
    const bool one = resource<1>();
    const bool three = resource<3>();
    measure_sync();
    if (one || three) run(one,three);
    else {
        std::puts("SKIP 1 RESIDENCY");
        std::puts("SKIP 3 RESIDENCY");
    }
    std::puts("PASS RING PROBE");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
