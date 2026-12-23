// Full-width protected export, checked restore and fresh resident redraw.
#include <cuda_runtime.h>
#include "gfn_discovery_boundary.cuh"
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <stdexcept>
#include <sys/random.h>
#include <vector>

namespace publication {
using namespace boundary;
constexpr int length = 1 << 21;
constexpr int threads = 256;
constexpr int blocks = length/threads;
__device__ __constant__ Plan active;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void check(cudaError_t result) {
    require(result==cudaSuccess,cudaGetErrorString(result));
}

#include "gfn_warp_sensor.cuh"

__global__ void stage(const U* image, U* wide, int* carry) {
    publish(active,image,wide,carry,length,blockIdx.x*blockDim.x+threadIdx.x);
}

__global__ void recover(const U* wide, U* cold, uint8_t* bits, int* low) {
    restore(active,wide,cold,bits,low,length,blockIdx.x*blockDim.x+threadIdx.x);
}

template<bool Cold>
__global__ void verify(const U* image, const uint8_t* bits, const U* wide,
                       const int* witness, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (!valid<Cold>(active,image,bits,wide,witness,length,i)) atomicOr(alarm,1u);
}

__global__ void refresh(const U* image, const uint8_t* bits, const uint16_t* draws,
                        U* fresh, uint8_t* next, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    if (!redraw(active,image,bits,draws,fresh,next,length,i)) atomicOr(alarm,1u);
}

template<class T>
T* allocate(size_t count) {
    T* data = nullptr;
    check(cudaMalloc(reinterpret_cast<void**>(&data),count*sizeof(T)));
    return data;
}

template<class T>
void upload(T* device, const std::vector<T>& host) {
    check(cudaMemcpy(device,host.data(),host.size()*sizeof(T),cudaMemcpyHostToDevice));
}

template<class T>
void download(std::vector<T>& host, const T* device) {
    check(cudaMemcpy(host.data(),device,host.size()*sizeof(T),cudaMemcpyDeviceToHost));
}

template<class Work>
double elapsed(Work work) {
    check(cudaDeviceSynchronize());
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    work();
    check(cudaDeviceSynchronize());
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}

void generate(std::vector<uint16_t>& table) {
    auto* bytes = reinterpret_cast<uint8_t*>(table.data());
    size_t remaining = table.size()*sizeof(uint16_t);
    while (remaining) {
        const auto count = getrandom(bytes,remaining,0);
        if (count<0 && errno==EINTR) continue;
        require(count>0,"draw generation");
        remaining -= size_t(count);
        bytes += count;
    }
    // Preserve the normalized table for the following square.
    for (auto& draw : table) draw = (draw&65528u)|4u;
}

struct Trial {
    U* image = allocate<U>(11*length);
    U* wide = allocate<U>(12*length);
    U* cold = allocate<U>(11*length);
    U* fresh = allocate<U>(11*length);
    int* carry = allocate<int>(length);
    int* low = allocate<int>(length);
    uint8_t* bits = allocate<uint8_t>(length);
    uint8_t* coldBits = allocate<uint8_t>(length);
    uint8_t* freshBits = allocate<uint8_t>(length);
    uint16_t* draws = allocate<uint16_t>(length);
    U* alarm = allocate<U>(1);
    std::vector<uint16_t> table = std::vector<uint16_t>(length);

    ~Trial() {
        for (auto pointer : {image,wide,cold,fresh,alarm}) cudaFree(pointer);
        for (auto pointer : {bits,coldBits,freshBits}) cudaFree(pointer);
        cudaFree(carry);
        cudaFree(low);
        cudaFree(draws);
    }

    bool clean() const {
        U status = 1;
        check(cudaGetLastError());
        check(cudaMemcpy(&status,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        return status==0;
    }

    template<bool Cold>
    bool accepted() const {
        check(cudaMemset(alarm,0,sizeof(U)));
        verify<Cold><<<blocks,threads>>>(Cold ? cold : image,Cold ? coldBits : bits,
                                        wide,Cold ? low : carry,alarm);
        return clean();
    }

    void publish_checked() const {
        stage<<<blocks,threads>>>(image,wide,carry);
        check(cudaGetLastError());
        require(accepted<false>(),"rejected export");
    }

    void restore_checked() const {
        recover<<<blocks,threads>>>(wide,cold,coldBits,low);
        check(cudaGetLastError());
        require(accepted<true>(),"rejected import");
    }

    void refresh_checked() const {
        upload(draws,table);
        check(cudaMemset(alarm,0,sizeof(U)));
        refresh<<<blocks,threads>>>(image,bits,draws,fresh,freshBits,alarm);
        require(clean(),"rejected redraw");
    }

};
} // namespace publication
