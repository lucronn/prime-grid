// Full-width protected export, checked restore and fresh resident redraw.
#include <cuda_runtime.h>
#include "gfn_discovery_boundary.cuh"
#include "gfn_discovery_boundary_reference.h"
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <dlfcn.h>
#include <stdexcept>
#include <sys/random.h>
#include <vector>

namespace {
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

    void seed(const Plan& plan, const reference::Oracle& oracle) {
        check(cudaMemcpyToSymbol(active,&plan,sizeof(plan)));
        std::vector<U> input(11*length);
        std::vector<uint8_t> parity(length);
        oracle.seed(input.data(),parity.data(),length);
        upload(image,input);
        upload(bits,parity);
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

    void audit(const reference::Oracle& oracle) const {
        std::vector<U> original(11*length), ordinary(12*length), restored(11*length), output(11*length);
        std::vector<int> correction(length);
        std::vector<uint8_t> initial(length), after(length), updated(length);
        std::vector<uint16_t> received(length);
        download(original,image);
        download(ordinary,wide);
        download(restored,cold);
        download(output,fresh);
        download(correction,carry);
        download(initial,bits);
        download(after,coldBits);
        download(updated,freshBits);
        download(received,draws);
        require(table==received,"changed draw table");
        for (auto draw : received) require((draw&7)==4,"invalid midpoint");
        oracle.check(original.data(),initial.data(),ordinary.data(),correction.data(),
                     restored.data(),after.data(),output.data(),updated.data(),received.data(),length);
    }

    int damage() const {
        int checks = 0;
        const auto flip = [&](auto* pointer, bool onExport, bool onImport) {
            uint8_t prior;
            check(cudaMemcpy(&prior,pointer,1,cudaMemcpyDeviceToHost));
            const uint8_t changed = prior^1;
            check(cudaMemcpy(pointer,&changed,1,cudaMemcpyHostToDevice));
            if (onExport) require(!accepted<false>(),"missed export fault");
            if (onImport) require(!accepted<true>(),"missed restore fault");
            check(cudaMemcpy(pointer,&prior,1,cudaMemcpyHostToDevice));
            checks += int(onExport)+int(onImport);
        };
        for (int j=0; j<11; ++j) {
            flip(image+j*length+j,true,false);
            flip(cold+j*length+j,false,true);
        }
        for (int j=0; j<12; ++j) flip(wide+(j+1)*length-1,true,true);
        flip(carry+length-1,true,false);
        flip(low,false,true);
        flip(bits,true,false);
        flip(coldBits+length-1,false,true);
        require(accepted<false>() && accepted<true>(),"failed after repair");
        return checks;
    }

    void controls(const reference::Oracle& oracle, int d) {
        publish_checked();
        restore_checked();
        const uint16_t choices[] = {4,32764,32772,65532};
        for (int i=0; i<length; ++i) {
            const int pos = i%4096;
            table[i] = choices[pos>=10 && pos<22 ? (pos-10)/3 : i%4];
        }
        refresh_checked();
        audit(oracle);
        const int rejected = damage();
        std::printf("CHECK %d %d %d\n",d,length,rejected);
    }

    void run(int d, int cycle) {
        const double publication = elapsed([&] { publish_checked(); });
        const double restart = elapsed([&] { restore_checked(); });
        const double draw = elapsed([&] {
            generate(table);
            refresh_checked();
        });
        std::printf("SAMPLE %d %d %.9f %.9f %.9f\n",d,cycle,publication,restart,draw);
    }
};

void experiment() {
    cudaDeviceProp device{};
    int card = 0;
    check(cudaGetDevice(&card));
    check(cudaGetDeviceProperties(&device,card));
    require(device.major==7 && device.minor==5 && device.multiProcessorCount==40 &&
            std::strcmp(device.name,"Tesla T4")==0,"unexpected device");
    std::printf("DEVICE %s %d.%d %d\n",device.name,device.major,device.minor,device.multiProcessorCount);
    GpuSensor sensor;
    Trial trial;
    const reference::Oracle references[] = {reference::Oracle(plans[0]),reference::Oracle(plans[1])};
    for (int group=0; group<4; ++group) {
        for (int slot=0; slot<2; ++slot) {
            const int id = slot^(group&1);
            const auto& oracle = references[id];
            const int d = plans[id].d;
            trial.seed(plans[id],oracle);
            if (!group) trial.controls(oracle,d);
            sensor.sample(group,id);
            for (int part=0; part<6; ++part) trial.run(d,group*6+part);
            trial.audit(oracle);
            std::printf("AUDIT %d %d %d\n",group,d,length);
        }
    }
}
} // namespace

int main() {
    try {
        experiment();
        std::puts("PASS PARITY BOUNDARY");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
